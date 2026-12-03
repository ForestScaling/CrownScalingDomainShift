# =============================================================================
# recover_alpha.R
# Bayesian recovery of alpha and N_tot per 1 ha cell with ForestForTrees
# (github.com/ForestScaling/ScalingFromSkyPackage; formerly ScalingFromSky),
# one chunk of cells per Slurm array task.
#
# Follows Eichenwald et al. (2025, GEB) and the ForestForTrees paper/vignette (MEE):
#   - cell eligible with >= 25 crowns at 10 < DBH <= 50 cm
#   - potential_break(trim_max = 50, 1000 bootstrap KDEs, SJ bandwidth)
#   - truncate_filter(min_size = 10)
#   - fit_alpha_model: truncated Pareto, x_min 10 cm, 4 chains x 9000 iter (6000 warmup)
#     alpha prior = FIA random-forest prior for the site (config sites.<site>.alpha_prior_*)
#     LAI = NEON site LAI (config sites.<site>.lai_site); LAI is a likelihood
#     down-weighting term, not the prior
#   - estimate_total_trees: N_tot prior 1250 +/- 625 (TreeMap)
#   - R2_kernel (KDE fit) is kept; summarize_alpha.R drops cells below min_r2_kernel
# Only cells passing the NLCD forest mask (forest_mask.R) are fitted when
# size_abundance.forest_mask is true.
#
# Fixes relative to the previous version:
#   - every cell that reached Stan failed with "object 'trunc_output' not found":
#     the October 2025 ScalingFromSky fit_alpha_model() read a global variable
#     called trunc_output; ForestForTrees fixed it. Now uses the ForestForTrees API.
#   - alpha prior was the vignette placeholder (1.4 +/- 0.3), not the site's FIA prior
#   - per-cell LAI replaced by site LAI by default (lai_source: cell restores it)
#
# Usage:
#   Rscript pipeline/06_size_abundance/recover_alpha.R --product NEON10 --site HARV --task-id 1
#   Rscript pipeline/06_size_abundance/recover_alpha.R --product NEON10 --site HARV --count-chunks
#   Cheap check (2 cells):  ... --task-id 1 --chunk-size 2
#   add --height morford to fit crowns whose heights came from Morford et al. (2026)
# Output: {scaling_root}/Results/Parameters/{site}/{product}/Chunks/
#           {site}_{product}_chunk{NNN}_alpha.csv | _trees.csv | _skipped.csv
#         (product folder/label becomes {product}_morford for --height morford)
# =============================================================================
cs_repo_root <- function() {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) normalizePath(file.path(dirname(f), "..", "..")) else getwd()
}
source(file.path(cs_repo_root(), "src", "R", "utils.R"))
cs_osc_env()

args <- cs_args(list(product = "REQUIRED", site = "REQUIRED", task_id = NA,
                     chunk_size = NA, ncores = "1", count_chunks = FALSE,
                     height = "neon_chm"))
cfg  <- cs_config(cs_repo_root())
sa   <- cfg$size_abundance
st   <- cfg$sites[[args$site]]
chunk_size <- if (is.na(args$chunk_size)) sa$chunk_size else as.integer(args$chunk_size)
ncores <- as.integer(args$ncores)
label  <- if (args$height == "neon_chm") args$product else paste0(args$product, "_", args$height)
options(mc.cores = ncores)

suppressPackageStartupMessages(library(data.table))

# ---- Cells (shared with summarize_alpha.R) ----------------------------------
cells <- cs_alpha_cells(cfg, args$site, label)
if (is.null(cells)) stop("No crown datasets for ", args$site, " ", label)
df <- cells$df
grid_list <- cells$ids
n_chunks  <- ceiling(length(grid_list) / chunk_size)
if (isTRUE(args$count_chunks)) { cat(n_chunks, "\n"); quit(save = "no") }

suppressPackageStartupMessages({
  library(rstan)
  if (!requireNamespace("ForestForTrees", quietly = TRUE))
    stop("ForestForTrees not installed. In R/4.4.0: remotes::install_github('ForestScaling/ScalingFromSkyPackage')")
  library(ForestForTrees)
})
rstan_options(auto_write = TRUE)   # reuse compiled Stan models instead of recompiling per cell

task <- as.integer(args$task_id)
if (is.na(task) || task < 1 || task > n_chunks) stop("--task-id must be 1..", n_chunks)
my_grids <- grid_list[((task - 1) * chunk_size + 1):min(task * chunk_size, length(grid_list))]
cat(args$product, args$site, "| chunk", task, "of", n_chunks, "|", length(my_grids), "cells of",
    length(grid_list), "fittable (", cells$n_with_crowns, "with crowns )\n")

# ---- Priors and LAI ---------------------------------------------------------
if (sa$prior_source == "site") {
  prior_mean <- st$alpha_prior_mean; prior_sd <- st$alpha_prior_sd
} else if (sa$prior_source == "fixed") {
  prior_mean <- sa$prior_mean; prior_sd <- sa$prior_sd
} else stop("size_abundance.prior_source must be site or fixed")
if (is.null(prior_mean) || is.null(prior_sd)) stop("No alpha prior for ", args$site, " in config")

lai_df <- NULL
if (sa$lai_source == "cell") {
  lai_df <- fread(file.path(cs_spath(cfg, "lai_dir"), paste0(args$site, "_gridLAI.csv")))
} else if (sa$lai_source == "site") {
  if (is.null(st$lai_site)) stop("No sites.", args$site, ".lai_site in config")
} else stop("size_abundance.lai_source must be site or cell")
cat(sprintf("alpha prior N(%.3f, %.3f) [%s] | LAI %s | N_tot prior N(%g, %g)\n", prior_mean, prior_sd,
            sa$prior_source, if (is.null(lai_df)) sprintf("%.3f [site]", st$lai_site) else "[per cell]",
            sa$ntot_prior_mean, sa$ntot_prior_sd))
set.seed(sa$seed + task)

# ---- Fit each cell ----------------------------------------------------------
alpha_out <- list(); trees_out <- list(); skipped <- list()
skip <- function(g, n, n1050, why) {
  cat("  grid", g, "skipped:", why, "\n")
  skipped[[length(skipped) + 1]] <<- data.frame(grid = g, n_crowns = n, n_10_50 = n1050, reason = why)
}

for (g in my_grids) {
  dbh <- df[grid_id == g, DBH]
  n <- length(dbh)
  n1050 <- sum(dbh > 10 & dbh <= 50)
  if (n < sa$min_crowns_per_cell) { skip(g, n, n1050, "too_few_crowns"); next }
  if (n1050 < sa$min_trees_10_50) { skip(g, n, n1050, "too_few_trees_10_50"); next }
  if (is.null(lai_df)) lai <- st$lai_site else {
    lai <- lai_df[grid_id == g, lai_val][1]
    if (!is.finite(lai)) { skip(g, n, n1050, "no_lai"); next }
  }
  cat("grid", g, "| crowns", n, "| 10-50 cm", n1050, "| DBH", sprintf("%.1f-%.1f cm", min(dbh), max(dbh)), "\n")

  stage <- "potential_break"
  res <- tryCatch({
    kde   <- potential_break(data.frame(dbh = dbh), n_bootstrap = 1000, trim_max = 50)
    stage <- "truncate_filter"
    trunc <- truncate_filter(kde, min_size = 10)
    stage <- "fit_alpha_model"
    fit   <- fit_alpha_model(trunc, LAI = lai, prior_mean = prior_mean, prior_sd = prior_sd,
                             cores = min(ncores, 4))
    stage <- "estimate_total_trees"
    trees <- estimate_total_trees(alpha_model_output = fit, siteID = args$site,
                                  N_tot_prior_mean = sa$ntot_prior_mean, N_tot_prior_sd = sa$ntot_prior_sd)
    list(fit = fit, trees = trees, breakpoint = trunc$final_breakpoint, n_fit = nrow(trunc$bayesian_data))
  }, error = function(e) { skip(g, n, n1050, paste0("model_error[", stage, "]: ", conditionMessage(e))); NULL })
  if (is.null(res)) next

  prov <- function(x) { x <- as.data.frame(x); x$grid <- g; x$n_crowns <- n; x$n_10_50 <- n1050
    x$n_fit <- res$n_fit; x$breakpoint_log10 <- res$breakpoint; x$breakpoint_cm <- 10^res$breakpoint
    x$lai <- lai; x$prior_mean <- prior_mean; x$prior_sd <- prior_sd; x }
  alpha_out[[length(alpha_out) + 1]] <- prov(res$fit$posterior_summary)
  t <- prov(res$trees$posterior_summary); t$site <- NULL   # package adds site; re-added below
  trees_out[[length(trees_out) + 1]] <- t
}

# ---- Write ------------------------------------------------------------------
out_dir <- cs_spath(cfg, "parameters_dir", site = args$site, product = label)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
stem <- file.path(out_dir, sprintf("%s_%s_chunk%03d", args$site, label, task))
tag  <- function(x) {
  if (!length(x)) return(data.table(grid = integer()))
  x <- rbindlist(x, fill = TRUE)
  x[, `:=`(site = args$site, product = args$product, height_source = args$height)]
}
fwrite(tag(alpha_out), paste0(stem, "_alpha.csv"))
fwrite(tag(trees_out), paste0(stem, "_trees.csv"))
fwrite(if (length(skipped)) rbindlist(skipped)
       else data.table(grid = integer(), n_crowns = integer(), n_10_50 = integer(), reason = character()),
       paste0(stem, "_skipped.csv"))
cat("Fitted", length(alpha_out), "| skipped", length(skipped), "\n")
