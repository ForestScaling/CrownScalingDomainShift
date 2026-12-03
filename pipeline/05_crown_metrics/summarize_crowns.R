# =============================================================================
# summarize_crowns.R
# Assess crown datasets for one site before committing compute to the alpha
# step. Reads every {site}_{product}[_{height}]_trees_*.csv that exists, so it
# can be run after any subset of crowns jobs has finished.
#
# Answers, per product x height source:
#   - how many crowns, tiles, and 1 ha cells; crown size, height, DBH quantiles
#   - how many cells clear the minimum-crown floor (what alpha will fit), and
#     how many array tasks recover_alpha.R will need
#   - data-quality flags: crowns without height, zero heights (unmasked nodata),
#     missing DBH
#   - crown counts per tile and per cell relative to the reference product
#   - NEON CHM vs Morford height agreement on identical crowns
#   - distribution differences vs the reference (KS D, Wasserstein-1, median
#     ratio) for area, diameter, height, DBH; paired Wilcoxon test on tile counts
#   - crowns per hectare by DBH size class
#   - paired crown counts on a subset of 1 km tiles: real (not subsampled)
#     counts per tile by DBH, height, and crown diameter class for every set
#     vs the reference, so the deficit (missed trees) is resolved by class;
#     plus paired per-tile mean crown size, height, and DBH
#
# Two ways to run it:
#
#   Batch (Slurm, unchanged):
#     Rscript pipeline/05_crown_metrics/summarize_crowns.R --site HARV
#             [--reference NEON10] [--sample 200000]
#             [--paired-tiles 30|all] [--tiles 725000_4705000,726000_4705000]
#             [--paired-min-ref 1000] [--paired-max-na 5] [--paired-boot 2000]
#     Always writes tables, figures, and the markdown report.
#
#   Interactive (RStudio):
#     Open this file, edit the SETTINGS block below, and run section by
#     section (Ctrl/Cmd+Enter, or Ctrl/Cmd+Alt+T for the current section; the
#     "# ---- name ----" headers show in the document outline). Nothing is
#     written to reports/ unless save_outputs = TRUE. Plots are kept in the
#     `figs` list; print one with figs$dbh_density. The EXPLORE section at the
#     bottom has helpers for poking at single tiles, cells, and variables.
#
# Paired tiles are drawn (seeded) from tiles present in every set, with at
# most paired_max_na % crowns lacking height in any set (proxy for edge or
# no-LiDAR tiles), and at least paired_min_ref reference crowns (drops
# mostly non-forest tiles). tiles overrides the draw with an explicit list.
#
# Output: reports/tables/crowns_{site}_*.csv, reports/crowns_{site}_report.md,
#         reports/figures/crowns_{site}/*.png
# =============================================================================
# dyn.load("/apps/spack/0.21/pitzer/linux-rhel9-skylake/proj/gcc/12.3.0/9.2.1-buhooyr/lib64/libproj.so", local = FALSE)
# dyn.load("/apps/spack/0.21/pitzer/linux-rhel9-skylake/gdal/gcc/12.3.0/3.7.3-wmnbnyd/lib64/libgdal.so", local = FALSE)
# library(sf)
# ---- Setup ----
# Repo root: from Rscript's --file, else the open RStudio document, else the
# working directory, walking up until config/products.yaml is found.
cs_repo_root <- function() {
  is_root <- function(d) file.exists(file.path(d, "config", "products.yaml"))
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) {
    d <- normalizePath(file.path(dirname(f), "..", ".."), mustWork = FALSE)
    if (is_root(d)) return(d)
  }
  start <- getwd()
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    p <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) "")
    if (nzchar(p)) start <- dirname(p)
  }
  d <- normalizePath(start)
  repeat {
    if (is_root(d)) return(d)
    parent <- dirname(d)
    if (parent == d) stop("Can't find the repo root from ", start,
                          ". Open this file from the repo, or setwd() into the repo.")
    d <- parent
  }
}
source(file.path(cs_repo_root(), "src", "R", "utils.R"))
cs_osc_env()
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
cfg <- cs_config(cs_repo_root())

# ---- SETTINGS (edit here when running interactively) ----
if (interactive()) {
  opts <- list(
    site           = "HARV",
    reference      = "NEON10",
    sample         = 200000,   # crowns per set used for density plots
    products       = NULL,     # e.g. c("NEON10", "NAIP30"); NULL = every product in products.yaml
    max_tiles      = 20,       # e.g. 20 for a quick look; same tiles used for every set so comparisons stay paired
    use_cache      = TRUE,     # reuse the combined crown table between sessions (rebuilt if any CSV is newer)
    save_outputs   = FALSE,    # TRUE writes tables, figures, and the report to reports/
    paired_tiles   = 30,       # number of paired 1 km tiles, or "all" eligible tiles
    tiles          = NULL,     # explicit tile list, e.g. c("725000_4705000", "726000_4705000"); overrides paired_tiles
    paired_min_ref = 1000,     # minimum reference crowns for a tile to be eligible
    paired_max_na  = 5,        # maximum % crowns without height in any set
    paired_boot    = 2000      # bootstrap replicates for ratio CIs
  )
} else {
  a <- cs_args(list(site = "REQUIRED", reference = "NEON10", sample = "200000",
                    paired_tiles = "30", tiles = NA, paired_min_ref = "1000",
                    paired_max_na = "5", paired_boot = "2000"))
  opts <- list(site = a$site, reference = a$reference, sample = as.integer(a$sample),
               products = NULL, max_tiles = NULL, use_cache = FALSE, save_outputs = TRUE,
               paired_tiles = a$paired_tiles,
               tiles = if (is.na(a$tiles)) NULL else strsplit(as.character(a$tiles), "[,; ]+")[[1]],
               paired_min_ref = as.numeric(a$paired_min_ref), paired_max_na = as.numeric(a$paired_max_na),
               paired_boot = as.integer(a$paired_boot))
}

site      <- opts$site
ref       <- opts$reference
n_sample  <- as.integer(opts$sample)
min_cells <- cfg$size_abundance$min_crowns_per_cell
chunk     <- cfg$size_abundance$chunk_size
is_subset <- !is.null(opts$max_tiles) || !is.null(opts$products)
if (opts$save_outputs && is_subset) {
  message("save_outputs ignored: products/max_tiles subset is set, and a partial report would overwrite the full one.")
  opts$save_outputs <- FALSE
}
fig_dir <- file.path(cfg$repo_root, cfg$reports_dir, "figures", paste0("crowns_", site))
tab     <- function(name) cs_rpath(cfg, "tables", paste0("crowns_", site, "_", name, ".csv"))
save_tab <- function(x, name) if (opts$save_outputs && !is.null(x)) fwrite(x, tab(name))
set.seed(1)

# ---- Load crowns ----
# Every available product x height dataset, one row per crown.
cols      <- c("crown_id", "grid_id", "Area", "Diameter", "Max_Height", "DBH", "tile")
data_dir  <- cs_spath(cfg, "crown_datasets_dir")
products  <- if (is.null(opts$products)) names(cfg$products) else opts$products
cache_rds <- file.path(data_dir, "cache", paste0(site, "_crowns.rds"))

# Files per set label, e.g. NAIP30 (NEON CHM heights) or NAIP30_morford
crown_files <- list()
for (product in products) for (h in names(cfg$height_sources)) {
  label <- if (h == "neon_chm") product else paste0(product, "_", h)
  f <- list.files(data_dir, pattern = paste0("^", site, "_", label, "_trees_.*\\.csv$"), full.names = TRUE)
  if (length(f)) crown_files[[label]] <- list(product = product, height_source = h, files = f)
}
if (!length(crown_files)) stop("No crown datasets for ", site, " in ", data_dir)

# Tile subset: drawn from tiles every set has, so per-tile comparisons stay paired
keep_tiles <- NULL
if (!is.null(opts$max_tiles)) {
  shared <- Reduce(intersect, lapply(crown_files, function(x) cs_tile_id(x$files)))
  keep_tiles <- sort(sample(shared, min(length(shared), opts$max_tiles)))
  cat("Tile subset:", length(keep_tiles), "of", length(shared), "shared tiles\n")
}

read_sets <- function() {
  sets <- list()
  for (label in names(crown_files)) {
    x <- crown_files[[label]]
    f <- if (is.null(keep_tiles)) x$files else x$files[cs_tile_id(x$files) %in% keep_tiles]
    d <- rbindlist(lapply(f, fread, select = cols), fill = TRUE)
    d[, `:=`(product = x$product, height_source = x$height_source)]
    sets[[label]] <- d
  }
  rbindlist(sets, use.names = TRUE)
}

newest_csv <- max(file.mtime(unlist(lapply(crown_files, `[[`, "files"))))
cache_ok   <- opts$use_cache && file.exists(cache_rds) && file.mtime(cache_rds) > newest_csv
if (cache_ok) {
  cat("Reading cached crown table:", cache_rds, "\n")
  dt <- readRDS(cache_rds)
  if (!is.null(opts$products)) dt <- dt[product %in% opts$products]
  if (!is.null(keep_tiles))    dt <- dt[tile %in% keep_tiles]
} else {
  dt <- read_sets()
  # Only cache the full table, so a subset never stands in for it later
  if (opts$use_cache && !is_subset) {
    dir.create(dirname(cache_rds), showWarnings = FALSE, recursive = TRUE)
    saveRDS(dt, cache_rds, compress = FALSE)
    cat("Cached crown table:", cache_rds, "\n")
  }
}
dt[, set := factor(ifelse(height_source == "neon_chm", product, paste0(product, " (", height_source, ")")))]
print(dt[, .(tiles = uniqueN(tile), crowns = .N), by = set])
invisible(gc())

lai_file <- file.path(cs_spath(cfg, "lai_dir"), paste0(site, "_gridLAI.csv"))
lai <- if (file.exists(lai_file)) fread(lai_file)[is.finite(lai_val), unique(grid_id)] else NULL

grid_file <- cs_dpath(cfg, "site_grid_file", site = site)
grid      <- if (file.exists(grid_file)) cs_read_grid(cfg, site) else NULL
area_ha   <- if (!is.null(grid)) sum(as.numeric(st_area(grid))) / 1e4 else NA_real_
# With a tile subset, per-hectare values use the area of the cells actually covered
if (!is.null(grid) && !is.null(keep_tiles))
  area_ha <- sum(as.numeric(st_area(grid[grid$grid_id %in% dt$grid_id, ]))) / 1e4

# ---- 1. Summary per product x height ----
q <- function(x, p) as.numeric(quantile(x, p, na.rm = TRUE))
cells <- dt[!is.na(grid_id), .N, by = .(set, product, height_source, grid_id)]
summary_tab <- dt[, .(
  n_tiles = uniqueN(tile), n_crowns = .N,
  crowns_per_tile_median = as.numeric(median(table(tile))),
  pct_height_na   = round(100 * mean(is.na(Max_Height)), 2),
  pct_height_zero = round(100 * mean(Max_Height <= 0, na.rm = TRUE), 2),
  pct_dbh_na      = round(100 * mean(!is.finite(DBH)), 2),
  area_p05 = q(Area, .05), area_p50 = q(Area, .5), area_p95 = q(Area, .95),
  diam_p05 = q(Diameter, .05), diam_p50 = q(Diameter, .5), diam_p95 = q(Diameter, .95),
  height_p05 = q(Max_Height, .05), height_p50 = q(Max_Height, .5), height_p95 = q(Max_Height, .95),
  dbh_mean = mean(DBH[is.finite(DBH)]),
  dbh_p05 = q(DBH, .05), dbh_p50 = q(DBH, .5), dbh_p95 = q(DBH, .95)
), by = .(set, product, height_source)]
cell_tab <- cells[, .(
  n_cells = .N,
  n_cells_eligible = sum(N >= min_cells),
  n_cells_eligible_with_lai = if (is.null(lai)) NA_integer_ else sum(N >= min_cells & grid_id %in% lai),
  crowns_per_cell_median = as.numeric(median(N)),
  alpha_array_tasks = ceiling(.N / chunk)
), by = .(set, product, height_source)]
summary_tab <- merge(summary_tab, cell_tab, by = c("set", "product", "height_source"))
summary_tab[, pct_cells_eligible := round(100 * n_cells_eligible / n_cells, 1)]
save_tab(summary_tab, "summary")

# ---- 2. Counts relative to the reference product ----
tile_counts <- dt[height_source == "neon_chm", .N, by = .(product, tile)]
cell_counts <- cells[height_source == "neon_chm", .(product, grid_id, N)]
vs_ref_tile <- vs_ref_cell <- ref_stats <- NULL
if (ref %in% tile_counts$product) {
  vs_ref_tile <- merge(tile_counts[product != ref], tile_counts[product == ref, .(tile, N_ref = N)], by = "tile")
  vs_ref_tile[, pct_diff := 100 * (N - N_ref) / N_ref]
  vs_ref_cell <- merge(cell_counts[product != ref], cell_counts[product == ref, .(grid_id, N_ref = N)],
                       by = "grid_id")
  fit_stats <- function(x, y) list(n = length(x), r2 = cor(x, y)^2, rmse = sqrt(mean((x - y)^2)),
                                   mae = mean(abs(x - y)), bias = mean(x - y))
  ref_stats <- merge(
    vs_ref_tile[, .(n_tiles = .N, median_pct_diff_per_tile = median(pct_diff),
                    wilcoxon_p = if (.N > 1) suppressWarnings(wilcox.test(N, N_ref, paired = TRUE)$p.value)
                                 else NA_real_), by = product],
    vs_ref_cell[, fit_stats(N, N_ref), by = product], by = "product")
  save_tab(vs_ref_tile, "tiles_vs_reference")
  save_tab(ref_stats, "counts_vs_reference")
} else message("Reference '", ref, "' not loaded; skipping count comparisons.")

# Wide per-cell counts, one column per product (handy for exploring)
cell_wide <- dcast(cell_counts, grid_id ~ product, value.var = "N", fill = 0L)

# ---- 3. NEON CHM vs Morford heights on identical crowns ----
hp <- hc <- NULL
if (all(c("neon_chm", "morford") %in% dt$height_source)) {
  hp <- merge(dt[height_source == "neon_chm", .(product, tile, crown_id, h_neon = Max_Height, dbh_neon = DBH)],
              dt[height_source == "morford",  .(product, tile, crown_id, h_mor = Max_Height, dbh_mor = DBH)],
              by = c("product", "tile", "crown_id"))
  hp <- hp[is.finite(h_neon) & is.finite(h_mor)]
  hc <- hp[, .(n_pairs = .N, r2 = cor(h_mor, h_neon)^2, bias_m = mean(h_mor - h_neon),
               rmse_m = sqrt(mean((h_mor - h_neon)^2)), mae_m = mean(abs(h_mor - h_neon)),
               dbh_bias_cm = mean(dbh_mor - dbh_neon, na.rm = TRUE)), by = product]
  save_tab(hc, "height_comparison")
}

# ---- 3b. Distribution differences vs the reference ----
# With millions of crowns every p-value is ~0; KS D, Wasserstein-1, and the
# median ratio are the effect sizes to report. Each set is compared with the
# reference measured with NEON CHM heights.
w1 <- function(x, y) { p <- seq(0.0005, 0.9995, length.out = 2000)
                       mean(abs(quantile(x, p, names = FALSE) - quantile(y, p, names = FALSE))) }
dist_tab <- NULL
ref_set <- dt[product == ref & height_source == "neon_chm"]
if (nrow(ref_set)) {
  rows <- list()
  for (lv in setdiff(levels(dt$set), unique(as.character(ref_set$set)))) {
    d <- dt[set == lv]
    for (v in c("Area", "Diameter", "Max_Height", "DBH")) {
      x <- d[[v]][is.finite(d[[v]])]; y <- ref_set[[v]][is.finite(ref_set[[v]])]
      if (length(x) < 2 || length(y) < 2) next
      k <- suppressWarnings(ks.test(x, y))
      rows[[length(rows) + 1]] <- data.table(set = lv, variable = v, n = length(x), n_ref = length(y),
        median = median(x), median_ref = median(y), median_ratio = median(x) / median(y),
        ks_D = unname(k$statistic), ks_p = k$p.value, wasserstein1 = w1(x, y))
    }
  }
  dist_tab <- rbindlist(rows)
  save_tab(dist_tab, "distributions_vs_reference")
}

# ---- 3c. Crowns per hectare by DBH size class ----
breaks <- c(seq(0, 80, by = 10), Inf)
size_tab <- dt[is.finite(DBH), .N, by = .(set, size_class = cut(DBH, breaks, right = FALSE,
             labels = c(paste0(head(breaks, -2), "-", breaks[-c(1, length(breaks))]), "80+")))]
size_tab[, `:=`(prop = N / sum(N), per_ha = N / area_ha), by = set]
setorder(size_tab, set, size_class)
save_tab(size_tab, "size_classes")

# ---- 3d. Paired crown counts per 1 km tile, by size class -------------------
# Real counts on a subset of tiles (no subsampling of crowns). For each set vs
# the reference: crowns per tile in each DBH, height, and crown diameter class,
# zero-filled so every tile x class pair is present. The deficit is net
# (N_ref - N per tile and class), not crown-matched: a merged or enlarged crown
# both removes trees from small classes and adds them to larger ones.
lab_breaks <- function(b) c(paste0(head(b, -2), "-", b[-c(1, length(b))]), paste0(b[length(b) - 1], "+"))
class_defs <- list(DBH        = list(col = "DBH",        breaks = c(seq(0, 80, by = 10), Inf)),
                   Max_Height = list(col = "Max_Height", breaks = c(seq(0, 35, by = 5), Inf)),
                   Diameter   = list(col = "Diameter",   breaks = c(0, 2, 4, 6, 8, 10, 15, Inf)))
paired_tab <- paired_counts <- paired_means <- tile_elig <- NULL
paired_tiles <- character()
if (nrow(ref_set) && uniqueN(dt$set) > 1) {
  ref_lv <- as.character(ref_set$set[1])
  n_all  <- uniqueN(dt$set)
  tile_elig <- dt[, .(n = .N, pct_height_na = 100 * mean(is.na(Max_Height))), by = .(set, tile)][, .(
    n_sets = .N, n_ref = sum(n[set == ref_lv]), max_pct_height_na = round(max(pct_height_na), 2)), by = tile]
  tile_elig[, eligible := n_sets == n_all & max_pct_height_na <= opts$paired_max_na &
                          n_ref >= opts$paired_min_ref]
  elig_tiles <- sort(tile_elig[eligible == TRUE, tile])
  if (!is.null(opts$tiles)) {
    paired_tiles <- unique(as.character(opts$tiles))
    bad <- setdiff(paired_tiles, tile_elig[n_sets == n_all, tile])
    if (length(bad)) stop("--tiles not present in every set: ", paste(bad, collapse = ", "))
    if (length(setdiff(paired_tiles, elig_tiles)))
      warning("Using --tiles that fail the eligibility filters: ",
              paste(setdiff(paired_tiles, elig_tiles), collapse = ", "))
  } else if (identical(as.character(opts$paired_tiles), "all")) {
    paired_tiles <- elig_tiles
  } else {
    k <- min(as.integer(opts$paired_tiles), length(elig_tiles))
    set.seed(1)
    paired_tiles <- sort(elig_tiles[sample.int(length(elig_tiles), k)])
  }
  tile_elig[, paired := tile %in% paired_tiles]
  save_tab(tile_elig[order(-paired, tile)], "paired_tiles")
  cat(sprintf("Paired tiles: %d of %d eligible (%d tiles in every set)\n",
              length(paired_tiles), length(elig_tiles), tile_elig[n_sets == n_all, .N]))
}
if (length(paired_tiles) >= 2) {
  pd <- dt[tile %in% paired_tiles]
  sets_all <- levels(dt$set)
  # Zero-filled counts per set x tile x class; "All" is the tile total
  count_var <- function(v) {
    b <- class_defs[[v]]$breaks; lv <- c(lab_breaks(b), "no value")
    cnt <- pd[, .N, by = .(set = as.character(set), tile,
                           size_class = cut(get(class_defs[[v]]$col), b, right = FALSE, labels = lab_breaks(b)))]
    cnt[, size_class := as.character(size_class)][is.na(size_class), size_class := "no value"]
    full <- CJ(set = sets_all, tile = paired_tiles, size_class = lv)
    full <- merge(full, cnt[, .(N = sum(N)), by = .(set, tile, size_class)],
                  by = c("set", "tile", "size_class"), all.x = TRUE)
    full[is.na(N), N := 0L][, `:=`(variable = v, size_class = factor(size_class, levels = lv))]
  }
  tot <- merge(CJ(set = sets_all, tile = paired_tiles), pd[, .N, by = .(set = as.character(set), tile)],
               by = c("set", "tile"), all.x = TRUE)[is.na(N), N := 0L][, `:=`(variable = "All", size_class = "all")]
  paired_counts <- rbindlist(c(list(tot), lapply(names(class_defs), count_var)), use.names = TRUE)
  paired_counts[, size_class := as.character(size_class)]
  pc <- merge(paired_counts[set != ref_lv],
              paired_counts[set == ref_lv, .(tile, variable, size_class, N_ref = N)],
              by = c("tile", "variable", "size_class"))
  pc[, diff := N - N_ref]
  setorder(pc, set, variable, size_class, tile)
  save_tab(pc[, .(set, variable, size_class, tile, N, N_ref, diff)], "paired_tile_counts")

  # Ratio of totals with a tile bootstrap (same resampled tiles for every class)
  n_t <- length(paired_tiles); n_boot <- as.integer(opts$paired_boot); ha <- n_t * 100   # 1 km tile = 100 ha
  set.seed(1)
  bidx <- matrix(sample.int(n_t, n_t * n_boot, replace = TRUE), nrow = n_t)
  boot_ratio <- function(x, y) {
    r <- colSums(matrix(x[bidx], nrow = n_t)) / colSums(matrix(y[bidx], nrow = n_t))
    r <- r[is.finite(r)]
    if (length(r)) as.numeric(quantile(r, c(.025, .975))) else c(NA_real_, NA_real_)
  }
  pwil <- function(x, y) if (any(x != y)) tryCatch(suppressWarnings(wilcox.test(x, y, paired = TRUE)$p.value),
                                                   error = function(e) NA_real_) else NA_real_
  paired_tab <- pc[, {
    ci <- boot_ratio(N, N_ref); tr <- sum(N_ref); tn <- sum(N)
    .(n_tiles = .N, ref_total = tr, total = tn,
      ref_per_ha = tr / ha, per_ha = tn / ha,
      mean_diff_per_tile = mean(diff), sd_diff_per_tile = sd(diff),
      count_ratio = tn / tr, ratio_lo95 = ci[1], ratio_hi95 = ci[2],
      pct_missed_net = 100 * (tr - tn) / tr, missed_per_ha_net = (tr - tn) / ha,
      tiles_with_deficit = sum(N < N_ref), wilcoxon_p = pwil(N, N_ref))
  }, by = .(set, variable, size_class)]
  # Class labels repeat across variables (e.g. "10-15"), so order by rank within variable
  class_rank <- function(v, cl) if (v == "All") rep(0L, length(cl)) else
    match(cl, c(lab_breaks(class_defs[[v]]$breaks), "no value"))
  paired_tab[, class_rank := class_rank(variable[1], size_class), by = variable]
  setorder(paired_tab, set, variable, class_rank)
  save_tab(paired_tab, "paired_counts_by_class")

  # Paired per-tile means of crown size, height, DBH
  mvars <- c("Area", "Diameter", "Max_Height", "DBH")
  tm <- pd[, lapply(.SD, function(x) mean(x[is.finite(x)])), by = .(set = as.character(set), tile), .SDcols = mvars]
  tm <- melt(tm, id.vars = c("set", "tile"), variable.name = "variable", value.name = "mean")
  tm <- merge(tm[set != ref_lv], tm[set == ref_lv, .(tile, variable, mean_ref = mean)], by = c("tile", "variable"))
  tm <- tm[is.finite(mean) & is.finite(mean_ref)]
  paired_means <- tm[, .(n_tiles = .N, mean_of_tile_means = mean(mean), mean_of_tile_means_ref = mean(mean_ref),
                         mean_paired_diff = mean(mean - mean_ref), sd_paired_diff = sd(mean - mean_ref),
                         wilcoxon_p = pwil(mean, mean_ref)), by = .(set, variable)]
  save_tab(paired_means, "paired_tile_means")
} else if (!is.null(tile_elig)) {
  cat("Fewer than 2 paired tiles; skipping paired counts. Relax paired_min_ref / paired_max_na or set tiles.\n")
}

# ---- 4. Figures ----
# Built into `figs`; print any one with figs$<name>. Distributions use a
# seeded sample of up to n_sample crowns per set.
set.seed(1)   # keep figure samples independent of the paired-tile draw
smp <- dt[, .SD[sample(.N, min(.N, n_sample))], by = set]
th  <- theme_bw(base_size = 11)
# ---- Set colours (fixed, so each set keeps its colour in every figure) ----
# Okabe-Ito palette (colourblind safe). One hue per product; the Morford
# height version is the lighter partner of the same hue.
set_pal <- c(
  "NEON10"           = "#000000",
  "NEON10 (morford)" = "#999999",
  "NAIP30"           = "#0072B2",
  "NAIP30 (morford)" = "#56B4E9",
  "NAIP60"           = "#D55E00",
  "NAIP60 (morford)" = "#E69F00"
)
no_col <- setdiff(levels(dt$set), names(set_pal))
if (length(no_col)) warning("No colour assigned for: ", paste(no_col, collapse = ", "))
# Every discrete colour/fill scale uses set_pal, so no per-plot edits needed
options(ggplot2.discrete.colour = function() scale_colour_manual(values = set_pal),
        ggplot2.discrete.fill   = function() scale_fill_manual(values = set_pal))
figs <- list()
fig_size <- list()   # width, height in inches for saving

figs$dbh_density <- ggplot(smp[is.finite(DBH) & DBH > 0], aes(DBH, colour = set)) + geom_density() +
  labs(x = "DBH (cm)", y = "Density", colour = NULL,
  title = paste(site, "DBH distribution"), caption = paste("Up to", n_sample, "crowns per set")) + th
figs$size_class_distribution <- ggplot(size_tab, aes(size_class, if (is.na(area_ha)) N else per_ha, fill = set)) +
  geom_col(position = position_dodge(preserve = "single")) + 
  labs(x = "DBH size class (cm)", y = if (is.na(area_ha)) "Crowns" else "Crowns per ha",
       fill = NULL, title = paste(site, "crowns by DBH size class")) + th
fig_size$size_class_distribution <- c(9, 5)
figs$crown_area_density <- ggplot(smp[Area > 0 & height_source == "neon_chm"], aes(Area, colour = set)) + geom_density() + 
  labs(x = "Crown area (m²)", y = "Density", colour = NULL, 
       title = paste(site, "crown area distribution")) + th + xlim(0,200)
figs$height_hist <- ggplot(smp[is.finite(Max_Height)], aes(Max_Height)) + geom_histogram(binwidth = 1) +
  facet_wrap(~set, scales = "free_y") +
  labs(x = "Max crown height (m)", y = "Crowns", title = paste(site, "crown heights")) + th
fig_size$height_hist <- c(10, 6)
figs$crowns_per_cell_hist <- ggplot(cells, aes(N)) + geom_histogram(bins = 60) +
  geom_vline(xintercept = min_cells, linetype = 2, colour = "firebrick") +
  facet_wrap(~set, scales = "free_y") +
  labs(x = "Crowns per 1 ha cell", y = "Cells",
       title = paste(site, "crowns per cell"), subtitle = paste("Dashed line: alpha minimum of", min_cells)) + th
fig_size$crowns_per_cell_hist <- c(10, 6)

if (!is.null(vs_ref_cell)) {
  figs$crowns_per_cell_vs_reference <- ggplot(vs_ref_cell, aes(N_ref, N)) + geom_bin2d(bins = 60) +
    geom_abline(linetype = 2) + facet_wrap(~product) + coord_equal() +
    labs(x = paste("Crowns per cell,", ref), y = "Crowns per cell", fill = "Cells",
         title = paste(site, "crowns per cell vs", ref)) + th
  fig_size$crowns_per_cell_vs_reference <- c(9, 5)
}
if (!is.null(hc)) {
  hs <- hp[, .SD[sample(.N, min(.N, n_sample))], by = product]
  figs$height_neon_vs_morford <- ggplot(hs, aes(h_neon, h_mor)) + geom_bin2d(bins = 80) + geom_abline(linetype = 2) +
    facet_wrap(~product) + coord_equal() +
    labs(x = "NEON LiDAR CHM height (m)", y = "Morford et al. height (m)", fill = "Crowns",
         title = paste(site, "crown height: NEON CHM vs Morford")) + th
  fig_size$height_neon_vs_morford <- c(9, 5)
}
if (!is.null(grid)) {
  mp <- merge(grid, cells[height_source == "neon_chm", .(grid_id, product, N)], by = "grid_id")
  mp$N_plot <- ifelse(mp$N >= min_cells, mp$N, NA)
  figs$crowns_per_cell_map <- ggplot(mp) + geom_sf(aes(fill = N_plot), colour = NA) + facet_wrap(~product) +
    scale_fill_viridis_c(na.value = "grey80") +
    labs(fill = "Crowns", title = paste(site, "crowns per 1 ha cell"),
         subtitle = paste("Grey: below alpha minimum of", min_cells)) +
    theme_void(base_size = 11) + theme(plot.background = element_rect(fill = "white", colour = NA))
  fig_size$crowns_per_cell_map <- c(10, 6)
}

if (!is.null(paired_tab)) {
  pt <- paired_tab[variable != "All" & size_class != "no value"]
  pt[, variable := factor(variable, levels = names(class_defs),
                          labels = c("DBH (cm)", "Max crown height (m)", "Crown diameter (m)"))]
  pt[, x := reorder(paste(variable, size_class, sep = "|"), class_rank)]
  figs$paired_count_ratio_by_class <- ggplot(pt, aes(x, count_ratio, colour = set)) +
             scale_x_discrete(labels = function(x) sub("^.*\\|", "", x)) +
             geom_hline(yintercept = 1, linetype = 2) +
             geom_pointrange(aes(ymin = ratio_lo95, ymax = ratio_hi95), position = position_dodge(width = 0.5)) +
             facet_wrap(~variable, scales = "free_x", ncol = 1) +
             labs(x = "Size class", y = paste("Crowns relative to", ref, "(ratio of totals)"), colour = NULL,
                  title = paste(site, "paired crown counts by size class"),
                  subtitle = paste(length(paired_tiles), "paired 1 km tiles; 95% tile-bootstrap CI; below 1 = trees missed")) +
             th + theme(axis.text.x = element_text(angle = 30, hjust = 1))
  fig_size$paired_count_ratio_by_class <- c(9, 10)
  # Real-count histograms on the paired tiles (every crown, no subsampling),
  # log-spaced bins to match the density plots. Lower panel: product minus
  # reference per bin, so the missed trees show as negative bars.
  hist_vars  <- list(DBH = "DBH (cm, log scale)", Area = "Crown area (m\u00b2, log scale)",
                     Diameter = "Crown diameter (m, log scale)")
  hist_title <- c(DBH = "DBH", Area = "crown area", Diameter = "crown diameter")
  hist_tab <- rbindlist(lapply(names(hist_vars), function(v) {
    x <- pd[[v]]; ok <- is.finite(x) & x > 0
    if (!any(ok)) return(NULL)
    b <- 10^seq(log10(min(x[ok])), log10(max(x[ok])), length.out = 61)
    h <- data.table(set = as.character(pd$set[ok]), bin = findInterval(x[ok], b, rightmost.closed = TRUE))[, .N, by = .(set, bin)]
    h <- merge(CJ(set = sets_all, bin = 1:60), h, by = c("set", "bin"), all.x = TRUE)[is.na(N), N := 0L]
    h[, `:=`(variable = v, bin_lo = b[bin], bin_hi = b[bin + 1], bin_mid = sqrt(b[bin] * b[bin + 1]))]
    h[, N_ref := N[set == ref_lv], by = bin][, diff := N - N_ref]
  }))
  save_tab(hist_tab[, .(variable, set, bin, bin_lo, bin_hi, N, N_ref, diff)], "paired_histograms")
  others <- setdiff(sets_all, ref_lv)
  for (v in unique(hist_tab$variable)) {
    hv <- hist_tab[variable == v]
    hv[, panel := factor("Crowns on paired tiles", levels = c("Crowns on paired tiles", paste("Difference from", ref)))]
    # Side-by-side bars within each log bin, one slot per non-reference set
    bars <- hv[set != ref_lv][, k := match(set, others)]
    w <- log10(bars$bin_hi / bars$bin_lo); n_o <- length(others)
    bars[, `:=`(xmin = bin_lo * 10^(w * (k - 1 + 0.1) / n_o), xmax = bin_lo * 10^(w * (k - 0.1) / n_o),
                panel = factor(paste("Difference from", ref), levels = levels(hv$panel)))]
    nm <- paste0("paired_hist_", tolower(v))
    figs[[nm]] <- ggplot() +
               geom_step(data = hv, aes(bin_lo, N, colour = set), direction = "hv") +
               geom_rect(data = bars, aes(xmin = xmin, xmax = xmax, ymin = pmin(0, diff), ymax = pmax(0, diff), fill = set)) +
               geom_hline(data = bars[1], aes(yintercept = 0), linetype = 2) +
      scale_colour_manual(values = set_pal, aesthetics = c("colour", "fill")) +
              scale_y_continuous(labels = scales::label_comma()) +
               facet_grid(panel ~ ., scales = "free_y", switch = "y") +
               labs(x = hist_vars[[v]], y = NULL, colour = NULL, fill = NULL,
                    title = paste(site, hist_title[[v]], "histogram, real counts"),
                    caption = paste0(length(paired_tiles), " paired 1 km tiles; all crowns, no subsampling. ",
                                     "Negative bars = crowns missing relative to ", ref, ".")) +
               th + theme(strip.placement = "outside", strip.background.y = element_blank())
    fig_size[[nm]] <- c(9, 7)
  }
  pcd <- pc[variable == "DBH" & size_class != "no value"]
  pcd[, size_class := factor(size_class, levels = c(lab_breaks(class_defs$DBH$breaks)))]
  figs$paired_tile_counts_dbh <- ggplot(pcd, aes(N_ref, N, colour = set)) + geom_abline(linetype = 2) + geom_point(alpha = 0.7) +
             facet_wrap(~size_class, scales = "free") +
             labs(x = paste("Crowns per tile,", ref), y = "Crowns per tile", colour = NULL,
                  title = paste(site, "paired crowns per 1 km tile by DBH class (cm)")) + th
  fig_size$paired_tile_counts_dbh <- c(11, 8)
}

figs$dbh_hist <- ggplot(smp[is.finite(DBH) & DBH > 0], aes(DBH, fill = set)) +
  geom_histogram(alpha = 0.7, position = "identity", bins = 60) +
  labs(x = "DBH (cm)", y = "Crowns", fill = NULL,
                         title = paste(site, "DBH distribution"), caption = paste("Up to", n_sample, "crowns per set")) + th

if (opts$save_outputs) {
  dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
  for (nm in names(figs)) {
    wh <- if (is.null(fig_size[[nm]])) c(8, 5) else fig_size[[nm]]
    ggsave(file.path(fig_dir, paste0(nm, ".png")), figs[[nm]], width = wh[1], height = wh[2], dpi = 200)
  }
}
cat("Figures available:", paste0("figs$", names(figs), collapse = ", "), "\n")

# ---- 5. Readiness report ----
flag <- function(s) {
  f <- character()
  if (s$pct_height_na > 5)   f <- c(f, sprintf("%.1f%% crowns without height", s$pct_height_na))
  if (s$pct_height_zero > 1) f <- c(f, sprintf("%.1f%% zero heights (unmasked nodata?)", s$pct_height_zero))
  if (s$pct_dbh_na > 5)      f <- c(f, sprintf("%.1f%% crowns without DBH", s$pct_dbh_na))
  if (s$n_cells_eligible == 0) f <- c(f, "no cells meet the crown minimum")
  if (length(f)) paste(f, collapse = "; ") else "none"
}
md <- c(paste0("# Crown dataset assessment: ", site), "",
        paste0("Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"), ". Alpha minimum: ", min_cells,
               " crowns per cell; chunk size ", chunk, "."), "",
        "| Set | Crowns | Tiles | Cells | Eligible cells | Eligible w/ LAI | Alpha tasks | Height NA % | Flags |",
        "|---|---|---|---|---|---|---|---|---|")
for (i in seq_len(nrow(summary_tab))) {
  s <- summary_tab[i]
  md <- c(md, sprintf("| %s | %s | %d | %d | %d (%.1f%%) | %s | %d | %.2f | %s |", s$set,
                      format(s$n_crowns, big.mark = ","), s$n_tiles, s$n_cells, s$n_cells_eligible,
                      s$pct_cells_eligible, ifelse(is.na(s$n_cells_eligible_with_lai), "LAI not extracted",
                      s$n_cells_eligible_with_lai), s$alpha_array_tasks, s$pct_height_na, flag(s)))
}
if (!is.null(ref_stats)) {
  md <- c(md, "", paste0("## Crown counts vs ", ref, " (NEON CHM heights)"), "",
          "| Product | Median % difference per tile | Paired Wilcoxon p | Cell R² | Cell RMSE | Cell bias |",
          "|---|---|---|---|---|---|",
          sprintf("| %s | %.1f | %.2g | %.3f | %.1f | %.1f |", ref_stats$product, ref_stats$median_pct_diff_per_tile,
                  ref_stats$wilcoxon_p, ref_stats$r2, ref_stats$rmse, ref_stats$bias))
}
if (!is.null(hc)) {
  md <- c(md, "", "## Morford vs NEON CHM height on identical crowns", "",
          "| Product | Pairs | R² | Bias (m) | RMSE (m) | DBH bias (cm) |", "|---|---|---|---|---|---|",
          sprintf("| %s | %s | %.3f | %.2f | %.2f | %.2f |", hc$product, format(hc$n_pairs, big.mark = ","),
                  hc$r2, hc$bias_m, hc$rmse_m, hc$dbh_bias_cm))
}
if (!is.null(dist_tab) && nrow(dist_tab)) {
  md <- c(md, "", paste0("## Distributions vs ", ref, " (NEON CHM)"), "",
          "KS D and Wasserstein-1 are effect sizes; with this many crowns p-values are not informative.", "",
          "| Set | Variable | Median | Median (ref) | Ratio | KS D | Wasserstein-1 |", "|---|---|---|---|---|---|---|",
          sprintf("| %s | %s | %.2f | %.2f | %.2f | %.3f | %.2f |", dist_tab$set, dist_tab$variable, dist_tab$median,
                  dist_tab$median_ref, dist_tab$median_ratio, dist_tab$ks_D, dist_tab$wasserstein1))
}
if (!is.null(paired_tab)) {
  pr <- paired_tab[variable %in% c("All", "DBH") & ref_total + total > 0]
  md <- c(md, "", paste0("## Paired crown counts per 1 km tile vs ", ref), "",
          paste0(length(paired_tiles), " tiles (list: `crowns_", site, "_paired_tiles.csv`). Real counts, no subsampling. ",
                 "Net deficit = reference minus product per tile and class; a positive % missed means fewer crowns ",
                 "than the reference. Height and crown diameter classes: `crowns_", site, "_paired_counts_by_class.csv`."), "",
          "| Set | DBH class (cm) | Ref crowns/ha | Crowns/ha | Ratio (95% CI) | Net % missed | Tiles with deficit | Wilcoxon p |",
          "|---|---|---|---|---|---|---|---|",
          sprintf("| %s | %s | %.2f | %.2f | %.2f (%.2f-%.2f) | %.1f | %d/%d | %.2g |", pr$set, pr$size_class,
                  pr$ref_per_ha, pr$per_ha, pr$count_ratio, pr$ratio_lo95, pr$ratio_hi95, pr$pct_missed_net,
                  pr$tiles_with_deficit, pr$n_tiles, pr$wilcoxon_p))
  if (nrow(paired_means))
    md <- c(md, "", "Paired per-tile means (same tiles):", "",
            "| Set | Variable | Mean of tile means | Ref | Mean paired difference | Wilcoxon p |", "|---|---|---|---|---|---|",
            sprintf("| %s | %s | %.2f | %.2f | %.2f | %.2g |", paired_means$set, paired_means$variable,
                    paired_means$mean_of_tile_means, paired_means$mean_of_tile_means_ref,
                    paired_means$mean_paired_diff, paired_means$wilcoxon_p))
}
md <- c(md, "", paste0("Figures: `reports/figures/crowns_", site, "/`. Tables: `reports/tables/crowns_", site, "_*.csv`."))
if (opts$save_outputs) {
  writeLines(md, file.path(cfg$repo_root, cfg$reports_dir, paste0("crowns_", site, "_report.md")))
}
if (interactive()) print(summary_tab[, .(set, n_crowns, n_tiles, n_cells, n_cells_eligible, pct_cells_eligible,
                                         alpha_array_tasks, pct_height_na, pct_height_zero)]) else
  cat(paste(md, collapse = "\n"), "\n")

# ---- EXPLORE (interactive only) ----
# Helpers for looking at the data yourself. Nothing here runs in batch mode.
# Objects worth knowing: dt (all crowns), cells (crowns per set x cell),
# cell_wide (cell counts, one column per product), summary_tab, ref_stats,
# dist_tab, size_tab, hp (paired NEON/Morford heights), figs.
if (interactive()) {

  # All crowns on one tile (optionally one or more sets), e.g. crowns_on("725000_4705000")
  crowns_on <- function(tile_id, sets = NULL) {
    x <- dt[tile == tile_id]
    if (!is.null(sets)) x <- x[set %in% sets]
    x
  }

  # Per-set summary for any subset of crowns, e.g. describe(dt[Max_Height > 20])
  describe <- function(x, vars = c("Area", "Diameter", "Max_Height", "DBH")) {
    melt(x, id.vars = "set", measure.vars = vars)[is.finite(value), .(
      n = .N, p05 = q(value, .05), p25 = q(value, .25), median = median(value),
      p75 = q(value, .75), p95 = q(value, .95)), by = .(set, variable)][order(variable, set)]
  }

  # Compare one variable across sets, on any subset of crowns,
  # e.g. compare_var("Max_Height"), compare_var("DBH", dt[tile == "725000_4705000"])
  compare_var <- function(v, x = smp, log_x = v %in% c("Area", "DBH")) {
    p <- ggplot(x[is.finite(get(v)) & (!log_x | get(v) > 0)], aes(.data[[v]], colour = set)) +
      geom_density() + labs(colour = NULL, title = paste(site, v)) + th
    if (log_x) p <- p + scale_x_log10()
    p
  }

  # DBH distribution of every set within one 1 ha cell, with the alpha minimum noted,
  # e.g. cell_profile(cell_wide[order(-NAIP30)]$grid_id[1])
  cell_profile <- function(id, binwidth = 2) {
    x <- dt[grid_id == id & is.finite(DBH)]
    ggplot(x, aes(DBH, fill = set)) + geom_histogram(binwidth = binwidth, position = "identity", alpha = 0.5) +
      labs(fill = NULL, title = paste(site, "cell", id),
           subtitle = paste(x[, .N, by = set][, paste0(set, ": ", N, collapse = ", ")],
                            "| alpha minimum", min_cells)) + th
  }

  # Tiles where a product departs most from the reference, e.g. worst_tiles("NAIP30")
  worst_tiles <- function(prod, n = 10) {
    if (is.null(vs_ref_tile)) stop("Reference not loaded")
    vs_ref_tile[product == prod][order(-abs(pct_diff))][seq_len(min(.N, n))]
  }

  # Examples:
  # figs$dbh_density
  # describe(dt)
  # compare_var("Diameter")
  # worst_tiles("NAIP60")
  # crowns_on(worst_tiles("NAIP60")$tile[1])[, .N, by = set]
  # cell_profile(cell_wide$grid_id[1])
  # cell_wide[, .(n = .N, NAIP30_vs_ref = median(NAIP30 / pmax(NEON10, 1)))]
}
