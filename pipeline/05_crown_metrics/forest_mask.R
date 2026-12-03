# =============================================================================
# forest_mask.R
# NLCD land-cover fractions for every 1 ha grid cell, so alpha is fitted only
# in cells that are fully (or all but a road) forested. Run once per site,
# after make_grid.R.
#
# Writes per-cell, area-weighted fractions of every NLCD class (exact pixel
# coverage, so the 30 m pixels that straddle a cell edge count by area), plus
# frac_road_core: the share of the cell covered by road-class pixels whose 8
# neighbours are all road-class too. A 1-2 pixel wide road has no core; a
# house lot, lawn, or clearing does. The pass/fail rules (config forest_mask:)
# are applied later by cs_forest_mask(), so thresholds can be changed without
# rerunning this script. Changing forest_mask.road_classes does need a rerun.
#
# Usage:  Rscript pipeline/05_crown_metrics/forest_mask.R --site HARV
# Output: {deepforest_root}/Shapefiles/{site}_grid_1ha_nlcd.csv   (data, read at fit time)
#         {deepforest_root}/Shapefiles/{site}_grid_1ha_nlcd.gpkg  (same + pass/fail, for QGIS)
#         reports/tables/forest_mask_{site}.csv                   (cells per outcome)
#         reports/figures/forest_mask_{site}.png
# =============================================================================
cs_repo_root <- function() {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) normalizePath(file.path(dirname(f), "..", "..")) else getwd()
}
source(file.path(cs_repo_root(), "src", "R", "utils.R"))
cs_osc_env()
suppressPackageStartupMessages(library(ggplot2))

args <- cs_args(list(site = "REQUIRED"))
cfg  <- cs_config(cs_repo_root())
site <- args$site
fm   <- cfg$forest_mask

grid <- cs_read_grid(cfg, site)
grid$cell_area_frac <- as.numeric(st_area(grid)) / 1e4

nlcd_file <- cs_dpath(cfg, "nlcd_file")
nlcd <- rast(nlcd_file)[[1]]
if (is.factor(nlcd)) levels(nlcd) <- NULL            # use class codes, not category labels
gv <- vect(st_transform(grid, crs(nlcd)))
# 3-pixel buffer so the neighbourhood test is complete for edge cells
nlcd <- crop(nlcd, ext(gv) + 3 * max(res(nlcd)), snap = "out")
present <- sort(unique(values(nlcd, na.rm = TRUE)))
cat("Land cover:", nlcd_file, "| res", paste(res(nlcd), collapse = " x "),
    "| classes present:", paste(present, collapse = " "), "\n")
if (!any(fm$forest_classes %in% present))
  stop("None of forest_mask.forest_classes (", paste(fm$forest_classes, collapse = ","), ") occur in ",
       basename(nlcd_file), ". Classes present: ", paste(present, collapse = " "),
       ". Check which land-cover product this file is.")

# Road-class pixels with all 8 neighbours also road-class ("core" = not linear)
road <- classify(nlcd, cbind(fm$road_classes, 1), others = 0)
road_core <- focal(road, w = 3, fun = "min", na.rm = FALSE)

# Exact-coverage extraction: one row per (cell, pixel) with the pixel's covered fraction
ex <- terra::extract(c(nlcd, road_core), gv, exact = TRUE, ID = TRUE)
names(ex)[2:3] <- c("cls", "core")
ex$grid_id <- grid$grid_id[ex$ID]
ex$cls[is.na(ex$cls)] <- -1                           # NoData
ex <- data.table::as.data.table(ex)

tot   <- ex[, .(w = sum(fraction)), by = grid_id]
bycls <- ex[, .(w = sum(fraction)), by = .(grid_id, cls)]
bycls <- merge(bycls, tot, by = "grid_id", suffixes = c("", "_tot"))
bycls[, frac := w / w_tot]
wide <- data.table::dcast(bycls, grid_id ~ cls, value.var = "frac", fill = 0)
cls_cols <- setdiff(names(wide), "grid_id")
data.table::setnames(wide, cls_cols, ifelse(cls_cols == "-1", "frac_nodata", paste0("frac_c", cls_cols)))
core <- ex[, .(frac_road_core = sum(fraction * (core %in% 1)) / sum(fraction)), by = grid_id]
maj  <- bycls[cls != -1][order(-frac)][, .SD[1], by = grid_id][, .(grid_id, majority_class = cls)]

out <- Reduce(function(a, b) merge(a, b, by = "grid_id", all.x = TRUE),
              list(data.table::data.table(grid_id = grid$grid_id, cell_area_frac = grid$cell_area_frac),
                   wide, core, maj))
if (!"frac_nodata" %in% names(out)) out$frac_nodata <- 0
fcols <- grep("^frac_", names(out), value = TRUE)
for (cc in fcols) data.table::set(out, which(is.na(out[[cc]])), cc, 0)
out$road_classes_used <- paste(sort(fm$road_classes), collapse = ";")
out$nlcd_file <- basename(nlcd_file)

csv <- cs_dpath(cfg, "site_forest_mask", site = site)
data.table::fwrite(out, csv)

# ---- QA: apply the current rules and summarise -------------------------------
m <- cs_forest_mask(cfg, site)
qa <- merge(grid[, c("grid_id")], merge(out, m[, c("grid_id", "forest_ok", "mask_reason", "frac_forest",
                                                   "frac_road", "frac_other")], by = "grid_id"), by = "grid_id")
st_write(qa, sub("\\.csv$", ".gpkg", csv), layer = "forest_mask", delete_dsn = TRUE, quiet = TRUE)

m$outcome <- ifelse(m$forest_ok, "forested (fit)", m$mask_reason)
summ <- as.data.frame(table(outcome = m$outcome))
summ$share <- round(summ$Freq / nrow(m), 3)
write.csv(summ, cs_rpath(cfg, "tables", paste0("forest_mask_", site, ".csv")), row.names = FALSE)
print(summ, row.names = FALSE)

qa$outcome <- ifelse(qa$forest_ok, "forested (fit)", qa$mask_reason)
p <- ggplot(qa) + geom_sf(aes(fill = outcome), colour = NA) +
  scale_fill_manual(values = c("forested (fit)" = "#2E7D32", not_forest = "#BDBDBD",
                               too_much_road_class = "#FB8C00", road_class_not_linear = "#E53935",
                               partial_cell = "#FFF59D")) +
  labs(title = paste(site, "1 ha cells: NLCD forest mask"),
       subtitle = sprintf("Forest = NLCD %s; road classes %s <= %.0f%% and linear; other <= %.0f%%",
                          paste(fm$forest_classes, collapse = "/"), paste(fm$road_classes, collapse = "/"),
                          100 * fm$max_road_frac, 100 * fm$max_other_frac), fill = NULL) +
  theme_void(base_size = 11) + theme(plot.background = element_rect(fill = "white", colour = NA))
ggsave(cs_rpath(cfg, "figures", paste0("forest_mask_", site, ".png")), p, width = 8, height = 8, dpi = 200)
cat("Wrote", nrow(out), "cells to", csv, "|", sum(m$forest_ok), "pass the forest mask\n")
