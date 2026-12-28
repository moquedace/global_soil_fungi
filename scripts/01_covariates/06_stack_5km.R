rm(list = ls()); gc()

# covariate stack at 5 km ------------------------------------------------------
#
# The same 146 layers of 05_gaps_and_stack.R on the 5 km grid, for the two
# analyses made at 5 km: the maps at equal sequencing depth
# (05_figures_tables/17_depth_maps.R) and the area of applicability
# (05_figures_tables/18_area_of_applicability.R). Same rules as at 250 m,
# applied to the 5 km layers (means and class fractions of each source over
# the cell, scripts 02 to 04):
# 1. valid area: the whole cell inside the Equal Earth outline and north of
#    60 S (02_grid_domain.R)
# 2. land domain: land (not ocean, not permanent water) >= 0.5 and stable
#    ice < 0.5 of the cell; where GLCLUC has no data, land of Natural Earth
#    that MODIS LC_Type1 does not call permanent ice (15) or water (17)
# 3. each layer: its gap rule, then, for the local rule, the value of the
#    cell in the 5 km fill source of 05_gaps_and_stack.R
# 4. final domain: the land domain minus the cells still empty in any layer
# The grid has 21 million cells, so each layer is handled in memory.
#
# inputs:  data/intermediate/layers_5km, glcluc_averages and fill_source_5km
#          (02 to 05); data/raw/natural_earth_countries
# outputs: data/grid/domain_final_5km.tif (uint8);
#          data/stack_5km/<layer>.tif (146 GeoTIFFs, float32, -9999) and
#          data/stack_5km/catalog.csv
# article: Text S1 (maps at equal depth) and Text S3 (area of applicability)

library(dplyr)
library(tibble)
library(terra)
library(sf)
library(future)
library(future.apply)

source(file.path(getOption("soil_fungi.root", "."), "scripts/00_config.R"))
source(file.path(project_root, "scripts", "01_covariates", "00_sources.R"))

# settings ---------------------------------------------------------------------

res <- res_fill        # 5000 m
land_min <- 0.5        # as in 02_grid_domain.R
ice_max <- 0.5
max_gap_share <- 0.001 # as in 05_gaps_and_stack.R
rules_local <- c("local", "modis_zero")
dir_fill <- file.path(dir_int, "fill_source_5km")
dir_stack5 <- file.path(project_root, "data", "stack_5km")
f_final <- file.path(paths$grid, "domain_final_5km.tif")
lc_names <- c("modis_lc_type1", "modis_lc_type3")
for (d in c(paths$grid, dir_stack5)) ensure_dir(d)

glcluc_file <- function(g) layer_file(paste0("glcluc_", g, "_2000_2020"), res)
f_nvalid <- file.path(dir_int, "glcluc_averages", "avg_n_valid_5km.tif")
layers_local <- stack_layers$layer[stack_layers$gap_rule %in% rules_local]
stop_if_missing(c(layer_file(c(stack_layers$layer, lc_names), res), f_nvalid,
                  file.path(dir_fill, paste0(layers_local, ".tif"))))

values_of <- function(f) terra::values(terra::rast(f), mat = FALSE)

# gap rules, as in 05_gaps_and_stack.R -----------------------------------------

rule_lut <- function(layer) {
  g <- sub("^glcluc_(.*)_2000_2020$", "\\1", layer)
  w <- crosswalk_igbp_glcluc[crosswalk_igbp_glcluc$group == g, ]
  lut <- rep(0, 17)
  lut[w$igbp] <- w$weight
  lut
}
apply_rule <- function(x, rule, l1, l3, lut) {
  if (rule == "modis_zero") {
    x[is.na(x) & ((l1 %in% c(15, 16)) | (l3 %in% 9))] <- 0
  }
  if (rule == "glclu_from_modis") {
    k <- is.na(x) & !is.na(l1) & l1 >= 1 & l1 <= 17
    x[k] <- lut[l1[k]]
  }
  x
}

# (1) valid area ---------------------------------------------------------------

lat_of_y <- function(y) sf::sf_project(grid$crs, "EPSG:4326", cbind(0, y))[, 2]
halfwidth_of_y <- function(y) sf::sf_project("EPSG:4326", grid$crs, cbind(180, lat_of_y(y)))[, 1]

g5 <- grid_template(res)
y <- terra::yFromRow(g5, seq_len(terra::nrow(g5)))
x <- terra::xFromCol(g5, seq_len(terra::ncol(g5)))
# narrowest half width over each row (at its edge nearer the pole)
hw <- pmin(halfwidth_of_y(y + res / 2), halfwidth_of_y(y - res / 2))
# cells in rows, as the values of terra
valid <- as.vector(t(outer(hw, abs(x) + res / 2, ">=") & lat_of_y(y) >= grid$lat_min))

# (2) land domain --------------------------------------------------------------

shp <- list.files(source_dir("natural_earth_countries"), "^ne_10m_admin_0_countries\\.shp$",
                  full.names = TRUE, recursive = TRUE)
ne <- sf::st_read(shp[1], quiet = TRUE) %>%
  dplyr::filter(ADMIN != "Antarctica") %>%
  sf::st_transform(grid$crs) %>%
  terra::vect() %>%
  terra::rasterize(g5, field = 1, background = 0, touches = TRUE) %>%
  terra::values(mat = FALSE)
nv <- values_of(f_nvalid)
l1 <- values_of(layer_file("modis_lc_type1", res))
land_share <- 1 - values_of(glcluc_file("ocean")) - values_of(glcluc_file("water_permanent"))
no_glcluc <- is.na(nv) | nv == 0
land <- ifelse(no_glcluc, ne == 1 & !is.na(l1) & !(l1 %in% c(15, 17)),
               land_share >= land_min & values_of(glcluc_file("ice_stable")) < ice_max)
land <- land & valid
if (anyNA(land)) stop("land domain with ", sum(is.na(land)), " undefined cells")
rm(ne, nv, l1, land_share, no_glcluc, valid)
gc()

# (3) gap chain per layer ------------------------------------------------------

# the layer in the cells of the land domain, after the rule and the local fill
fill_layer <- function(ly) {
  worker_setup()
  rule <- stack_layers$gap_rule[stack_layers$layer == ly]
  x0 <- values_of(layer_file(ly, res))[land]
  x1 <- apply_rule(x0, rule, values_of(layer_file("modis_lc_type1", res))[land],
                   values_of(layer_file("modis_lc_type3", res))[land], rule_lut(ly))
  x2 <- x1
  if (rule %in% rules_local) {
    e <- is.na(x1)
    x2[e] <- values_of(file.path(dir_fill, paste0(ly, ".tif")))[land][e]
  }
  list(
    tbl = tibble::tibble(layer = ly, land_cells = sum(land), gaps_before = sum(is.na(x0)),
                         filled_rule = sum(is.na(x0)) - sum(is.na(x1)),
                         filled_local = sum(is.na(x1)) - sum(is.na(x2)), gaps_left = sum(is.na(x2))),
    empty = which(is.na(x2))
  )
}
gaps <- par_lapply(stack_layers$layer, fill_layer)
gap_tbl <- dplyr::bind_rows(lapply(gaps, `[[`, "tbl"))
too_many <- gap_tbl %>% dplyr::filter(gaps_left > max_gap_share * land_cells)
if (nrow(too_many) > 0) {
  print(too_many, width = 200)
  stop("the layers above leave more than ", max_gap_share * 100, " % of the land domain empty")
}

# (4) final domain -------------------------------------------------------------

final <- land
final[which(land)[unique(unlist(lapply(gaps, `[[`, "empty")))]] <- FALSE
r <- terra::setValues(g5, as.integer(final))
names(r) <- "domain_final"
terra::writeRaster(r, f_final, overwrite = TRUE, datatype = "INT1U", gdal = wopt_byte$gdal)
message("land domain: ", sum(land), " cells; final domain: ", sum(final), " cells")
rm(r, gaps)

# (5) stack layers and catalog -------------------------------------------------

write_layer <- function(ly) {
  worker_setup()
  rule <- stack_layers$gap_rule[stack_layers$layer == ly]
  v <- apply_rule(values_of(layer_file(ly, res)), rule, values_of(layer_file("modis_lc_type1", res)),
                  values_of(layer_file("modis_lc_type3", res)), rule_lut(ly))
  if (rule %in% rules_local) {
    e <- is.na(v)
    v[e] <- values_of(file.path(dir_fill, paste0(ly, ".tif")))[e]
  }
  v[!final] <- NA
  if (anyNA(v[final])) stop(ly, ": empty cells in the final domain")
  o <- terra::setValues(grid_template(res), v)
  names(o) <- ly
  out <- file.path(dir_stack5, paste0(ly, ".tif"))
  tmp <- sub("\\.tif$", "_part.tif", out)
  terra::writeRaster(o, tmp, overwrite = TRUE, datatype = "FLT4S", NAflag = nodata_out, gdal = gdal_opt)
  replace_file(tmp, out)
}
invisible(par_lapply(stack_layers$layer, write_layer))

catalog <- stack_layers %>%
  dplyr::select(layer, factor, source, unit, label, gap_rule, resample) %>%
  dplyr::left_join(gap_tbl, by = "layer")
write_csv_project(catalog, file.path(dir_stack5, "catalog.csv"))
message("stack: ", nrow(catalog), " layers in ", dir_stack5)

# check ------------------------------------------------------------------------
# expected: 146 layers and a final domain of about 131 million km2 (5.24
# million cells of 25 km2)
