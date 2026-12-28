rm(list = ls())
gc()

# host, temperature and taxonomic gap in the observed samples: does the
# decline of the ectomycorrhizal (EcM) metrics in warm climates remain where
# an EcM host plant was recorded, and can the unnamed reads explain it?
#
# The plant genera recorded at each site come from the GloSED metadata, and
# their mycorrhizal type from root observations (FungalRoot), so the host
# class does not depend on the fungal reads.
#
# method (observed samples of the model table, 4130; nothing is predicted):
# - plant genus: EcM when at least min_ecm_share of its FungalRoot records
#   report EcM (records "Other" out); names given as a family use the share
#   of the family, with stricter limits; a few spellings and synonyms fixed
#   in the table read_as. Sample: "ecm" with one EcM genus or more,
#   "not_ecm" when every recorded plant is known and none is EcM, "unknown"
#   otherwise (no plant recorded, or a plant of unknown status)
# - sets: all; ecm_host; ecm_strict (a genus with at least strict_ecm_share
#   of EcM records); ecm_dominant (EcM genus above 49 % of the abundance);
#   ecm_clean (ecm_host without the flags of non-native plants and molds);
#   not_ecm; and ecm_host without each continent in turn
# - EcM-Lin against the taxonomic gap, two bounds: (1) rare, the expected
#   number of lineages in `depth` genus-assigned reads (Hurlbert, exact, no
#   draws), so every sample has the same number of named reads; (2) upper,
#   each unnamed OTU whose family is mostly EcM (at least half of its named
#   OTUs, 5 or more) counted as the modal lineage of that family. EcM:Sap
#   has the same upper bound, every such read counted as EcM and none as
#   saprotroph, with 0.5 added to both sides (raw and bound alike)
# - segmented regression of each response on temperature: weighted least
#   squares (w_decluster), one break searched every knot_step degrees
#   between the weighted 10th and 90th percentiles; slopes below and above.
#   Two temperatures: the leading thermal predictor of the response (from
#   observed_climate_direction.csv, 08) and bio10 for all, comparable
# - slope above the break of the full set, kept fixed, after adding the
#   sequencing depth, Dark-Gen, the vegetation (tree cover, belowground
#   biomass) and the continent (linear and squared terms)
# - ratio between the slopes above the break with and without the
#   restriction to EcM hosts: what is left of the decline when the host is
#   there. Both slopes from the same bootstrap sample
# - 95 % intervals: n_boot bootstrap samples of the 2 degree blocks of the
#   model (620), not of the samples, because of the spatial dependence
#
# limits: the plant list depends on the collector and
# tells presence, not host biomass; the host class is missing in part of the
# tropical sites; the analysis is observational.
#
# inputs: responses_glosed.csv and gsmc_genus_traits.csv (paths$responses);
#   covariates_glosed_250m.csv (paths$model_table); the GloSED files
#   (paths$glosed); measurements.csv and occurrences.csv of FungalRoot
#   (paths$raw/fungalroot); fig01_samples_biomes.csv and
#   observed_climate_direction.csv (paths$tables)
# outputs (paths$tables/host_plants/):
#   plant_status.csv       plants of the sites, FungalRoot share, status
#   samples_host.csv       samples: host class, bounds of EcM-Lin, EcM:Sap
#   segmented.csv          break and slopes per set, response, temperature
#   slope_covariates.csv   slope above the break with each covariate set
#   slope_ratio.csv        slope with EcM host over the slope of all samples
#   by_temperature.csv     medians by class of temperature and host
#   by_biome.csv           correlation with temperature inside the biomes
#   host_info.csv          date, counts, depth, settings, versions
# nothing here feeds the models.

library(dplyr)
library(tidyr)
library(readr)
library(readxl)
library(tibble)
library(stringr)
library(arrow)

source(file.path(getOption("soil_fungi.root", "."), "scripts/00_config.R"))
source(file.path(getOption("soil_fungi.root", "."), "scripts/functions/figure_common.R"))

options(scipen = 999)

# control --------------------------------------------------------------------

n_boot <- 1000
nseed <- 666
n_workers <- n_cores
knot_step <- 0.25
depth_prob <- 0.10
# host status of a plant
min_ecm_share <- 0.5
strict_ecm_share <- 0.8
family_ecm_share <- 0.8
family_not_share <- 0.05
min_family_records <- 5
# fungal family taken as EcM for the upper bounds
min_family_otus <- 5
min_family_ecm <- 0.5
# model table (model_common.R), checked
n_model_samples <- 4130
n_model_blocks <- 620
spatial_block_size_deg <- 2
decluster_cell_deg <- 0.5
status_modelled <- c("in_domain", "moved_coast", "moved_no_covariate")
targets <- responses$target_var
temp_common <- "chelsa_bio10"
temp_breaks <- c(-Inf, 10, 14, 18, 22, 26, Inf)
sapro_parts <- c("soil_saprotroph", "litter_saprotroph", "wood_saprotroph",
                 "unspecified_saprotroph", "dung_saprotroph")

# names of the plant list that FungalRoot has under another name: spelling
# (Allocasurina, acacia, Cupresus, Scorodofleus, Allangium), synonyms
# (Padus = Prunus, Chosenia = Salix, Chamaenerion = Epilobium) and a genus
# without records read by its family (Pseudomonotes, Dipterocarpaceae)
read_as <- tibble::tribble(
  ~taxon,          ~plant,
  "Allocasurina",  "Allocasuarina",
  "acacia",        "Acacia",
  "Cupresus",      "Cupressus",
  "Scorodofleus",  "Scorodophloeus",
  "Allangium",     "Alangium",
  "Padus",         "Prunus",
  "Chosenia",      "Salix",
  "Chamaenerion",  "Epilobium",
  "Pseudomonotes", "Dipterocarpaceae"
)

dir_fr <- file.path(paths$raw, "fungalroot")
dir_out <- ensure_dir(file.path(paths$tables, "host_plants"))
file_resp <- file.path(paths$responses, "responses_glosed.csv")
file_cov <- file.path(paths$model_table, "covariates_glosed_250m.csv")
file_traits <- file.path(paths$responses, "gsmc_genus_traits.csv")
file_meta <- file.path(paths$glosed, "GloSED__SampleMetadata.xlsx")
file_otu <- file.path(paths$glosed, "GloSED__OTU_table.parquet")
file_tax <- file.path(paths$glosed, "GloSED__Taxonomy.parquet")
file_fr_meas <- file.path(dir_fr, "measurements.csv")
file_fr_occ <- file.path(dir_fr, "occurrences.csv")
file_biomes <- file.path(paths$tables, "fig01_samples_biomes.csv")
file_climate <- file.path(paths$tables, "observed_climate_direction.csv")
stop_if_missing(c(file_resp, file_cov, file_traits, file_meta, file_otu, file_tax, file_fr_meas,
                  file_fr_occ, file_biomes, file_climate))
t1 <- Sys.time()

# helpers --------------------------------------------------------------------

say <- function(...) message(format(Sys.time(), "%H:%M:%S"), " ", ...)

# a table rounded to 4 decimals
publish_table <- function(x, name) {
  x <- x %>% dplyr::mutate(dplyr::across(tidyselect::where(is.double), ~ round(.x, 4)))
  write_csv_project(x, file.path(dir_out, name))
  say(name, " (", nrow(x), " rows)")
}

# weighted Spearman (weighted Pearson of the ranks) and weighted quantile, as
# in 08_figureS1_climate_direction.R
wspearman <- function(x, y, w) {
  stats::cov.wt(cbind(rank(x), rank(y)), wt = w / sum(w), cor = TRUE)$cor[1, 2]
}
wquantile <- function(x, w, p) {
  o <- order(x)
  cw <- cumsum(w[o]) / sum(w)
  x[o][which(cw >= p)[1]]
}

# missing taxa and modal value, as in 03_responses.R
clean_taxon <- function(x) {
  x <- stringr::str_trim(stringr::str_replace(as.character(x), "^\\((.*)\\)$", "\\1"))
  bad <- is.na(x) | x == "" | x == "." |
    stringr::str_detect(
      x,
      stringr::regex("_gen_|_fam_|_ord_|incertae|unclassified|unidentified|^na$", ignore_case = TRUE)
    )
  x[bad] <- NA_character_
  x
}
stat_mode <- function(x) {
  x <- x[!is.na(x) & x != ""]
  if (length(x) == 0) return(NA_character_)
  names(sort(table(x), decreasing = TRUE))[1]
}

# terms of the segmented line: value at the break, slope below, slope above
seg_terms <- function(x, k) cbind(1, pmin(x - k, 0), pmax(x - k, 0))

# best break among the knots, with its slopes
fit_segmented <- function(x, y, w, knots) {
  sw <- sqrt(w)
  rss <- vapply(knots, function(k) {
    sum(stats::.lm.fit(seg_terms(x, k) * sw, y * sw)$residuals^2)
  }, numeric(1))
  k <- knots[which.min(rss)]
  b <- stats::lm.fit(seg_terms(x, k) * sw, y * sw)$coefficients
  c(k, b[[2]], b[[3]], b[[3]] - b[[2]], min(rss))
}

# slope above a fixed break, with other terms in z (NULL for none)
slope_above <- function(x, y, w, k, z = NULL) {
  sw <- sqrt(w)
  stats::lm.fit(cbind(seg_terms(x, k), z) * sw, y * sw)$coefficients[[3]]
}

# rows of one bootstrap sample of the blocks
boot_rows <- function(rows) {
  unlist(rows[sample.int(length(rows), replace = TRUE)], use.names = FALSE)
}

# jobs of the workers: each one has its own seed, so the result does not
# depend on the order in which the workers take them
run_segmented <- function(job) {
  set.seed(job$seed)
  knots <- seq(job$knot_lo, job$knot_hi, by = job$step)
  est <- fit_segmented(job$x, job$y, job$w, knots)
  rows <- split(seq_along(job$x), job$block)
  bt <- vapply(seq_len(job$n_boot), function(b) {
    i <- boot_rows(rows)
    fit_segmented(job$x[i], job$y[i], job$w[i], knots)[1:4]
  }, numeric(4))
  ci <- apply(bt, 1, stats::quantile, probs = c(0.025, 0.975), na.rm = TRUE, names = FALSE)
  sw <- sqrt(job$w)
  rss_mean <- sum(stats::.lm.fit(cbind(sw), job$y * sw)$residuals^2)
  rss_line <- sum(stats::.lm.fit(cbind(1, job$x) * sw, job$y * sw)$residuals^2)
  data.frame(
    job$label,
    n = length(job$x), blocks = length(rows),
    break_c = est[1], break_lo = ci[1, 1], break_hi = ci[2, 1],
    below = est[2], below_lo = ci[1, 2], below_hi = ci[2, 2],
    above = est[3], above_lo = ci[1, 3], above_hi = ci[2, 3],
    change = est[4], change_lo = ci[1, 4], change_hi = ci[2, 4],
    r2_line = 1 - rss_line / rss_mean, r2_segmented = 1 - est[5] / rss_mean,
    sd_response = stats::sd(job$y)
  )
}
run_covariates <- function(job) {
  set.seed(job$seed)
  rows <- split(seq_along(job$x), job$block)
  est <- slope_above(job$x, job$y, job$w, job$k, job$z)
  bt <- vapply(seq_len(job$n_boot), function(b) {
    i <- boot_rows(rows)
    slope_above(job$x[i], job$y[i], job$w[i], job$k, if (is.null(job$z)) NULL else job$z[i, , drop = FALSE])
  }, numeric(1))
  ci <- stats::quantile(bt, c(0.025, 0.975), na.rm = TRUE, names = FALSE)
  data.frame(job$label, n = length(job$x), break_fixed = job$k, above = est, above_lo = ci[1], above_hi = ci[2])
}
run_ratio <- function(job) {
  set.seed(job$seed)
  rows <- split(seq_along(job$x), job$block)
  two <- function(i) {
    h <- i[job$host[i]]
    c(slope_above(job$x[i], job$y[i], job$w[i], job$k), slope_above(job$x[h], job$y[h], job$w[h], job$k))
  }
  est <- two(seq_along(job$x))
  bt <- vapply(seq_len(job$n_boot), function(b) two(boot_rows(rows)), numeric(2))
  ci <- stats::quantile(bt[2, ] / bt[1, ], c(0.025, 0.975), na.rm = TRUE, names = FALSE)
  data.frame(
    job$label,
    n_all = length(job$x), n_host = sum(job$host), break_fixed = job$k,
    above_all = est[1], above_host = est[2],
    ratio = est[2] / est[1], ratio_lo = ci[1], ratio_hi = ci[2]
  )
}

# samples of the model table --------------------------------------------------

resp <- readr::read_csv2(
  file_resp,
  col_select = dplyr::all_of(c("sample_id", "longitude", "latitude", "continent", "flag_non_native",
                               "flag_molds_5sd", "reads_fungi", targets)),
  col_types = readr::cols(sample_id = "c", continent = "c", .default = "d"),
  show_col_types = FALSE
)
covs <- readr::read_csv2(
  file_cov,
  col_select = dplyr::all_of(c("sample_id", "location_status", "chelsa_bio08", "chelsa_bio10",
                               "forest_treecover_2000", "biomass_bgb_carbon_2010")),
  col_types = readr::cols(sample_id = "c", location_status = "c", .default = "d"),
  show_col_types = FALSE
)
biomes <- read_csv_pt(file_biomes) %>%
  dplyr::transmute(sample_id = as.character(sample_id), biome, biome_group)
# blocks and weights: the code of read_model_data() (model_common.R, which
# needs the modelling packages to be sourced)
samples <- resp %>%
  dplyr::inner_join(covs, by = "sample_id") %>%
  dplyr::filter(location_status %in% status_modelled) %>%
  dplyr::mutate(
    spatial_block = paste0(floor(latitude / spatial_block_size_deg), "_", floor(longitude / spatial_block_size_deg)),
    thin_cell_05 = paste0(floor(latitude / decluster_cell_deg), "_", floor(longitude / decluster_cell_deg))
  ) %>%
  dplyr::group_by(thin_cell_05) %>%
  dplyr::mutate(w_raw = 1 / dplyr::n()) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    w_decluster = w_raw / mean(w_raw),
    log_reads = log(reads_fungi),
    continent = dplyr::coalesce(continent, "none")
  ) %>%
  dplyr::left_join(biomes, by = "sample_id")
if (nrow(samples) != n_model_samples || dplyr::n_distinct(samples$spatial_block) != n_model_blocks ||
    anyDuplicated(samples$sample_id)) {
  stop("the samples are not those of the model table: ", nrow(samples), " samples, ",
       dplyr::n_distinct(samples$spatial_block), " blocks")
}
say("samples: ", nrow(samples), ", blocks: ", dplyr::n_distinct(samples$spatial_block))

# leading thermal predictor of each response: the first of its three leading
# climatic predictors (08) that is a temperature, not a range or a ratio;
# Div-q1 is out (led by precipitation)
temp_lead <- read_csv_pt(file_climate) %>%
  dplyr::distinct(target_var, rank_climate, predictor) %>%
  dplyr::filter(target_var != "fungi_q1",
                predictor %in% paste0("chelsa_bio", c("01", "05", "06", "08", "09", "10", "11"))) %>%
  dplyr::arrange(target_var, rank_climate) %>%
  dplyr::group_by(target_var) %>%
  dplyr::slice_head(n = 1) %>%
  dplyr::ungroup()
print(temp_lead)
if (!all(temp_lead$predictor %in% names(samples))) stop("leading temperature not among the columns read")
lead_of <- function(t) {
  p <- temp_lead$predictor[temp_lead$target_var == t]
  if (length(p) == 1) p else temp_common
}

# plants and hosts -------------------------------------------------------------

fr_type <- readr::read_csv(file_fr_meas, col_types = readr::cols(.default = "c"), progress = FALSE) %>%
  dplyr::filter(measurementType == "Mycorrhiza type", !is.na(measurementValue), measurementValue != "Other") %>%
  dplyr::transmute(ID = `Core ID`, is_ecm = grepl("EcM", measurementValue, fixed = TRUE))
fr_taxa <- readr::read_csv(file_fr_occ, col_types = readr::cols(.default = "c"), progress = FALSE) %>%
  dplyr::select(ID, genus, family)
fr <- fr_type %>%
  dplyr::inner_join(fr_taxa, by = "ID")
fr_genus <- fr %>%
  dplyr::filter(!is.na(genus)) %>%
  dplyr::group_by(plant = genus) %>%
  dplyr::summarise(records = dplyr::n(), ecm_share = mean(is_ecm), .groups = "drop") %>%
  dplyr::mutate(
    level = "genus",
    status = dplyr::if_else(ecm_share >= min_ecm_share, "ecm", "not_ecm")
  )
fr_family <- fr %>%
  dplyr::filter(!is.na(family), !family %in% fr_genus$plant) %>%
  dplyr::group_by(plant = family) %>%
  dplyr::summarise(records = dplyr::n(), ecm_share = mean(is_ecm), .groups = "drop") %>%
  dplyr::filter(records >= min_family_records) %>%
  dplyr::mutate(
    level = "family",
    status = dplyr::case_when(
      ecm_share >= family_ecm_share ~ "ecm",
      ecm_share <= family_not_share ~ "not_ecm",
      TRUE ~ "unknown"
    )
  )
fr_status <- dplyr::bind_rows(fr_genus, fr_family)

plants <- readxl::read_excel(file_meta, sheet = "GloSED_metadata", col_types = "text") %>%
  dplyr::transmute(sample_id = SampleID, any = Veg_taxa_over_0pct, dominant = Veg_taxa_over_49pct) %>%
  dplyr::filter(sample_id %in% samples$sample_id) %>%
  tidyr::pivot_longer(c("any", "dominant"), names_to = "plant_list", values_to = "taxa") %>%
  dplyr::filter(!is.na(taxa)) %>%
  tidyr::separate_rows(taxa, sep = "[;,/]+") %>%
  dplyr::transmute(sample_id, plant_list, taxon = stringr::str_trim(taxa)) %>%
  dplyr::filter(taxon != "") %>%
  dplyr::distinct() %>%
  dplyr::left_join(read_as, by = "taxon") %>%
  dplyr::mutate(plant = dplyr::coalesce(plant, taxon)) %>%
  dplyr::left_join(fr_status, by = "plant") %>%
  dplyr::mutate(status = dplyr::coalesce(status, "unknown"))
plant_status <- plants %>%
  dplyr::filter(plant_list == "any") %>%
  dplyr::group_by(taxon, plant, level, records, ecm_share, status) %>%
  dplyr::summarise(samples = dplyr::n(), .groups = "drop") %>%
  dplyr::arrange(dplyr::desc(samples))
host <- plants %>%
  dplyr::group_by(sample_id, plant_list) %>%
  dplyr::summarise(
    with_ecm = any(status == "ecm"),
    with_strict = any(status == "ecm" & ecm_share >= strict_ecm_share),
    all_not = all(status == "not_ecm"),
    .groups = "drop"
  ) %>%
  dplyr::mutate(host = dplyr::case_when(with_ecm ~ "ecm", all_not ~ "not_ecm", TRUE ~ "unknown")) %>%
  dplyr::select(sample_id, plant_list, host, with_strict) %>%
  tidyr::pivot_wider(names_from = plant_list, values_from = c(host, with_strict))
samples <- samples %>%
  dplyr::left_join(host, by = "sample_id") %>%
  dplyr::mutate(
    plants_recorded = !is.na(host_any),
    host_any = dplyr::coalesce(host_any, "unknown"),
    host_dominant = dplyr::coalesce(host_dominant, "unknown"),
    host_strict = dplyr::coalesce(with_strict_any, FALSE)
  ) %>%
  dplyr::select(-with_strict_any, -with_strict_dominant)
say("host class: ", paste(names(table(samples$host_any)), table(samples$host_any), collapse = ", "))

# bounds of the taxonomic gap --------------------------------------------------

traits <- readr::read_csv2(file_traits, col_types = readr::cols(.default = "c"), show_col_types = FALSE) %>%
  dplyr::select(genus, primary_lifestyle, lineage = ectomycorrhiza_lineage)
otu <- arrow::read_parquet(file_otu) %>%
  tibble::as_tibble() %>%
  dplyr::transmute(sample_id = as.character(SampleID), otu = OTU, reads = as.numeric(Abundance)) %>%
  dplyr::filter(reads > 0, sample_id %in% samples$sample_id)
tax <- arrow::read_parquet(file_tax, col_select = c("OTU", "Kingdom", "Family", "Genus")) %>%
  tibble::as_tibble() %>%
  dplyr::filter(Kingdom == "Fungi") %>%
  dplyr::transmute(otu = OTU, family = clean_taxon(Family), genus = clean_taxon(Genus)) %>%
  dplyr::left_join(traits, by = "genus")
fungal_family <- tax %>%
  dplyr::filter(!is.na(genus), !is.na(family)) %>%
  dplyr::group_by(family) %>%
  dplyr::summarise(
    named_otus = dplyr::n(),
    ecm_otu_share = mean(!is.na(lineage)),
    family_lineage = stat_mode(lineage),
    .groups = "drop"
  ) %>%
  dplyr::filter(named_otus >= min_family_otus, ecm_otu_share >= min_family_ecm)
say("fungal families taken as EcM for the upper bound: ", nrow(fungal_family))
tax <- tax %>%
  dplyr::left_join(fungal_family %>% dplyr::select(family, family_lineage), by = "family") %>%
  dplyr::mutate(
    hidden_ecm = is.na(genus) & !is.na(family_lineage),
    lineage_upper = dplyr::if_else(hidden_ecm, family_lineage, lineage)
  )
fungi <- otu %>%
  dplyr::inner_join(tax, by = "otu")
rm(otu, tax)
gc()

gap <- fungi %>%
  dplyr::group_by(sample_id) %>%
  dplyr::summarise(
    reads_all = sum(reads),
    reads_named = sum(reads[!is.na(genus)]),
    reads_unnamed = sum(reads[is.na(genus)]),
    reads_unnamed_family = sum(reads[is.na(genus) & !is.na(family)]),
    reads_hidden_ecm = sum(reads[hidden_ecm]),
    reads_ecm = sum(reads[primary_lifestyle %in% "ectomycorrhizal"]),
    reads_sapro = sum(reads[primary_lifestyle %in% sapro_parts]),
    lineage_check = dplyr::n_distinct(lineage[!is.na(lineage)]),
    ecm_lineage_upper = as.numeric(dplyr::n_distinct(lineage_upper[!is.na(lineage_upper)])),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    ecm_sapro_half = log((reads_ecm + 0.5) / (reads_sapro + 0.5)),
    ecm_sapro_upper = log((reads_ecm + reads_hidden_ecm + 0.5) / (reads_sapro + 0.5))
  )

# expected lineages in `depth` named reads: sum over the lineages of
# 1 - C(N - n_i, depth) / C(N, depth)
depth_named <- floor(stats::quantile(gap$reads_named, depth_prob, type = 7, names = FALSE))
rare <- fungi %>%
  dplyr::filter(!is.na(genus)) %>%
  dplyr::group_by(sample_id, lineage) %>%
  dplyr::summarise(n_lineage = sum(reads), .groups = "drop") %>%
  dplyr::group_by(sample_id) %>%
  dplyr::mutate(n_named = sum(n_lineage)) %>%
  dplyr::ungroup() %>%
  dplyr::filter(n_named >= depth_named) %>%
  dplyr::mutate(
    p_drawn = 1 - exp(lchoose(n_named - n_lineage, depth_named) - lchoose(n_named, depth_named)),
    p_seen = dplyr::if_else(is.na(lineage), 0, p_drawn)
  ) %>%
  dplyr::group_by(sample_id) %>%
  dplyr::summarise(ecm_lineage_rare = sum(p_seen), .groups = "drop")
rm(fungi)
gc()

samples <- samples %>%
  dplyr::left_join(gap, by = "sample_id") %>%
  dplyr::left_join(rare, by = "sample_id")
# the copy of the code gives the responses of 03_responses.R
max_diff <- c(
  reads = max(abs(samples$reads_all - samples$reads_fungi)),
  lineages = max(abs(samples$lineage_check - samples$ecm_lineage_q0)),
  dark = max(abs(samples$reads_unnamed / samples$reads_all - samples$dark_genus_frac))
)
print(signif(max_diff, 3))
if (any(is.na(max_diff)) || any(max_diff > 1e-6)) stop("the recomputed values do not match responses_glosed.csv")
say("named reads: depth ", depth_named, ", samples at or above it: ", sum(!is.na(samples$ecm_lineage_rare)))

# jobs -------------------------------------------------------------------------

is_host <- samples$host_any == "ecm"
sets <- list(
  all = rep(TRUE, nrow(samples)),
  ecm_host = is_host,
  ecm_strict = is_host & samples$host_strict,
  ecm_dominant = samples$host_dominant == "ecm",
  ecm_clean = is_host & samples$flag_non_native %in% 0 & samples$flag_molds_5sd %in% 0,
  not_ecm = samples$host_any == "not_ecm"
)
for (v in setdiff(sort(unique(samples$continent)), "none")) {
  sets[[paste0("ecm_host_no_", gsub(" ", "_", tolower(v)))]] <- is_host & samples$continent != v
}

# responses and bounds, with the temperature of the response they belong to
vars <- tibble::tibble(
  variable = c(targets, "ecm_lineage_rare", "ecm_lineage_upper", "ecm_sapro_half", "ecm_sapro_upper"),
  target_var = c(targets, "ecm_lineage_q0", "ecm_lineage_q0", "ecm_sapro_logratio", "ecm_sapro_logratio")
) %>%
  dplyr::filter(variable != "fungi_q1")
vars$temp_lead <- vapply(vars$target_var, lead_of, character(1), USE.NAMES = FALSE)

jobs_seg <- list()
for (s in names(sets)) {
  for (j in seq_len(nrow(vars))) {
    for (tv in unique(c(vars$temp_lead[j], temp_common))) {
      keep <- which(sets[[s]] & is.finite(samples[[vars$variable[j]]]) & is.finite(samples[[tv]]))
      x <- samples[[tv]][keep]
      w <- samples$w_decluster[keep]
      jobs_seg[[length(jobs_seg) + 1]] <- list(
        label = data.frame(set = s, variable = vars$variable[j], temperature = tv,
                           leading = tv == vars$temp_lead[j]),
        x = x, y = samples[[vars$variable[j]]][keep], w = w, block = samples$spatial_block[keep],
        knot_lo = ceiling(wquantile(x, w, 0.10) / knot_step) * knot_step,
        knot_hi = floor(wquantile(x, w, 0.90) / knot_step) * knot_step,
        step = knot_step, n_boot = n_boot, seed = nseed + length(jobs_seg)
      )
    }
  }
}

# the workers get the functions, not the tables: each job has its data
cl <- parallel::makeCluster(n_workers, type = "PSOCK")
parallel::clusterExport(cl, c("seg_terms", "fit_segmented", "slope_above", "boot_rows"))
say("segmented regressions: ", length(jobs_seg), " with ", n_boot, " bootstrap samples, ", n_workers, " workers")
segmented <- dplyr::bind_rows(parallel::parLapplyLB(cl, jobs_seg, run_segmented, chunk.size = 1))

# the break of the full set, kept for the next two comparisons
break_all <- function(v, tv) {
  segmented$break_c[segmented$set == "all" & segmented$variable == v & segmented$temperature == tv]
}

cov_sets <- list(
  temperature = character(0),
  reads = "log_reads",
  reads_dark = c("log_reads", "dark_genus_frac"),
  vegetation = c("forest_treecover_2000", "biomass_bgb_carbon_2010"),
  continent = "continent",
  all_terms = c("log_reads", "dark_genus_frac", "forest_treecover_2000", "biomass_bgb_carbon_2010", "continent")
)
# linear and squared terms of the numeric covariates, indicators of the
# continent; NULL without covariates
covariate_terms <- function(d, covs) {
  terms <- lapply(covs, function(v) {
    if (is.numeric(d[[v]])) {
      z <- as.numeric(scale(d[[v]]))
      return(cbind(z, z^2))
    }
    stats::model.matrix(~ factor(d[[v]]))[, -1, drop = FALSE]
  })
  if (length(terms) == 0) NULL else do.call(cbind, terms)
}
jobs_cov <- list()
jobs_ratio <- list()
vars_ecm <- vars %>%
  dplyr::filter(target_var %in% c("ecm_lineage_q0", "ecm_am_logratio", "ecm_sapro_logratio"))
for (j in seq_len(nrow(vars_ecm))) {
  v <- vars_ecm$variable[j]
  for (tv in unique(c(vars_ecm$temp_lead[j], temp_common))) {
    k <- break_all(v, tv)
    for (s in c("all", "ecm_host")) {
      keep <- which(sets[[s]] & is.finite(samples[[v]]))
      for (cs in names(cov_sets)) {
        jobs_cov[[length(jobs_cov) + 1]] <- list(
          label = data.frame(set = s, variable = v, temperature = tv, covariates = cs),
          x = samples[[tv]][keep], y = samples[[v]][keep], w = samples$w_decluster[keep],
          block = samples$spatial_block[keep], k = k, z = covariate_terms(samples[keep, ], cov_sets[[cs]]),
          n_boot = n_boot, seed = nseed + length(jobs_cov)
        )
      }
    }
    keep <- which(is.finite(samples[[v]]))
    jobs_ratio[[length(jobs_ratio) + 1]] <- list(
      label = data.frame(variable = v, temperature = tv),
      x = samples[[tv]][keep], y = samples[[v]][keep], w = samples$w_decluster[keep],
      block = samples$spatial_block[keep], host = is_host[keep], k = k,
      n_boot = n_boot, seed = nseed + length(jobs_ratio)
    )
  }
}
say("slopes with covariates: ", length(jobs_cov), "; ratios: ", length(jobs_ratio))
slope_covariates <- dplyr::bind_rows(parallel::parLapplyLB(cl, jobs_cov, run_covariates, chunk.size = 1))
slope_ratio <- dplyr::bind_rows(parallel::parLapplyLB(cl, jobs_ratio, run_ratio, chunk.size = 1))
parallel::stopCluster(cl)

# medians by temperature and correlation inside the biomes ---------------------

vars_table <- c("ecm_lineage_q0", "ecm_lineage_rare", "ecm_lineage_upper", "ecm_am_logratio",
                "ecm_sapro_logratio", "dark_genus_frac")
by_temperature <- samples %>%
  dplyr::mutate(temp_class = cut(.data[[temp_common]], temp_breaks)) %>%
  dplyr::select(sample_id, spatial_block, w_decluster, host_any, temp_class, dplyr::all_of(vars_table)) %>%
  tidyr::pivot_longer(dplyr::all_of(vars_table), names_to = "variable", values_to = "value") %>%
  dplyr::filter(is.finite(value)) %>%
  dplyr::group_by(variable, host_any, temp_class) %>%
  dplyr::summarise(
    n = dplyr::n(),
    blocks = dplyr::n_distinct(spatial_block),
    median_w = wquantile(value, w_decluster, 0.5),
    p25_w = wquantile(value, w_decluster, 0.25),
    p75_w = wquantile(value, w_decluster, 0.75),
    .groups = "drop"
  )
by_biome <- dplyr::bind_rows(
  samples %>% dplyr::mutate(set = "all"),
  samples %>% dplyr::filter(host_any == "ecm") %>% dplyr::mutate(set = "ecm_host")
) %>%
  dplyr::filter(!is.na(biome)) %>%
  dplyr::group_by(set, biome_group, biome) %>%
  dplyr::filter(dplyr::n() >= 30, dplyr::n_distinct(spatial_block) >= 10) %>%
  dplyr::summarise(
    n = dplyr::n(),
    blocks = dplyr::n_distinct(spatial_block),
    temp_p10 = wquantile(.data[[temp_common]], w_decluster, 0.10),
    temp_p90 = wquantile(.data[[temp_common]], w_decluster, 0.90),
    rho_ecm_lineage = wspearman(.data[[temp_common]], ecm_lineage_q0, w_decluster),
    rho_ecm_am = wspearman(.data[[temp_common]], ecm_am_logratio, w_decluster),
    rho_ecm_sapro = wspearman(.data[[temp_common]], ecm_sapro_logratio, w_decluster),
    .groups = "drop"
  )

# write ------------------------------------------------------------------------

info <- tibble::tibble(
  key = c("date", "n_samples", "n_plants_recorded", "n_ecm_host", "n_not_ecm", "n_unknown", "n_ecm_strict",
          "n_ecm_dominant", "depth_named_reads", "n_rarefied", "ecm_fungal_families", "n_boot", "seed",
          "min_ecm_share", "strict_ecm_share", "R", "dplyr", "arrow"),
  value = as.character(c(
    format(Sys.time(), "%Y-%m-%d %H:%M"), nrow(samples), sum(samples$plants_recorded), sum(is_host),
    sum(samples$host_any == "not_ecm"), sum(samples$host_any == "unknown"), sum(sets$ecm_strict),
    sum(sets$ecm_dominant), depth_named, sum(!is.na(samples$ecm_lineage_rare)), nrow(fungal_family), n_boot,
    nseed, min_ecm_share, strict_ecm_share, R.version.string, as.character(utils::packageVersion("dplyr")),
    as.character(utils::packageVersion("arrow"))
  ))
)
samples_out <- samples %>%
  dplyr::select(dplyr::all_of(c(
    "sample_id", "biome", "biome_group", "continent", "spatial_block", "w_decluster", "chelsa_bio08",
    "chelsa_bio10", "plants_recorded", "host_any", "host_dominant", "host_strict", "reads_named",
    "reads_unnamed", "reads_unnamed_family", "reads_hidden_ecm", targets, "ecm_lineage_rare",
    "ecm_lineage_upper", "ecm_sapro_half", "ecm_sapro_upper"
  )))
publish_table(plant_status, "plant_status.csv")
publish_table(samples_out, "samples_host.csv")
publish_table(segmented, "segmented.csv")
publish_table(slope_covariates, "slope_covariates.csv")
publish_table(slope_ratio, "slope_ratio.csv")
publish_table(by_temperature, "by_temperature.csv")
publish_table(by_biome, "by_biome.csv")
publish_table(info, "host_info.csv")

# check ------------------------------------------------------------------------

ci_txt <- function(a, lo, hi, d = 2) sprintf(paste0("%.", d, "f [%.", d, "f, %.", d, "f]"), a, lo, hi)
sets_main <- c("all", "ecm_host", "ecm_strict", "ecm_dominant", "ecm_clean", "not_ecm")
vars_main <- c("ecm_lineage_q0", "ecm_am_logratio", "ecm_sapro_logratio")
print(info, n = Inf)
message("plants of unknown status, most frequent:")
print(plant_status %>% dplyr::filter(status == "unknown") %>% dplyr::select(taxon, samples) %>% utils::head(12))
message("segmented regression, leading temperature:")
print(segmented %>%
        dplyr::filter(leading, set %in% sets_main) %>%
        dplyr::transmute(set, variable, n, blocks,
                         break_txt = ci_txt(break_c, break_lo, break_hi, 1),
                         below_txt = ci_txt(below, below_lo, below_hi, 3),
                         above_txt = ci_txt(above, above_lo, above_hi, 3)) %>%
        tibble::as_tibble(), n = Inf, width = Inf)
message("EcM host without each continent, leading temperature:")
print(segmented %>%
        dplyr::filter(leading, grepl("_no_", set), variable %in% vars_main) %>%
        dplyr::transmute(set, variable, n, break_c = round(break_c, 1),
                         above_txt = ci_txt(above, above_lo, above_hi, 3)) %>%
        tibble::as_tibble(), n = Inf, width = Inf)
message("slope above the break with covariates:")
print(slope_covariates %>%
        dplyr::transmute(variable, temperature, set, covariates, above_txt = ci_txt(above, above_lo, above_hi, 3)) %>%
        tidyr::pivot_wider(names_from = set, values_from = above_txt), n = Inf, width = Inf)
message("what is left of the decline where an EcM host was recorded (ratio of the slopes):")
print(slope_ratio %>%
        dplyr::transmute(variable, temperature, break_fixed, above_all = round(above_all, 3),
                         above_host = round(above_host, 3), ratio_txt = ci_txt(ratio, ratio_lo, ratio_hi)) %>%
        tibble::as_tibble(), n = Inf, width = Inf)
message("weighted medians by temperature of the warmest quarter (bio10):")
print(by_temperature %>%
        dplyr::filter(host_any != "unknown") %>%
        dplyr::mutate(median_w = round(median_w, 2)) %>%
        tidyr::pivot_wider(id_cols = c(host_any, temp_class), names_from = variable, values_from = median_w) %>%
        dplyr::arrange(host_any, temp_class), n = Inf, width = Inf)
message("inside the biomes, correlation with bio10:")
print(by_biome %>% dplyr::mutate(dplyr::across(tidyselect::where(is.double), ~ round(.x, 2))), n = Inf, width = Inf)
message("outputs: ", dir_out)
message("elapsed: ", format(Sys.time() - t1))
