# the statements of the article that depend on the predicted maps, and their
# value on any set of the six maps
#
# used by 17_depth_maps.R (maps with raw and with equalized depth) and
# 18_area_of_applicability.R (all the land and only inside the area of
# applicability), so both make the same calculation.
# Needs tibble and biome_rows (figure_common.R).

# text: value in the article (published 250 m map); low and high: the range
# in which the sentence still holds, set before any of the two scripts ran.
# Two responses in uses: the statement counts for both. The rank of the
# tropical moist forests in Div-q1 may go to 2: on the published map the
# tropical dry forests are only 3 % below them, and what the text states is
# the contrast with the biomes outside the tropics
contrast_info <- tibble::tribble(
  ~id,             ~contrast,                                           ~uses,                               ~text, ~low, ~high,
  "lin_taiga",     "EcM-Lin: taiga / tropical moist forests",           "ecm_lineage_q0",                    2.38,  2,    Inf,
  "lin_broad",     "EcM-Lin: temperate broadleaf / tropical moist",     "ecm_lineage_q0",                    2.12,  2,    Inf,
  "lin_conifer",   "EcM-Lin: temperate conifer / tropical moist",       "ecm_lineage_q0",                    2.63,  2,    Inf,
  "dark_taiga",    "Dark-Gen: tropical moist / taiga",                  "dark_genus_frac",                   2.60,  2,    Inf,
  "div_broad",     "Div-q1: tropical moist / temperate broadleaf",      "fungi_q1",                          1.07,  1,    Inf,
  "div_taiga",     "Div-q1: tropical moist / taiga",                    "fungi_q1",                          1.16,  1,    Inf,
  "div_rank",      "Div-q1: rank of the tropical moist forests",        "fungi_q1",                          1,     1,    2,
  "lin_div_high",  "EcM-Lin x Div-q1, both high: observed / expected",  "ecm_lineage_q0;fungi_q1",           1.10,  0.8,  1.25,
  "lin_div_low",   "EcM-Lin x Div-q1, both low: observed / expected",   "ecm_lineage_q0;fungi_q1",           2.34,  1.5,  Inf,
  "dark_div_high", "Dark-Gen x Div-q1, both high: observed / expected", "dark_genus_frac;fungi_q1",          1.60,  1.25, Inf,
  "sim_div_high",  "Sim<97 x Div-q1, both high: observed / expected",   "frac_reads_below97;fungi_q1",       1.65,  1.25, Inf,
  "am_above",      "EcM:AM above 0, % of the land",                     "ecm_am_logratio",                   70.7,  50,   100,
  "sap_below",     "EcM:Sap below 0, % of the land",                    "ecm_sapro_logratio",                89.1,  50,   100,
  "rho_lin_am",    "EcM-Lin x EcM:AM, Spearman",                        "ecm_lineage_q0;ecm_am_logratio",    0.91,  0.8,  1,
  "rho_lin_sap",   "EcM-Lin x EcM:Sap, Spearman",                       "ecm_lineage_q0;ecm_sapro_logratio", 0.95,  0.8,  1,
  "rho_lin_div",   "EcM-Lin x Div-q1, Spearman",                        "ecm_lineage_q0;fungi_q1",           0.53,  0,    0.7,
  "rho_lin_dark",  "EcM-Lin x Dark-Gen, Spearman",                      "ecm_lineage_q0;dark_genus_frac",    -0.47, -1,   0
)

# class of a value by the terciles of its own map: 1 low, 2, 3 high
tercile_class <- function(v) findInterval(v, stats::quantile(v, c(1, 2) / 3, names = FALSE)) + 1L

# value of every statement (named by id). maps: list with the six responses,
# vectors over the same cells, NA where a cell is left out (a statement on
# two responses uses the cells with both); biome_code: biome of each cell;
# every: the rank correlations use one cell in this many; min_share: the
# rank of Div-q1 is among the biomes with at least this % of the cells
contrast_values <- function(maps, biome_code, every = 1, min_share = 1) {
  med <- function(t, code) stats::median(maps[[t]][which(biome_code == code)], na.rm = TRUE)
  ratio <- function(t, a, b) med(t, a) / med(t, b)
  # share of the cells with both maps in class k over the share expected if
  # they were independent
  both <- function(tx, ty, k) {
    ok <- which(!is.na(maps[[tx]]) & !is.na(maps[[ty]]))
    cx <- tercile_class(maps[[tx]][ok]) == k
    cy <- tercile_class(maps[[ty]][ok]) == k
    mean(cx & cy) / (mean(cx) * mean(cy))
  }
  keep <- seq(1, length(biome_code), by = every)
  rho <- function(tx, ty) {
    stats::cor(maps[[tx]][keep], maps[[ty]][keep], method = "spearman", use = "complete.obs")
  }
  codes <- biome_rows$biome_code
  share <- vapply(codes, function(k) 100 * mean(biome_code == k, na.rm = TRUE), numeric(1))
  codes <- codes[share >= min_share]
  div <- vapply(codes, function(k) med("fungi_q1", k), numeric(1))
  out <- c(
    lin_taiga = ratio("ecm_lineage_q0", 6, 1),
    lin_broad = ratio("ecm_lineage_q0", 4, 1),
    lin_conifer = ratio("ecm_lineage_q0", 5, 1),
    dark_taiga = ratio("dark_genus_frac", 1, 6),
    div_broad = ratio("fungi_q1", 1, 4),
    div_taiga = ratio("fungi_q1", 1, 6),
    div_rank = rank(-div, ties.method = "min")[codes == 1],
    lin_div_high = both("ecm_lineage_q0", "fungi_q1", 3),
    lin_div_low = both("ecm_lineage_q0", "fungi_q1", 1),
    dark_div_high = both("dark_genus_frac", "fungi_q1", 3),
    sim_div_high = both("frac_reads_below97", "fungi_q1", 3),
    am_above = 100 * mean(maps[["ecm_am_logratio"]] > 0, na.rm = TRUE),
    sap_below = 100 * mean(maps[["ecm_sapro_logratio"]] < 0, na.rm = TRUE),
    rho_lin_am = rho("ecm_lineage_q0", "ecm_am_logratio"),
    rho_lin_sap = rho("ecm_lineage_q0", "ecm_sapro_logratio"),
    rho_lin_div = rho("ecm_lineage_q0", "fungi_q1"),
    rho_lin_dark = rho("ecm_lineage_q0", "dark_genus_frac")
  )
  if (!setequal(names(out), contrast_info$id)) stop("contrast_info and contrast_values differ")
  out[contrast_info$id]
}

# contrast_info with one column per set of maps (sets: named list of lists of
# the six responses)
contrast_sets <- function(sets, biome_code, every = 1, min_share = 1) {
  out <- contrast_info
  for (s in names(sets)) out[[s]] <- unname(contrast_values(sets[[s]], biome_code, every, min_share))
  out
}
