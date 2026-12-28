rm(list = ls())
gc()

# zero replacement of the guild balances against the partitions of the
# spatial hold-out: how much of the value given to a zero depends on the
# samples that a repetition keeps for the test
#
# The zeros of the guild table are replaced once, over all the samples
# (03_responses.R), and the samples are split after that (03_spatial_holdout.R).
# No covariate enters the replacement, so the link between covariates and
# responses is not exposed; what can be shared is the value given to the zeros.
#
# method:
# - cmultRepl (GBM) caps the estimate of a zero at frac = 0.65 of the smallest
#   observed proportion of the part. First, count the zeros of EcM and of AM
#   that received this cap: where it applies, the smallest observed
#   proportion is all that the samples share
# - then recompute the cap from the training samples of each of the 100
#   repetitions and take the difference to the cap of all the samples, in
#   natural log, the unit of the log ratios. It is never negative (the
#   minimum of a subset is equal or larger)
# - EcM:AM and EcM:Sap have their own blocks (drawn by the block
#   means of each response), so each one is checked on its own partitions
# The models are not refitted: this script says how stable the replacement is,
# and not how much the validation metrics would change.
#
# inputs: responses_glosed.csv (paths$responses); pred_obs_full.csv of the
#   spatial hold-out (paths$models_holdout)
# outputs (paths$tables):
#   zero_replacement_cap.csv: guild, zeros, zeros at the cap, smallest
#     observed proportion
#   zero_replacement_partitions.csv: response, guild, run, training samples,
#     log difference of the cap
#   zero_replacement_summary.csv: response, guild, runs, runs unchanged,
#     median, P95 and maximum of the log difference, SD of the response

library(dplyr)
library(readr)
library(tibble)

source(file.path(getOption("soil_fungi.root", "."), "scripts/00_config.R"))
source(file.path(getOption("soil_fungi.root", "."), "scripts/functions/figure_common.R"))

options(scipen = 999)

# control --------------------------------------------------------------------

guild_targets <- c("ecm_am_logratio", "ecm_sapro_logratio")
n_model_samples <- 4130
n_runs <- 100
# tolerance to call a zero equal to the cap (relative) and two caps equal
tol_cap <- 0.01
tol_log <- 1e-9
min_pos <- function(x) min(x[x > 0])
t1 <- Sys.time()

# data -----------------------------------------------------------------------

file_po <- file_holdout(guild_targets, "pred_obs", "pred_obs_full.csv")
stop_if_missing(c(file_responses, file_po))
partitions <- dplyr::bind_rows(lapply(seq_along(guild_targets), function(i) {
  read_csv_pt(file_po[i]) %>%
    dplyr::transmute(target_var = guild_targets[i], run = as.integer(run), sample_id = as.character(sample_id), data)
}))
resp <- read_csv_pt(file_responses) %>%
  dplyr::mutate(sample_id = as.character(sample_id)) %>%
  dplyr::select(sample_id, ecm_rel, am_rel, dplyr::all_of(guild_targets)) %>%
  dplyr::filter(sample_id %in% partitions$sample_id)
if (nrow(resp) != n_model_samples || anyNA(resp)) stop("modeled samples: ", nrow(resp), ", expected ", n_model_samples)

# zeros at the cap ------------------------------------------------------------

# the log ratio gives back the value used for the zero of one guild when the
# other one was observed (the replacement keeps the ratios of the observed
# parts); without both, the ratio of two caps is the ratio of the two minima
min_ecm <- min_pos(resp$ecm_rel)
min_am <- min_pos(resp$am_rel)
zero_flags <- resp %>%
  dplyr::mutate(
    ratio = exp(ecm_am_logratio),
    none = ecm_rel == 0 & am_rel == 0,
    both_cap = none & abs(ratio / (min_ecm / min_am) - 1) < tol_cap,
    ecm_cap = both_cap | (ecm_rel == 0 & am_rel > 0 & abs(ratio * am_rel / (0.65 * min_ecm) - 1) < tol_cap),
    am_cap = both_cap | (am_rel == 0 & ecm_rel > 0 & abs(ecm_rel / ratio / (0.65 * min_am) - 1) < tol_cap)
  )
cap <- tibble::tibble(
  guild = c("EcM", "AM"),
  zeros = c(sum(zero_flags$ecm_rel == 0), sum(zero_flags$am_rel == 0)),
  zeros_at_cap = c(sum(zero_flags$ecm_cap), sum(zero_flags$am_cap)),
  smallest_proportion = c(min_ecm, min_am)
)

# cap of the training samples -------------------------------------------------

by_run <- partitions %>%
  dplyr::filter(data == "train") %>%
  dplyr::inner_join(resp %>% dplyr::select(sample_id, ecm_rel, am_rel), by = "sample_id") %>%
  dplyr::group_by(target_var, run) %>%
  dplyr::summarise(
    n_train = dplyr::n(),
    EcM = log(min_pos(ecm_rel) / min_ecm),
    AM = log(min_pos(am_rel) / min_am),
    .groups = "drop"
  )
by_run <- dplyr::bind_rows(lapply(c("EcM", "AM"), function(g) {
  by_run %>% dplyr::transmute(target_var, guild = g, run, n_train, log_diff = .data[[g]])
})) %>%
  dplyr::arrange(target_var, dplyr::desc(guild), run)
sd_resp <- vapply(guild_targets, function(t) stats::sd(resp[[t]]), numeric(1))
summary_tab <- by_run %>%
  dplyr::group_by(target_var, guild) %>%
  dplyr::summarise(
    runs = dplyr::n(),
    runs_unchanged = sum(abs(log_diff) < tol_log),
    median = stats::median(log_diff),
    p95 = stats::quantile(log_diff, 0.95, names = FALSE),
    max = max(log_diff),
    .groups = "drop"
  ) %>%
  dplyr::mutate(sd_response = sd_resp[target_var])
if (any(summary_tab$runs != n_runs)) stop("partitions per response: ", paste(summary_tab$runs, collapse = ", "))

# outputs ---------------------------------------------------------------------

# the smallest proportions (about 0.00003) are not rounded
write_table(cap, "zero_replacement_cap.csv")
write_table(by_run %>% dplyr::mutate(log_diff = round(log_diff, 4)), "zero_replacement_partitions.csv")
write_table(summary_tab, "zero_replacement_summary.csv", digits = 4)

# check -----------------------------------------------------------------------

print(as.data.frame(cap), digits = 4)
print(as.data.frame(summary_tab), digits = 4)
message("elapsed: ", format(Sys.time() - t1))
