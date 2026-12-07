# =============================================================================
# R/10_onestage_scenarios.R — river-flow regulation scenarios, one-stage model
#
#   OMP_NUM_THREADS=4 BC_N_BOOT=20 Rscript R/10_onestage_scenarios.R output_bgseeds
#
# The main analysis is now the one-stage logistic model of R/08_onestage_glm.R
# (SST + SST², salinity, σk, log10 distance; presences against the whole
# coastal background). This script re-runs PART 7 of blue_carbon_full.R with
# that model in place of the two-stage MaxEnt:
#
#   scenario       f     Kd490 pathway              distance pathway
#   Kd490_only    0.5   Kd490 × (1 − f e^(−d/L))   —
#   Dist_only     0.5   —                          d × (1 + f e^(−d/L))
#   Combined_30   0.3   both
#   Combined_50   0.5   both
#   Combined_70   0.7   both                       (L = 50 km)
#
# Kd490 is not a predictor here; a clearer plume lowers σk (the part of
# log Kd490 not explained by salinity and SST), which is how the Kd490 pathway
# reaches the prediction. Salinity and SST are held fixed, as in v5.
#
# Prediction: every coastal grid cell (distance ≤ the 95th percentile of the
# presences, as in PART 7). Range limits are in the model through SST, so the
# whole prediction changes, not a stage-2 factor. Metric: % change in mean
# suitability over the coastal cells, as in FigSc2.
#
# Uncertainty: the same ten background draws × N_BOOT 1-degree-cell bootstraps
# as R/08 (same seeds, so the same resamples and coefficients).
#
# Outputs (in <root>):
#   onestage_scen_reps.csv      mean suitability per draw × bootstrap × scenario
#   onestage_scen_summary.csv   % change: full-data median over draws, 95% over all
#   onestage_maps.rds           per-cell baseline suitability and Δ (median over draws)
# =============================================================================
suppressPackageStartupMessages(library(dplyr))
a <- commandArgs(TRUE); root <- if (length(a) >= 1) a[1] else "output_bgseeds"
N_BOOT <- as.integer(Sys.getenv("BC_N_BOOT", "20"))
source("R/onestage_lib.R")
runs <- list_draws(root)
message(sprintf("%d background draws, %d bootstrap resamples each", length(runs), N_BOOT))

L_PLUME <- 50
SCEN <- data.frame(
  name = c("Baseline", "Kd490_only", "Dist_only", "Combined_30", "Combined_50", "Combined_70"),
  f    = c(0, 0.5, 0.5, 0.3, 0.5, 0.7),
  kd   = c(FALSE, TRUE, FALSE, TRUE, TRUE, TRUE),
  dk   = c(FALSE, FALSE, TRUE, TRUE, TRUE, TRUE))

# World grid as PART 7 uses it (depth-filtered), restricted to the coast
grid0 <- readRDS(file.path(runs[1], "rds", "sc_results.rds"))$Baseline
ct    <- readRDS(file.path(runs[1], "rds", "coast_thresh.rds"))
grid0 <- grid0[grid0$dist_km_baseline <= ct, c("lon", "lat", "SST", "Salinity", "Kd490", "dist_km")]
grid0 <- grid0[stats::complete.cases(grid0), ]
message(sprintf("coastal cells: %d (distance ≤ %.0f km)", nrow(grid0), ct))

scen_grid <- function(g, s) {
  decay <- exp(-g$dist_km / L_PLUME)
  if (s$kd) g$Kd490   <- pmax(g$Kd490 * (1 - s$f * decay), 1e-4)
  if (s$dk) g$dist_km <- g$dist_km * (1 + s$f * decay)
  g
}
TERMS <- c("(Intercept)", "z_SST", "I(z_SST^2)", "z_Salinity", "z_sigk", "z_log_dist")
design <- function(g, P) {
  g$log_dist <- log10(g$dist_km + 1)
  g$sigk     <- log(pmax(g$Kd490, 1e-6)) - as.numeric(predict(P$sigk_model, newdata = g))
  g <- P$z(g)
  cbind(1, g$z_SST, g$z_SST^2, g$z_Salinity, g$z_sigk, g$z_log_dist)
}

reps <- list(); cellp <- list(); coef_chk <- list()
for (d in runs) {
  P <- prep(d); set.seed(P$seed)       # same RNG stream as R/08 → same resamples
  X <- lapply(seq_len(nrow(SCEN)), function(i) design(scen_grid(grid0, SCEN[i, ]), P))
  names(X) <- SCEN$name
  for (tp in ECO) {
    df <- make_df(P, tp)
    for (b in 0:N_BOOT) {
      dd <- if (b == 0) df else boot_cells(df)
      cf <- coef(fit(dd, FORM))[TERMS]
      p  <- lapply(X, function(x) plogis(as.numeric(x %*% cf)))
      reps[[length(reps) + 1]] <- data.frame(seed = P$seed, boot = b, Type = tp,
        scenario = SCEN$name, mean_suit = sapply(p, mean),
        # check metric: expected relative occurrence, Σ e^η (independent of the intercept)
        rel_occ = sapply(X, function(x) sum(exp(as.numeric(x %*% cf)))))
      if (b == 0) {
        cellp[[length(cellp) + 1]] <- data.frame(seed = P$seed, Type = tp, cell = seq_len(nrow(grid0)),
          base = p$Baseline, d_kd = p$Kd490_only - p$Baseline, d_dist = p$Dist_only - p$Baseline,
          d30 = p$Combined_30 - p$Baseline, d50 = p$Combined_50 - p$Baseline, d70 = p$Combined_70 - p$Baseline)
      }
      coef_chk[[length(coef_chk) + 1]] <- data.frame(seed = P$seed, boot = b, Type = tp,
        sigk = cf[["z_sigk"]], log_dist = cf[["z_log_dist"]])
    }
  }
  message("  done seed ", P$seed)
}
reps <- dplyr::bind_rows(reps) |>
  dplyr::group_by(seed, boot, Type) |>
  dplyr::mutate(pct_chg = 100 * (mean_suit / mean_suit[scenario == "Baseline"] - 1),
                pct_occ = 100 * (rel_occ   / rel_occ[scenario == "Baseline"]   - 1)) |>
  dplyr::ungroup()
write.csv(reps, file.path(root, "onestage_scen_reps.csv"), row.names = FALSE)

summ <- reps |> dplyr::filter(scenario != "Baseline") |>
  dplyr::group_by(Type, scenario) |>
  dplyr::summarise(pct = median(pct_chg[boot == 0]),
                   lo = quantile(pct_chg, .025), hi = quantile(pct_chg, .975),
                   pct_occ = median(pct_occ[boot == 0]),
                   base_mean = median(mean_suit[boot == 0]), .groups = "drop") |>
  dplyr::left_join(reps |> dplyr::filter(scenario == "Baseline", boot == 0) |>
                     dplyr::group_by(Type) |> dplyr::summarise(base = median(mean_suit)), by = "Type")
write.csv(summ, file.path(root, "onestage_scen_summary.csv"), row.names = FALSE)

maps <- dplyr::bind_rows(cellp) |> dplyr::group_by(Type, cell) |>
  dplyr::summarise(dplyr::across(c(base, d_kd, d_dist, d30, d50, d70), median), .groups = "drop") |>
  dplyr::mutate(lon = grid0$lon[cell], lat = grid0$lat[cell], dist_km = grid0$dist_km[cell])
saveRDS(maps, file.path(root, "onestage_maps.rds"))

# The coefficients must be those of R/08 (same seeds, same resamples)
f08 <- file.path(root, "onestage_coef_reps.csv")
if (file.exists(f08)) {
  o <- read.csv(f08) |> dplyr::filter(term %in% c("sigk", "log_dist")) |>
    tidyr::pivot_wider(id_cols = c(seed, boot, Type), names_from = term, values_from = estimate)
  k <- dplyr::inner_join(dplyr::bind_rows(coef_chk), o, by = c("seed", "boot", "Type"))
  message(sprintf("coefficients vs R/08: %d matched, max |diff| = %.2g",
                  nrow(k), max(abs(c(k$sigk.x - k$sigk.y, k$log_dist.x - k$log_dist.y)))))
}

message("\n% change in mean coastal suitability (median over draws; 95% over draws × bootstrap):")
print(as.data.frame(summ |> dplyr::mutate(dplyr::across(c(pct, lo, hi, pct_occ), \(x) round(x, 1)),
                                          dplyr::across(c(base_mean, base), \(x) round(x, 3)))))
message("\nshare of coastal cells losing > 5 points at 50% (median over draws):")
print(as.data.frame(dplyr::bind_rows(cellp) |> dplyr::group_by(seed, Type) |>
  dplyr::summarise(loss5 = 100 * mean(d50 < -0.05), gain5 = 100 * mean(d50 > 0.05), .groups = "drop") |>
  dplyr::group_by(Type) |> dplyr::summarise(loss5 = round(median(loss5), 1), gain5 = round(median(gain5), 1))))
