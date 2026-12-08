# =============================================================================
# R/08_onestage_glm.R — one-stage model for the size and sign of each effect
#
#   Rscript R/08_onestage_glm.R output_bgseeds
#
# Co-author's comment of 2026-12-07: keep distance to the river mouth as an
# independent predictor, fit one stage if possible, and read the relative
# sign and size of each variable's effect; some loss of predictive skill is
# acceptable. So: logistic regression, presences against the whole coastal
# background, with
#     SST (linear + quadratic: the thermal niche is unimodal),
#     salinity, σk (log Kd490 not explained by salinity and SST), log10 distance,
#     log10 discharge of the nearest river mouth (added 2026-12-08).
# Predictors are standardised on the coastal background (mean 0, SD 1), so a
# coefficient is the change in log-odds per SD of the coast's range, the same
# scale for every variable and ecosystem.
#
# Uncertainty: ten background draws (output_bgseeds/struct_s*) × N_BOOT
# bootstrap resamples of 1-degree cells (spatial blocks). Predictive skill:
# four longitude blocks, as in the main pipeline, for this GLM and for MaxEnt
# fitted to the same variables. A climate-matched background without SST
# (the stage-2 analogue) is fitted as a check on whether the signs agree.
#
# Outputs: <root>/onestage_*.csv
# =============================================================================
suppressPackageStartupMessages(library(dplyr))
root   <- commandArgs(TRUE)[1]; if (is.na(root)) root <- "output_bgseeds"
N_BOOT <- as.integer(Sys.getenv("BC_N_BOOT", "20"))
source("R/onestage_lib.R")   # ECO, VARS, FORM, FORM2, prep(), fit(), make_df(), boot_cells()
runs   <- list_draws(root)
message(sprintf("%d background draws, %d bootstrap resamples each", length(runs), N_BOOT))
auc_of <- function(y, p) as.numeric(pROC::auc(y, p, quiet = TRUE))

coefs <- list(); skill <- list(); matched <- list(); scal <- list()
for (d in runs) {
  P <- prep(d); set.seed(P$seed)
  scal[[length(scal) + 1]] <- data.frame(seed = P$seed, var = VARS, mean = P$mu, sd = P$sd)
  for (tp in ECO) {
    df <- make_df(P, tp)
    # coefficients: full data + block bootstrap
    for (b in 0:N_BOOT) {
      dd <- if (b == 0) df else boot_cells(df)
      cf <- coef(fit(dd, FORM))
      # thermal optimum (°C) from the quadratic, back on the original scale
      topt <- if (cf[["I(z_SST^2)"]] < 0) P$mu[["SST"]] - cf[["z_SST"]] / (2 * cf[["I(z_SST^2)"]]) * P$sd[["SST"]] else NA
      coefs[[length(coefs) + 1]] <- data.frame(seed = P$seed, boot = b, Type = tp,
        term = c("SST (linear)", "SST (quadratic)", "Salinity", "sigk", "log_dist", "log_discharge"),
        estimate = unname(cf[c("z_SST","I(z_SST^2)","z_Salinity","z_sigk","z_log_dist","z_log_discharge")]),
        T_opt = topt)
    }
    # same model, climate-matched background, no SST (stage-2 analogue)
    dm <- make_df(P, tp, matched = TRUE)
    cm <- coef(fit(dm, FORM2))
    matched[[length(matched) + 1]] <- data.frame(seed = P$seed, Type = tp,
      term = c("Salinity", "sigk", "log_dist", "log_discharge"),
      estimate = unname(cm[c("z_Salinity","z_sigk","z_log_dist","z_log_discharge")]))
    # spatial-block CV: GLM vs MaxEnt on the same variables
    blk <- as.integer(cut(df$lon, seq(-180, 180, length.out = 5), include.lowest = TRUE))
    a <- sapply(sort(unique(blk)), function(k) {
      tr <- df[blk != k, ]; te <- df[blk == k, ]
      if (length(unique(te$presence)) < 2) return(c(NA, NA))
      g  <- auc_of(te$presence, predict(fit(tr, FORM), te, type = "response"))
      X  <- tr[, VARS]; mx <- maxnet::maxnet(tr$presence, X, maxnet::maxnet.formula(tr$presence, X, classes = "lqph"), regmult = 2)
      c(g, auc_of(te$presence, as.numeric(predict(mx, te[, VARS], type = "cloglog"))))
    })
    skill[[length(skill) + 1]] <- data.frame(seed = P$seed, Type = tp,
      glm = mean(a[1, ], na.rm = TRUE), maxent = mean(a[2, ], na.rm = TRUE))
  }
  message("  done seed ", P$seed)
}
coefs <- dplyr::bind_rows(coefs); skill <- dplyr::bind_rows(skill); matched <- dplyr::bind_rows(matched)
write.csv(coefs,   file.path(root, "onestage_coef_reps.csv"), row.names = FALSE)
write.csv(skill,   file.path(root, "onestage_skill.csv"), row.names = FALSE)
write.csv(matched, file.path(root, "onestage_matched_coef.csv"), row.names = FALSE)
write.csv(dplyr::bind_rows(scal), file.path(root, "onestage_scaling.csv"), row.names = FALSE)

cs <- coefs |> dplyr::group_by(Type, term) |>
  dplyr::summarise(est = median(estimate[boot == 0]),
                   lo = quantile(estimate, .025), hi = quantile(estimate, .975),
                   p_pos = mean(estimate > 0), .groups = "drop")
write.csv(cs, file.path(root, "onestage_coef_summary.csv"), row.names = FALSE)
message("\nstandardised coefficients (log-odds per background SD; median over draws, 95% over draws × bootstrap):")
print(as.data.frame(cs |> dplyr::mutate(dplyr::across(c(est, lo, hi), \(x) round(x, 2)))))
message("\nthermal optimum (°C):")
print(as.data.frame(coefs |> dplyr::filter(term == "SST (linear)") |> dplyr::group_by(Type) |>
  dplyr::summarise(lo = round(quantile(T_opt, .025, na.rm = TRUE), 1), hi = round(quantile(T_opt, .975, na.rm = TRUE), 1),
                   T_opt = round(median(T_opt[boot == 0], na.rm = TRUE), 1))))
message("\nclimate-matched background, no SST (median over draws):")
print(as.data.frame(matched |> dplyr::group_by(Type, term) |> dplyr::summarise(est = round(median(estimate), 2), .groups = "drop")))
message("\nspatial-block CV AUC (median over draws):")
print(as.data.frame(skill |> dplyr::group_by(Type) |> dplyr::summarise(glm = round(median(glm), 3), maxent = round(median(maxent), 3))))
P <- prep(runs[1]); vif <- sapply(c("Seagrass","Mangrove","Kelp"), function(tp) {
  df <- make_df(P, tp); x <- df[, paste0("z_", VARS)]
  sapply(names(x), function(v) 1 / (1 - summary(lm(x[[v]] ~ ., data = x[, setdiff(names(x), v), drop = FALSE]))$r.squared))
})
message("\nVIF (one draw):"); print(round(vif, 2))
message("\nbackground mean / SD used for standardising (one draw):"); print(round(rbind(mean = P$mu, sd = P$sd), 3))
