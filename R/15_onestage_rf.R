# =============================================================================
# R/15_onestage_rf.R — random forest on the one-stage variables, as a check
#
#   OMP_NUM_THREADS=4 Rscript R/15_onestage_rf.R output_bgseeds
#
# The one-stage model (R/onestage_lib.R; MaxEnt with fixed features since
# 2026-12-14, logistic before) is chosen for readable signs
# and sizes. A flexible model on exactly the same data and variables (SST,
# salinity, σk, log distance; presences vs the whole coastal background) tells
# (1) how much predictive skill the simple model gives up, and (2) whether the
# direction and the importance ranking of each effect survive without the
# linear form (VARS from R/onestage_lib.R, so discharge is included since
# 2026-12-08). Balanced random
# forest (ranger, 500 trees, presences up-weighted to the background total, as
# PART 5b), ten background draws; spatial-block CV AUC on the same four
# longitude blocks as R/08; partial dependence over the background's 10th–90th
# percentiles; permutation importance.
#
# Outputs: <root>/onestage_rf_auc.csv, onestage_rf_pd.csv, onestage_rf_vimp.csv
# =============================================================================
suppressPackageStartupMessages(library(dplyr))
a <- commandArgs(TRUE); root <- if (length(a) >= 1) a[1] else "output_bgseeds"
source("R/onestage_lib.R")
runs <- list_draws(root)
auc_of <- function(y, p) as.numeric(pROC::auc(y, p, quiet = TRUE))
NT <- as.integer(Sys.getenv("OMP_NUM_THREADS", "4"))
rf <- function(d, imp = "none") {
  cw <- ifelse(d$presence == 1, sum(d$presence == 0) / sum(d$presence == 1), 1)
  ranger::ranger(x = d[, VARS], y = factor(d$presence, levels = c(0, 1)), num.trees = 500,
                 probability = TRUE, case.weights = cw, importance = imp,
                 num.threads = NT, seed = 42)
}
p1 <- function(m, x) predict(m, data = x[, VARS])$predictions[, "1"]

aucs <- list(); pds <- list(); vims <- list()
for (d in runs) {
  P <- prep(d)
  for (tp in ECO) {
    df  <- make_df(P, tp)
    blk <- as.integer(cut(df$lon, seq(-180, 180, length.out = 5), include.lowest = TRUE))
    au <- sapply(sort(unique(blk)), function(k) {
      tr <- df[blk != k, ]; te <- df[blk == k, ]
      if (length(unique(te$presence)) < 2) return(c(NA, NA))
      c(auc_of(te$presence, p1(rf(tr), te)),
        auc_of(te$presence, predict(fit(tr, FORM), te, type = "response")))
    })
    aucs[[length(aucs) + 1]] <- data.frame(seed = P$seed, Type = tp,
                                           rf = mean(au[1, ], na.rm = TRUE), glm = mean(au[2, ], na.rm = TRUE))
    m <- rf(df, "permutation")
    vims[[length(vims) + 1]] <- data.frame(seed = P$seed, Type = tp, var = VARS,
                                           imp = pmax(0, m$variable.importance[VARS]) / sum(pmax(0, m$variable.importance)))
    # partial dependence on the background's own range of each variable
    for (v in VARS) {
      g <- quantile(P$bg[[v]], seq(.1, .9, by = .1))
      pd <- sapply(g, function(val) { x <- df; x[[v]] <- val; mean(p1(m, x)) })
      pds[[length(pds) + 1]] <- data.frame(seed = P$seed, Type = tp, var = v, q = seq(.1, .9, by = .1),
                                           value = unname(g), pd = pd)
    }
  }
  message("  done seed ", P$seed)
}
aucs <- dplyr::bind_rows(aucs); pds <- dplyr::bind_rows(pds); vims <- dplyr::bind_rows(vims)
write.csv(aucs, file.path(root, "onestage_rf_auc.csv"), row.names = FALSE)
write.csv(pds,  file.path(root, "onestage_rf_pd.csv"), row.names = FALSE)
write.csv(vims, file.path(root, "onestage_rf_vimp.csv"), row.names = FALSE)

message("\nspatial-block CV AUC, median over draws [range of RF − GLM]:")
print(as.data.frame(aucs |> dplyr::group_by(Type) |>
  dplyr::summarise(d_lo = round(min(rf - glm), 3), d_hi = round(max(rf - glm), 3),
                   n_rf_better = sum(rf > glm), rf = round(median(rf), 3), glm = round(median(glm), 3))))
message("\npermutation importance share (median over draws):")
print(as.data.frame(vims |> dplyr::group_by(Type, var) |> dplyr::summarise(imp = round(median(imp), 2), .groups = "drop") |>
  tidyr::pivot_wider(names_from = var, values_from = imp)))
message("\npartial dependence: odds at the 90th vs the 10th percentile, and monotonic direction (Spearman), median over draws:")
od <- function(p) p / (1 - p)
print(as.data.frame(pds |> dplyr::group_by(seed, Type, var) |>
  dplyr::summarise(ratio = od(pd[q == .9]) / od(pd[q == .1]), rho = cor(q, pd, method = "spearman"), .groups = "drop") |>
  dplyr::group_by(Type, var) |>
  dplyr::summarise(odds_90_10 = round(median(ratio), 2), rho = round(median(rho), 2),
                   same_sign_draws = paste0(sum(sign(log(ratio)) == sign(median(log(ratio)))), "/", dplyr::n()), .groups = "drop")))
