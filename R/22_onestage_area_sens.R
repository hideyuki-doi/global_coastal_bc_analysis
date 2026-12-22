# =============================================================================
# R/22_onestage_area_sens.R — sensitivity: catchment area in place of discharge
#
#   OMP_NUM_THREADS=1 BC_N_BOOT=20 BC_CORES=8 Rscript R/22_onestage_area_sens.R output_maxent
#
# User decision 2026-12-22: discharge stays in the main model; catchment area
# (HydroRIVERS UPLAND_SKM of the nearest mouth, which needs no runoff model) is
# the sensitivity analysis. Both models are fitted to the same rows, draws and
# 1° cell resamples, so every difference is paired:
#   effects and scenarios   RNG stream of R/10 (discharge side must reproduce
#                           onestage_scen_reps.csv; river size held fixed in the
#                           scenarios, as in the main analysis)
#   importance              RNG stream of R/16 (paired with onestage_imp_reps.csv)
#   CV AUC                  four longitude blocks, as R/14
# The swap: log10(area + 1) takes the place of log10(discharge + 1) in the data,
# standardised on the background, under the name log_discharge, so all shared
# code (R/onestage_lib.R) runs unchanged.
# Outputs in <root>: onestage_area_{coef,scen,imp,auc}.csv
# =============================================================================
suppressPackageStartupMessages(library(dplyr))
a <- commandArgs(TRUE); root <- if (length(a) >= 1) a[1] else "output_maxent"
N_BOOT <- as.integer(Sys.getenv("BC_N_BOOT", "20"))
CORES  <- as.integer(Sys.getenv("BC_CORES", "8"))   # server cap
source("R/onestage_lib.R")
runs <- list_draws(root)
V <- names(IMP_GROUPS); LOC <- setdiff(V, "SST")
auc_of <- function(y, p) as.numeric(pROC::auc(y, p, quiet = TRUE))

swap_area <- function(P) {
  P$bc$log_discharge <- P$bc$log_upstream; P$bg$log_discharge <- P$bg$log_upstream
  mu <- sapply(P$bg[, VARS], mean); sdv <- sapply(P$bg[, VARS], sd)
  z  <- function(x) { for (v in VARS) x[[paste0("z_", v)]] <- (x[[v]] - mu[v]) / sdv[v]; x }
  P$bc <- z(P$bc); P$bg <- z(P$bg); P$mu <- mu; P$sd <- sdv; P$z <- z
  P
}
gQ <- load_grid(runs[1])
g0 <- readRDS(file.path(runs[1], "rds", "sc_results.rds"))$Baseline
gA <- gQ; gA$discharge_cms <- g0[rownames(gQ), "upstream_km2"]
stopifnot(identical(gQ$lon, g0[rownames(gQ), "lon"]), identical(gQ$lat, g0[rownames(gQ), "lat"]), !anyNA(gA$discharge_cms))
SC <- c("Baseline", "Kd490_only", "Dist_only", "Combined_30", "Combined_50", "Combined_70")
sc_X <- function(g, P) { X <- lapply(SC, function(s) design(scen_grid(g, SCEN[SCEN$name == s, ]), P)); names(X) <- SC; X }
imp_unit <- function(df) {
  S <- d2_subsets(df); on1 <- function(v) S$d2[apply(S[, V], 1, function(r) all(r == v))]
  data.frame(var = V, shapley = unname(shapley_of(S)), local = c(NA, unname(shapley_of(S, LOC, base = "SST"))),
             d2_full = on1(rep(TRUE, length(V))), d2_sst = on1(V == "SST"))
}

res <- parallel::mclapply(runs, function(d) {
  P <- list(discharge = prep(d)); P$area <- swap_area(P$discharge)
  X <- list(discharge = sc_X(gQ, P$discharge), area = sc_X(gA, P$area))
  co <- list(); sc <- list(); im <- list(); au <- list()
  D <- lapply(ECO, function(tp) lapply(P, make_df, tp = tp)); names(D) <- ECO
  for (tp in ECO) stopifnot(identical(D[[tp]]$discharge[, c("lon", "lat", "presence")], D[[tp]]$area[, c("lon", "lat", "presence")]))
  take <- function(df) { df$row_ <- seq_len(nrow(df)); boot_cells(df)$row_ }
  set.seed(P$discharge$seed)                                    # stream of R/10
  for (tp in ECO) for (b in 0:N_BOOT) {
    i <- if (b == 0) seq_len(nrow(D[[tp]][[1]])) else take(D[[tp]][[1]])
    for (m in names(P)) {
      dd <- D[[tp]][[m]][i, ]; ft <- fit(dd, FORM); cf <- coef(ft)[TERMS]
      ms <- sapply(X[[m]], function(x) mean(inv_link(eta_of(x, cf, dd))))
      id <- data.frame(model = m, seed = P$discharge$seed, boot = b, Type = tp)
      co[[length(co) + 1]] <- cbind(id, term = TERMS[-1], estimate = unname(cf[-1]), row.names = NULL)
      sc[[length(sc) + 1]] <- cbind(id, scenario = SC, mean_suit = unname(ms), pct = unname(100 * (ms / ms["Baseline"] - 1)), row.names = NULL)
    }
  }
  set.seed(P$discharge$seed + 7919)                             # stream of R/16
  for (tp in ECO) for (b in 0:N_BOOT) {
    i <- if (b == 0) seq_len(nrow(D[[tp]][[1]])) else take(D[[tp]][[1]])
    im[[length(im) + 1]] <- cbind(data.frame(model = "area", seed = P$discharge$seed, boot = b, Type = tp), imp_unit(D[[tp]]$area[i, ]))
    if (b == 0) im[[length(im) + 1]] <- cbind(data.frame(model = "discharge", seed = P$discharge$seed, boot = b, Type = tp), imp_unit(D[[tp]]$discharge))
  }
  for (tp in ECO) for (m in names(P)) {
    df <- D[[tp]][[m]]; blk <- as.integer(cut(df$lon, seq(-180, 180, length.out = 5), include.lowest = TRUE))
    v <- sapply(sort(unique(blk)), function(k) {
      te <- df[blk == k, ]; if (length(unique(te$presence)) < 2) return(NA)
      auc_of(te$presence, predict(fit(df[blk != k, ], FORM), te))
    })
    au[[length(au) + 1]] <- data.frame(model = m, seed = P$discharge$seed, Type = tp, auc = mean(v, na.rm = TRUE))
  }
  message("  done seed ", P$discharge$seed)
  list(coef = dplyr::bind_rows(co), scen = dplyr::bind_rows(sc), imp = dplyr::bind_rows(im), auc = dplyr::bind_rows(au))
}, mc.cores = CORES)
bad <- vapply(res, function(r) inherits(r, "try-error") || is.null(r$coef), logical(1))
if (any(bad)) stop("draw failed: ", paste(basename(runs)[bad], collapse = ", "), "\n", res[bad][[1]])
O <- lapply(setNames(nm = c("coef", "scen", "imp", "auc")), function(k) dplyr::bind_rows(lapply(res, `[[`, k)))
for (k in names(O)) write.csv(O[[k]], file.path(root, paste0("onestage_area_", k, ".csv")), row.names = FALSE)

# ── checks against the main runs ─────────────────────────────────────────────
chk <- function(x, f, by, col) {
  k <- dplyr::inner_join(x, read.csv(file.path(root, f)), by = by)
  message(sprintf("check vs %s: %d matched, max |diff| = %.2g", f, nrow(k), max(abs(k[[paste0(col, ".x")]] - k[[paste0(col, ".y")]]))))
}
chk(dplyr::filter(O$scen, model == "discharge"), "onestage_scen_reps.csv", c("seed", "boot", "Type", "scenario"), "mean_suit")
i16 <- read.csv(file.path(root, "onestage_imp_reps.csv")) |> dplyr::filter(is.na(species))
k16 <- dplyr::inner_join(dplyr::filter(O$imp, model == "discharge"), i16, by = c("seed", "boot", "Type", "var"))
message(sprintf("check vs onestage_imp_reps.csv: %d matched, max |diff| = %.2g", nrow(k16), max(abs(k16$shapley.x - k16$shapley.y))))
c20 <- read.csv(file.path(root, "onestage_3v_coef.csv")) |> dplyr::filter(spec == "swap_B") |>
  dplyr::mutate(term = sub("log_upstream", "log_discharge", term))
k20 <- dplyr::inner_join(dplyr::filter(O$coef, model == "area"), c20, by = c("seed", "boot", "Type", "term"))
message(sprintf("check vs onestage_3v_coef.csv (swap_B): %d matched, max |diff| = %.2g", nrow(k20), max(abs(k20$estimate.x - k20$estimate.y))))

# ── report ───────────────────────────────────────────────────────────────────
f3 <- function(x, b, f = "%.2f") sprintf(paste0(f, " [", f, ", ", f, "]"), median(x[b == 0]), quantile(x, .025), quantile(x, .975))
wide <- function(d) print(as.data.frame(tidyr::pivot_wider(d, names_from = Type, values_from = txt)), right = FALSE)
message("\neffects per SD (×), river size = log_discharge row:")
wide(O$coef |> dplyr::filter(!grepl("SST", term)) |> dplyr::group_by(term, model, Type) |>
  dplyr::summarise(txt = f3(exp(estimate), boot), .groups = "drop"))
message("\nscenarios, % change in mean suitability:")
wide(O$scen |> dplyr::filter(scenario != "Baseline") |> dplyr::group_by(scenario, model, Type) |>
  dplyr::summarise(txt = f3(pct, boot, "%.1f"), .groups = "drop"))
message("\nscenarios, paired difference area − discharge (percentage points):")
wide(O$scen |> dplyr::filter(scenario != "Baseline") |> dplyr::select(-mean_suit) |>
  tidyr::pivot_wider(names_from = model, values_from = pct) |> dplyr::group_by(scenario, Type) |>
  dplyr::summarise(txt = f3(area - discharge, boot, "%.2f"), .groups = "drop"))
I <- dplyr::bind_rows(dplyr::filter(O$imp, model == "area"), dplyr::mutate(i16, model = "discharge")) |>
  dplyr::mutate(share = 100 * shapley / d2_full, lshare = 100 * local / (d2_full - d2_sst))
message("\nimportance, share of all five (%):")
wide(I |> dplyr::group_by(var, model, Type) |> dplyr::summarise(txt = f3(share, boot, "%.1f"), .groups = "drop"))
message("\nimportance, share beyond SST (%):")
wide(I |> dplyr::filter(var != "SST") |> dplyr::group_by(var, model, Type) |> dplyr::summarise(txt = f3(lshare, boot, "%.1f"), .groups = "drop"))
message("\nfirst among the four beyond SST (% of fits):")
wide(I |> dplyr::filter(var != "SST") |> dplyr::group_by(model, seed, boot, Type) |> dplyr::mutate(r = rank(-local)) |>
  dplyr::group_by(var, model, Type) |> dplyr::summarise(txt = sprintf("%.0f", 100 * mean(r == 1)), .groups = "drop"))
message("\nfit: D² area − discharge as % of the discharge model's gain beyond SST (paired):")
wide(I |> dplyr::distinct(model, seed, boot, Type, d2_full, d2_sst) |>
  tidyr::pivot_wider(names_from = model, values_from = c(d2_full, d2_sst)) |>
  dplyr::mutate(g = 100 * (d2_full_area - d2_full_discharge) / (d2_full_discharge - d2_sst_discharge)) |>
  dplyr::group_by(Type) |> dplyr::summarise(txt = f3(g, boot, "%.1f"), .groups = "drop"))
message("\nspatial-block CV AUC, median [range] over draws:")
wide(O$auc |> dplyr::group_by(model, Type) |> dplyr::summarise(txt = sprintf("%.3f [%.3f, %.3f]", median(auc), min(auc), max(auc)), .groups = "drop"))
wide(O$auc |> tidyr::pivot_wider(names_from = model, values_from = auc) |> dplyr::group_by(Type) |>
  dplyr::summarise(txt = sprintf("%+.3f [%+.3f, %+.3f]", median(area - discharge), min(area - discharge), max(area - discharge)), .groups = "drop"))
