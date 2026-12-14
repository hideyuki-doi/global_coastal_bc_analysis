# =============================================================================
# R/18_onestage_sensitivity.R — checks raised by the internal review of the
# 2026-12-08 report (one-stage model of R/onestage_lib.R)
#
#   BC_N_BOOT=20 BC_CORES=8 Rscript R/18_onestage_sensitivity.R output_bgseeds
#
#   city     + log10 distance to the nearest populated place (Natural Earth,
#            scale 10; already in bc/bg as log_city) as a sampling-effort
#            proxy. Sensitivity only (user decision 2026-12-08): coefficients,
#            the local Shapley split with city as a fifth local variable, and
#            the scenarios with city held fixed.
#   block10  10-degree instead of 1-degree cells in the bootstrap:
#            coefficients, local split (rank of distance), scenarios.
#   weight   background weight × 0.25 and × 4 (the "background = presence
#            total" weight fixes the intercept, i.e. an assumed prevalence of
#            0.5): scenarios, full data only.
#   L150     scenarios with L = 150 km (kelp's best decay length, R/14) on
#            the main fits (same seeds and resamples as R/08 and R/10).
#   mouth    discharge comes from the straight-line nearest mouth, distance
#            from the over-water route where land blocks the straight line;
#            refit without those points.
#   turb     R² of log Kd490 on salinity + SST, on log distance + log
#            discharge, and on all four (background; presences + background).
#   Lprof    profile of L in exp(−D/L) with fit() (bayesglm in the logistic runs).
#   QxD      gain in D² from a distance × discharge interaction.
#
# Outputs (in <root>): onestage_sens_coef.csv, onestage_sens_local.csv,
#   onestage_sens_scen.csv, onestage_sens_misc.csv
# =============================================================================
suppressPackageStartupMessages(library(dplyr))
a <- commandArgs(TRUE); root <- if (length(a) >= 1) a[1] else "output_bgseeds"
N_BOOT <- as.integer(Sys.getenv("BC_N_BOOT", "20"))
CORES  <- as.integer(Sys.getenv("BC_CORES", "8"))
source("R/onestage_lib.R")
runs <- list_draws(root)
MAIN_SC <- c("Baseline", "Kd490_only", "Dist_only", "Combined_30", "Combined_50", "Combined_70")
FORM_C  <- update(FORM, . ~ . + z_log_city)
FORM_QD <- update(FORM, . ~ . + z_log_dist:z_log_discharge)
LOC4 <- IMP_GROUPS[-1]
LOC5 <- c(LOC4, list(log_city = "z_log_city"))

# ── river mouths (as blue_carbon_full.R: outlets of rivers with ORD_FLOW ≤ 5) ──
suppressPackageStartupMessages(library(sf))
shp <- "HydroRIVERS_v10_shp/HydroRIVERS_v10_shp/HydroRIVERS_v10.shp"
lay <- sf::st_layers(shp)$name[1]
riv <- sf::st_read(shp, quiet = TRUE, query = sprintf(
  "SELECT * FROM \"%s\" WHERE ORD_FLOW <= 5 AND NEXT_DOWN = 0 AND ENDORHEIC = 0", lay))
mxy <- do.call(rbind, lapply(sf::st_geometry(riv), function(g) { m <- sf::st_coordinates(g); m[nrow(m), 1:2] }))
mouths <- sf::st_as_sf(data.frame(lon = mxy[, 1], lat = mxy[, 2], Q = riv$DIS_AV_CMS),
                       coords = c("lon", "lat"), crs = 4326)
OW_CELL_KM <- terra::res(terra::rast("output/overwater_dist.tif"))[1] * 111
rm(riv, mxy)
blocked_of <- function(d) {          # over-water route used instead of the straight line
  p  <- sf::st_as_sf(d[, c("lon", "lat")], coords = c("lon", "lat"), crs = 4326)
  nn <- sf::st_nearest_feature(p, mouths)
  gc <- as.numeric(sf::st_distance(p, mouths[nn, ], by_element = TRUE)) / 1000
  list(blocked = d$dist_km > gc + 2 * OW_CELL_KM, q_same = abs(mouths$Q[nn] - d$discharge_cms) < 1e-6)
}

# ── helpers ──────────────────────────────────────────────────────────────────
fit_w <- function(df, form, wmult = 1) {
  df$w_ <- ifelse(df$presence == 1, 1, wmult * sum(df$presence == 1) / sum(df$presence == 0))
  if (FIT_METHOD == "glm") suppressWarnings(glm(form, data = df, family = binomial, weights = w_))
  else suppressWarnings(arm::bayesglm(form, data = df, family = binomial, weights = w_,
                                      prior.scale = 2.5, prior.df = 1))
}
# make_df() plus extra columns, same rows in the same order (so boot_cells()
# draws the same resamples from the same RNG state)
EXTRA <- c("z_log_city", "dist_km", "Kd490", "discharge_cms", "blocked")
mk <- function(P, tp, block_deg = 1) {
  pres <- P$bc[P$bc$Type == tp, ]; bg <- P$bg
  cols <- c("lon", "lat", paste0("z_", VARS), VARS, EXTRA)
  df <- rbind(cbind(pres[, cols], presence = 1L), cbind(bg[, cols], presence = 0L))
  df$cell <- paste(floor(df$lon / block_deg), floor(df$lat / block_deg))
  df
}
# Shapley split of the gain over SST only among `locals` (SST always in)
local_split <- function(dd, locals) {
  dev0 <- deviance(fit(dd, presence ~ 1)); nm <- names(locals); k <- length(nm)
  S <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), k))); colnames(S) <- nm
  key <- apply(S, 1, function(on) paste(as.integer(on), collapse = ""))
  d2 <- setNames(apply(S, 1, function(on) {
    tr <- c("z_SST", "I(z_SST^2)", unlist(locals[on]))
    1 - deviance(fit(dd, as.formula(paste("presence ~", paste(tr, collapse = " + "))))) / dev0
  }), key)
  v <- function(set) d2[[paste(as.integer(nm %in% set), collapse = "")]]
  phi <- sapply(nm, function(j) {
    o <- setdiff(nm, j); tot <- 0
    for (m in 0:length(o)) for (st in (if (m == 0) list(character(0)) else utils::combn(o, m, simplify = FALSE)))
      tot <- tot + factorial(m) * factorial(k - m - 1) / factorial(k) * (v(c(st, j)) - v(st))
    tot
  })
  data.frame(var = nm, local = unname(phi), d2_full = v(nm), d2_sst = v(character(0)))
}
scen_pct <- function(X, cf, keep = MAIN_SC, dd = NULL) {
  m <- sapply(X[keep], function(x) mean(inv_link(eta_of(x, cf, dd))))
  data.frame(scenario = keep, mean_suit = unname(m), pct = unname(100 * (m / m[["Baseline"]] - 1)))
}
scen_designs_L <- function(g, P, L) {
  old <- L_PLUME; L_PLUME <<- L; on.exit(L_PLUME <<- old)
  scen_designs(g, P)
}

# grid as load_grid(), plus the distance to the nearest populated place
g_all <- readRDS(file.path(runs[1], "rds", "sc_results.rds"))$Baseline
ct    <- readRDS(file.path(runs[1], "rds", "coast_thresh.rds"))
g_all <- g_all[g_all$dist_km_baseline <= ct, ]
keep  <- stats::complete.cases(g_all[, c("lon", "lat", "SST", "Salinity", "Kd490", "dist_km", "discharge_cms")])
grid0 <- load_grid(runs[1])
city_grid <- g_all$dist_city_km[keep]
stopifnot(nrow(grid0) == length(city_grid), all(abs(grid0$lon - g_all$lon[keep]) < 1e-9))
message(sprintf("%d draws, %d bootstraps, %d coastal cells, %d mouths", length(runs), N_BOOT, nrow(grid0), nrow(mouths)))

res <- parallel::mclapply(runs, function(d) {
  P <- prep(d)
  for (nm in c("bc", "bg")) {
    x <- P[[nm]]; b <- blocked_of(x); x$blocked <- b$blocked; x$q_same <- b$q_same; P[[nm]] <- x
  }
  mu_c <- mean(P$bg$log_city); sd_c <- sd(P$bg$log_city)
  P$bc$z_log_city <- (P$bc$log_city - mu_c) / sd_c; P$bg$z_log_city <- (P$bg$log_city - mu_c) / sd_c
  X    <- scen_designs(grid0, P)
  zc   <- (log10(city_grid + 1) - mu_c) / sd_c
  Xc   <- lapply(X, function(x) cbind(x, z_log_city = zc))
  X150 <- scen_designs_L(grid0, P, 150)
  co <- list(); lo <- list(); sc <- list(); mi <- list()
  add_coef <- function(check, b, tp, cf) co[[length(co) + 1]] <<-
    data.frame(check = check, seed = P$seed, boot = b, Type = tp, term = names(cf), estimate = unname(cf))
  add_scen <- function(check, b, tp, s) sc[[length(sc) + 1]] <<- cbind(data.frame(check = check, seed = P$seed, boot = b, Type = tp), s)

  # (1) main fits with the RNG stream of R/08 and R/10, for the L = 150 km scenarios
  set.seed(P$seed)
  for (tp in ECO) {
    df <- mk(P, tp)
    for (b in 0:N_BOOT) {
      dd <- if (b == 0) df else boot_cells(df)
      cf <- coef(fit(dd, FORM))[TERMS]
      add_coef("main_check", b, tp, cf[c("z_sigk", "z_log_dist")])
      add_scen("L150", b, tp, scen_pct(X150, cf, dd = dd))
    }
  }
  # (2) city and (3) 10-degree blocks
  set.seed(P$seed + 4242)
  for (tp in ECO) {
    df <- mk(P, tp); df10 <- mk(P, tp, block_deg = 10)
    for (b in 0:N_BOOT) {
      dd <- if (b == 0) df else boot_cells(df)
      cf <- coef(fit(dd, FORM_C))[c(TERMS, "z_log_city")]
      add_coef("city", b, tp, cf[-1])
      add_scen("city", b, tp, scen_pct(Xc, cf, dd = dd))
      lo[[length(lo) + 1]] <- cbind(data.frame(check = "city", seed = P$seed, boot = b, Type = tp), local_split(dd, LOC5))
      if (b > 0) {
        d10 <- boot_cells(df10)
        cf <- coef(fit(d10, FORM))[TERMS]
        add_coef("block10", b, tp, cf[-1])
        add_scen("block10", b, tp, scen_pct(X, cf, dd = d10))
        lo[[length(lo) + 1]] <- cbind(data.frame(check = "block10", seed = P$seed, boot = b, Type = tp), local_split(d10, LOC4))
      }
    }
    # (4) background weight (prevalence assumption), full data
    # For MaxEnt the slopes do not depend on a background weight; the same
    # assumption sits in the intercept of the cloglog output, so it is shifted
    # by −log(w) (the logistic fit with background × w shifts it about as much).
    for (wm in c(0.25, 4)) {
      if (FIT_METHOD == "maxent") { cf <- coef(fit(df, FORM))[TERMS]; cf[1] <- cf[1] - log(wm) }
      else cf <- coef(fit_w(df, FORM, wm))[TERMS]
      add_coef(sprintf("weight_x%g", wm), 0, tp, cf[-1])
      add_scen(sprintf("weight_x%g", wm), 0, tp, scen_pct(X, cf, SCEN$name, dd = df))
    }
    # (5) without points whose distance runs along a land-blocked route
    m5 <- fit(df[!df$blocked, ], FORM); add_coef("mouth_unblocked", 0, tp, coef(m5)[TERMS][-1])
    # (6) Q × D interaction, (7) L profile with bayesglm
    dev0 <- deviance(fit(df, presence ~ 1))
    d2m  <- 1 - deviance(fit(df, FORM)) / dev0
    d2qd <- 1 - deviance(fit(df, FORM_QD)) / dev0
    lprof <- sapply(c(2, 5, 10, 20, 50, 100, 200, 500), function(L) {
      dd <- df; e <- exp(-dd$dist_km / L); eb <- exp(-P$bg$dist_km / L)
      dd$z_e <- (e - mean(eb)) / sd(eb)
      deviance(fit(dd, presence ~ z_SST + I(z_SST^2) + z_Salinity + z_sigk + z_e + z_log_discharge))
    })
    mi[[length(mi) + 1]] <- data.frame(seed = P$seed, Type = tp,
      blocked_pres = mean(df$blocked[df$presence == 1]), blocked_bg = mean(df$blocked[df$presence == 0]),
      q_same_pres = mean(P$bc$q_same[P$bc$Type == tp]),
      dD2_QxD = d2qd - d2m, L_best_bayes = c(2, 5, 10, 20, 50, 100, 200, 500)[which.min(lprof)])
  }
  # (8) turbidity: how much of log Kd490 climate (S + SST) and rivers (D + Q) explain
  r2 <- function(x, f) summary(lm(f, data = x[x$Kd490 > 0, ]))$r.squared
  for (pop in c("background", "pres+bg")) {
    x <- if (pop == "background") P$bg else dplyr::bind_rows(P$bc[, names(P$bg)[names(P$bg) %in% names(P$bc)]], P$bg)
    mi[[length(mi) + 1]] <- data.frame(seed = P$seed, Type = paste0("turb_", pop),
      r2_ST = r2(x, log(Kd490) ~ Salinity + SST), r2_DQ = r2(x, log(Kd490) ~ log_dist + log_discharge),
      r2_all = r2(x, log(Kd490) ~ Salinity + SST + log_dist + log_discharge))
  }
  message("  done seed ", P$seed)
  list(coef = dplyr::bind_rows(co), local = dplyr::bind_rows(lo), scen = dplyr::bind_rows(sc),
       misc = dplyr::bind_rows(mi))
}, mc.cores = CORES)
bad <- vapply(res, inherits, logical(1), "try-error")
if (any(bad)) stop("failed draws: ", paste(runs[bad], collapse = ", "), "\n", res[bad][[1]])
pick <- function(k) dplyr::bind_rows(lapply(res, `[[`, k))
coef <- pick("coef"); loc <- pick("local"); scen <- pick("scen"); misc <- pick("misc")
write.csv(coef, file.path(root, "onestage_sens_coef.csv"), row.names = FALSE)
write.csv(loc,  file.path(root, "onestage_sens_local.csv"), row.names = FALSE)
write.csv(scen, file.path(root, "onestage_sens_scen.csv"), row.names = FALSE)
write.csv(misc, file.path(root, "onestage_sens_misc.csv"), row.names = FALSE)

# ── summaries (median of the full-data fits over draws; 95% over draws × boots) ──
or_txt <- function(x, b) sprintf("%.2f [%.2f, %.2f]%s", exp(median(x[b == 0])), exp(quantile(x, .025)),
                                 exp(quantile(x, .975)), ifelse(quantile(x, .025) > 0 | quantile(x, .975) < 0, "*", ""))
pc_txt <- function(x, b) sprintf("%.1f [%.1f, %.1f]", median(x[b == 0]), quantile(x, .025), quantile(x, .975))

chk <- coef |> dplyr::filter(check == "main_check") |>
  dplyr::inner_join(read.csv(file.path(root, "onestage_coef_reps.csv")) |>
                      dplyr::filter(term %in% c("sigk", "log_dist")) |>
                      dplyr::mutate(term = paste0("z_", term)), by = c("seed", "boot", "Type", "term"))
message(sprintf("main fits vs R/08: %d matched, max |diff| = %.2g", nrow(chk), max(abs(chk$estimate.x - chk$estimate.y))))

message("\nodds ratios per SD, median [95%]:")
print(as.data.frame(coef |> dplyr::filter(check != "main_check", !grepl("SST", term)) |>
  dplyr::group_by(check, Type, term) |>
  dplyr::summarise(txt = if (dplyr::n_distinct(boot) > 1) or_txt(estimate, boot) else sprintf("%.2f", exp(median(estimate))),
                   .groups = "drop") |>
  tidyr::pivot_wider(names_from = Type, values_from = txt)), right = FALSE)

message("\nlocal split (% of the gain over SST only), median [95%]; share of draws × boots where distance")
message("is first among the four environmental local variables (salinity, σk, distance, discharge):")
ls <- loc |> dplyr::mutate(sh = 100 * local / (d2_full - d2_sst))
print(as.data.frame(ls |> dplyr::group_by(check, Type, var) |>
  dplyr::summarise(txt = sprintf("%.0f [%.0f, %.0f]", median(sh[boot == 0 | check == "block10"]),
                                 quantile(sh, .025), quantile(sh, .975)), .groups = "drop") |>
  tidyr::pivot_wider(names_from = Type, values_from = txt)), right = FALSE)
print(as.data.frame(ls |> dplyr::filter(var != "log_city") |> dplyr::group_by(check, seed, boot, Type) |>
  dplyr::summarise(first = var[which.max(local)], .groups = "drop") |>
  dplyr::group_by(check, Type) |> dplyr::summarise(dist_first = round(100 * mean(first == "log_dist")), .groups = "drop")))
message("\nD² full model (median over draws, full data):")
print(as.data.frame(ls |> dplyr::filter(boot == 0) |> dplyr::distinct(check, seed, Type, d2_full, d2_sst) |>
  dplyr::group_by(check, Type) |> dplyr::summarise(d2_full = round(median(d2_full), 3), d2_sst = round(median(d2_sst), 3), .groups = "drop")))

message("\nscenarios, % change in mean coastal suitability, median [95%]:")
print(as.data.frame(scen |> dplyr::filter(scenario != "Baseline") |> dplyr::group_by(check, Type, scenario) |>
  dplyr::summarise(txt = if (dplyr::n_distinct(boot) > 1) pc_txt(pct, boot) else sprintf("%.1f", median(pct)), .groups = "drop") |>
  tidyr::pivot_wider(names_from = Type, values_from = txt)), right = FALSE)
message("\nmain scenarios on the intercept-free scale (Σ e^η, R/10 pct_occ), median [95%]:")
rp <- read.csv(file.path(root, "onestage_scen_reps.csv"))
print(as.data.frame(rp |> dplyr::filter(scenario %in% MAIN_SC[-1]) |> dplyr::group_by(Type, scenario) |>
  dplyr::summarise(txt = pc_txt(pct_occ, boot), .groups = "drop") |>
  tidyr::pivot_wider(names_from = Type, values_from = txt)), right = FALSE)

message("\nmouth, Q × D, L profile (median over draws [range]):")
print(as.data.frame(misc |> dplyr::filter(!grepl("^turb", Type)) |> dplyr::group_by(Type) |>
  dplyr::summarise(blocked_pres = round(median(blocked_pres), 3), blocked_bg = round(median(blocked_bg), 3),
                   q_same_pres = round(median(q_same_pres), 3),
                   dD2_QxD_max = signif(max(dD2_QxD), 2), L_best_bayes = median(L_best_bayes),
                   L_range = paste(range(L_best_bayes), collapse = "–"))))
message("\nturbidity: R² of log Kd490 (median over draws [range]):")
print(as.data.frame(misc |> dplyr::filter(grepl("^turb", Type)) |> dplyr::group_by(Type) |>
  dplyr::summarise(dplyr::across(c(r2_ST, r2_DQ, r2_all),
                                 \(x) sprintf("%.3f [%.3f–%.3f]", median(x), min(x), max(x))))))
