# =============================================================================
# R/20_onestage_three_vars.R — salinity, distance and discharge in one model
#
#   OMP_NUM_THREADS=1 BC_N_BOOT=20 BC_CORES=8 Rscript R/20_onestage_three_vars.R output_maxent
#
# The co-author (2026-12-22) asked us to defend having salinity, distance to
# the river mouth and discharge in the same model. Three answers:
#   1. how strongly the predictors go together: correlations and VIF on the
#      coastal background (median over the ten draws), and on all coastal cells
#   2. what each effect does when one of the three leaves the model
#      (main, no_S, no_dist, no_Q) or discharge is replaced by catchment
#      area (swap_B: the river-size measure that needs no runoff model)
#   3. the distance profile of salinity, discharge and σk over the coastal
#      grid (for the figure, R/21)
# Same data preparation, bootstrap resamples and RNG stream as R/14, so
# main / no_dist / no_Q reproduce onestage_checks_coef.csv exactly (checked
# at the end).
# Outputs in <root>: onestage_3v_coef.csv, onestage_3v_d2.csv,
# onestage_3v_cor.csv, onestage_3v_vif.csv, onestage_3v_profile.csv
# =============================================================================
suppressPackageStartupMessages(library(dplyr))
a <- commandArgs(TRUE); root <- if (length(a) >= 1) a[1] else "output_maxent"
N_BOOT <- as.integer(Sys.getenv("BC_N_BOOT", "20"))
CORES  <- as.integer(Sys.getenv("BC_CORES", "8"))   # server cap
source("R/onestage_lib.R")
runs <- list_draws(root)

# ── data exactly as R/14 (same completeness filter, so the same rows) ────────
XV <- c("SST", "Salinity", "sigk", "log_dist", "inv_dist", "exp_dist", "log_discharge",
        "log_upstream", "sigk_STx", "sigk_T", "logK")
prep_x <- function(d) {
  P  <- prep(d)
  bc <- as.data.frame(readRDS(file.path(d, "rds", "bc.rds")))
  bg <- as.data.frame(readRDS(file.path(d, "rds", "bg_df.rds")))
  kd <- dplyr::bind_rows(bc[, c("Kd490","Salinity","SST")], bg[, c("Kd490","Salinity","SST")]) |>
    dplyr::filter(Kd490 > 0)
  mST  <- lm(log(Kd490) ~ Salinity + SST, data = kd)
  mSTx <- lm(log(Kd490) ~ Salinity * SST, data = kd)
  mT   <- lm(log(Kd490) ~ SST, data = kd)
  add <- function(x) {
    x$logK     <- log(pmax(x$Kd490, 1e-6))
    x$sigk     <- x$logK - predict(mST, x)
    x$sigk_STx <- x$logK - predict(mSTx, x)
    x$sigk_T   <- x$logK - predict(mT, x)
    x$inv_dist <- 1 / (x$dist_km + 1)
    x$exp_dist <- exp(-x$dist_km / 50)
    x
  }
  bc <- add(bc); bg <- add(bg)
  ok <- function(x) x[stats::complete.cases(x[, c("lon", "lat", XV)]), ]
  bc <- ok(bc); bg <- ok(bg)
  mu <- sapply(bg[, XV], mean); sdv <- sapply(bg[, XV], sd)
  z  <- function(x) { for (v in XV) x[[paste0("z_", v)]] <- (x[[v]] - mu[v]) / sdv[v]; x }
  list(bc = z(bc), bg = z(bg), mu = mu, sd = sdv, seed = P$seed, mST = mST)
}
make_dfx <- function(P, tp) {
  cols <- c("lon", "lat", "dist_km", XV, paste0("z_", XV))
  df <- rbind(cbind(P$bc[P$bc$Type == tp, cols], presence = 1L), cbind(P$bg[, cols], presence = 0L))
  df$cell <- paste(floor(df$lon), floor(df$lat))
  df
}
base <- "presence ~ z_SST + I(z_SST^2)"
SPECS <- lapply(list(
  main    = paste(base, "+ z_Salinity + z_sigk + z_log_dist + z_log_discharge"),
  no_S    = paste(base, "+ z_sigk + z_log_dist + z_log_discharge"),
  no_dist = paste(base, "+ z_Salinity + z_sigk + z_log_discharge"),
  no_Q    = paste(base, "+ z_Salinity + z_sigk + z_log_dist"),
  swap_B  = paste(base, "+ z_Salinity + z_sigk + z_log_dist + z_log_upstream")), as.formula)
CV <- c("SST", "Salinity", "sigk", "log_dist", "log_discharge", "log_upstream")

res <- parallel::mclapply(runs, function(d) {
  P <- prep_x(d); set.seed(P$seed)
  coefs <- list(); d2s <- list()
  for (tp in ECO) {
    df <- make_dfx(P, tp)
    bs <- lapply(seq_len(N_BOOT), function(b) boot_cells(df))   # as R/14: same resamples for every spec
    dev0 <- deviance(fit(df, presence ~ 1))
    for (sp in names(SPECS)) {
      d2s[[length(d2s) + 1]] <- data.frame(spec = sp, seed = P$seed, Type = tp,
                                           d2 = 1 - deviance(fit(df, SPECS[[sp]])) / dev0)
      for (b in 0:N_BOOT) {
        cf <- coef(fit(if (b == 0) df else bs[[b]], SPECS[[sp]]))
        coefs[[length(coefs) + 1]] <- data.frame(spec = sp, seed = P$seed, boot = b, Type = tp,
                                                  term = names(cf)[-1], estimate = unname(cf[-1]))
      }
    }
  }
  X <- P$bg[, CV]
  cr <- as.data.frame(as.table(cor(X))); names(cr) <- c("v1", "v2", "r"); cr$seed <- P$seed
  v5 <- CV[1:5]
  vif <- sapply(v5, function(v) 1 / (1 - summary(lm(reformulate(setdiff(v5, v), v), data = X))$r.squared))
  message("  done seed ", P$seed)
  list(coef = dplyr::bind_rows(coefs), d2 = dplyr::bind_rows(d2s), cor = cr,
       vif = data.frame(seed = P$seed, var = v5, vif = unname(vif)))
}, mc.cores = CORES)
bad <- vapply(res, function(r) inherits(r, "try-error") || is.null(r$coef), logical(1))
if (any(bad)) stop("draw failed: ", paste(basename(runs)[bad], collapse = ", "))
coefs <- dplyr::bind_rows(lapply(res, `[[`, "coef")); d2s <- dplyr::bind_rows(lapply(res, `[[`, "d2"))
cors  <- dplyr::bind_rows(lapply(res, `[[`, "cor")); vifs <- dplyr::bind_rows(lapply(res, `[[`, "vif"))

# ── all coastal cells: correlations and the distance profile (draw 42) ───────
d42 <- runs[basename(runs) == "struct_s42"]; P42 <- prep(d42)
g <- load_grid(d42)
g$log_dist <- log10(g$dist_km + 1); g$log_discharge <- log10(pmax(g$discharge_cms, 0) + 1)
g$sigk <- log(pmax(g$Kd490, 1e-6)) - as.numeric(predict(P42$sigk_model, newdata = g))
gcor <- as.data.frame(as.table(cor(g[, CV[1:5]]))); names(gcor) <- c("v1", "v2", "r")
gcor$seed <- NA_integer_; gcor$where <- "grid"
cors$where <- "background"
BRK <- c(-Inf, 10, 25, 50, 100, Inf); LAB <- c("0–10", "10–25", "25–50", "50–100", "100–275")
g$band <- factor(LAB[findInterval(g$dist_km, BRK[-c(1, length(BRK))], left.open = TRUE) + 1], levels = LAB)
prof <- dplyr::bind_rows(lapply(c("Salinity", "discharge_cms", "sigk"), function(v)
  g |> dplyr::group_by(band) |>
    dplyr::summarise(var = v, n = dplyr::n(), med = median(.data[[v]]),
                     q25 = quantile(.data[[v]], .25), q75 = quantile(.data[[v]], .75), .groups = "drop")))

write.csv(coefs, file.path(root, "onestage_3v_coef.csv"), row.names = FALSE)
write.csv(d2s,   file.path(root, "onestage_3v_d2.csv"), row.names = FALSE)
write.csv(dplyr::bind_rows(cors, gcor), file.path(root, "onestage_3v_cor.csv"), row.names = FALSE)
write.csv(vifs,  file.path(root, "onestage_3v_vif.csv"), row.names = FALSE)
write.csv(prof,  file.path(root, "onestage_3v_profile.csv"), row.names = FALSE)

# ── report ───────────────────────────────────────────────────────────────────
message("\nCorrelations, coastal background (median over draws):")
cm <- cors |> dplyr::group_by(v1, v2) |> dplyr::summarise(r = median(r), .groups = "drop") |>
  tidyr::pivot_wider(names_from = v2, values_from = r)
print(as.data.frame(cm |> dplyr::mutate(dplyr::across(-v1, ~ round(.x, 2)))), right = FALSE)
message("\nCorrelations, all coastal cells (draw 42):")
print(round(cor(g[, CV[1:5]]), 2))
message("\nVIF (main five), median [range] over draws:")
print(as.data.frame(vifs |> dplyr::group_by(var) |>
  dplyr::summarise(vif = round(median(vif), 2), lo = round(min(vif), 2), hi = round(max(vif), 2))))
message("\nEffects per coastal SD, median of full-data fits [95% over draws × bootstrap] (* = excludes 1):")
cs <- coefs |> dplyr::filter(!grepl("SST", term)) |> dplyr::group_by(spec, Type, term) |>
  dplyr::summarise(txt = sprintf("%.2f [%.2f, %.2f]%s", exp(median(estimate[boot == 0])),
                                 exp(quantile(estimate, .025)), exp(quantile(estimate, .975)),
                                 ifelse(quantile(estimate, .025) > 0 | quantile(estimate, .975) < 0, "*", "")),
                   .groups = "drop") |>
  tidyr::pivot_wider(names_from = Type, values_from = txt)
print(as.data.frame(cs), right = FALSE)
message("\nIn-sample D² (median over draws):")
print(as.data.frame(d2s |> dplyr::group_by(spec, Type) |> dplyr::summarise(d2 = round(median(d2), 3), .groups = "drop") |>
  tidyr::pivot_wider(names_from = Type, values_from = d2)))
message("\nDistance profile over coastal cells (median [IQR]):")
print(as.data.frame(prof |> dplyr::mutate(dplyr::across(c(med, q25, q75), ~ signif(.x, 3)))))

# ── check against R/14 ───────────────────────────────────────────────────────
f14 <- file.path(root, "onestage_checks_coef.csv")
if (file.exists(f14)) {
  r14 <- read.csv(f14) |> dplyr::filter(spec %in% c("main", "no_dist", "no_Q"))
  chk <- dplyr::inner_join(r14, coefs, by = c("spec", "seed", "boot", "Type", "term"))
  message(sprintf("\nR/14 check: %d matched coefficients, max |diff| = %.2g",
                  nrow(chk), max(abs(chk$estimate.x - chk$estimate.y))))
}
