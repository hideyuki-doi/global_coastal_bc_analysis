# =============================================================================
# R/14_onestage_checks.R — the co-author's alternatives, inside the one-stage model
#
#   OMP_NUM_THREADS=4 BC_N_BOOT=20 Rscript R/14_onestage_checks.R output_bgseeds
#
# Every question raised in the comments, re-asked with the model now used
# (R/onestage_lib.R), so the answers no longer lean on the two-stage MaxEnt:
#
#   main        SST + SST² + S + σk + log D + log Q   (Q = discharge, in the main model since 2026-12-08)
#   dist_inv    1/(D+1) for log D           (comment 1: radial dilution)
#   dist_exp    exp(−D/L), L profiled       (comment 2: movement kernel)
#   plus_B      + log catchment area        (comment 1: catchment = total input)
#   sigk_STx    σk from log K ~ S·T         (comment 3: temperature-dependent decay)
#   sigk_T      σk from log K ~ T
#   logK        raw log Kd490 for σk        (no turbidity decomposition)
#   no_dist     main without log D          (comment 2: D only through S)
#   no_sigk     main without σk
#   no_Q        main without log Q          (the model of the first 2026-12-08 report)
#
# Besides CV AUC, the in-sample D² (1 − deviance / null deviance) of the full
# data is kept per spec, so the specs can be compared by explained deviance.
# Ten background draws × N_BOOT 1° cell bootstraps for the coefficients;
# spatial-block CV AUC (four longitude blocks) per draw. Outputs in <root>:
# onestage_checks_coef.csv, onestage_checks_auc.csv, onestage_checks_L.csv
# =============================================================================
suppressPackageStartupMessages(library(dplyr))
a <- commandArgs(TRUE); root <- if (length(a) >= 1) a[1] else "output_bgseeds"
N_BOOT <- as.integer(Sys.getenv("BC_N_BOOT", "20"))
source("R/onestage_lib.R")
runs <- list_draws(root)
auc_of <- function(y, p) as.numeric(pROC::auc(y, p, quiet = TRUE))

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
  list(bc = z(bc), bg = z(bg), mu = mu, sd = sdv, seed = P$seed)
}
make_dfx <- function(P, tp) {
  cols <- c("lon", "lat", "dist_km", XV, paste0("z_", XV))
  df <- rbind(cbind(P$bc[P$bc$Type == tp, cols], presence = 1L), cbind(P$bg[, cols], presence = 0L))
  df$cell <- paste(floor(df$lon), floor(df$lat))
  df
}

base <- "presence ~ z_SST + I(z_SST^2) + z_Salinity"
Q <- "+ z_log_discharge"
SPECS <- list(
  main     = paste(base, "+ z_sigk + z_log_dist", Q),
  dist_inv = paste(base, "+ z_sigk + z_inv_dist", Q),
  dist_exp = paste(base, "+ z_sigk + z_exp_dist", Q),
  plus_B   = paste(base, "+ z_sigk + z_log_dist", Q, "+ z_log_upstream"),
  sigk_STx = paste(base, "+ z_sigk_STx + z_log_dist", Q),
  sigk_T   = paste(base, "+ z_sigk_T + z_log_dist", Q),
  logK     = paste(base, "+ z_logK + z_log_dist", Q),
  no_dist  = paste(base, "+ z_sigk", Q),
  no_sigk  = paste(base, "+ z_log_dist", Q),
  no_Q     = paste(base, "+ z_sigk + z_log_dist"))
SPECS <- lapply(SPECS, as.formula)

coefs <- list(); aucs <- list(); Lprof <- list()
for (d in runs) {
  P <- prep_x(d); set.seed(P$seed)
  for (tp in ECO) {
    df  <- make_dfx(P, tp)
    blk <- as.integer(cut(df$lon, seq(-180, 180, length.out = 5), include.lowest = TRUE))
    bs  <- lapply(seq_len(N_BOOT), function(b) boot_cells(df))   # same resamples for every spec
    dev0 <- deviance(fit(df, presence ~ 1))
    for (sp in names(SPECS)) {
      d2 <- 1 - deviance(fit(df, SPECS[[sp]])) / dev0
      for (b in 0:N_BOOT) {
        dd <- if (b == 0) df else bs[[b]]
        cf <- coef(fit(dd, SPECS[[sp]]))
        coefs[[length(coefs) + 1]] <- data.frame(spec = sp, seed = P$seed, boot = b, Type = tp,
                                                  term = names(cf)[-1], estimate = unname(cf[-1]))
      }
      au <- sapply(sort(unique(blk)), function(k) {
        tr <- df[blk != k, ]; te <- df[blk == k, ]
        if (length(unique(te$presence)) < 2) return(NA)
        auc_of(te$presence, predict(fit(tr, SPECS[[sp]]), te, type = "response"))
      })
      aucs[[length(aucs) + 1]] <- data.frame(spec = sp, seed = P$seed, Type = tp, auc = mean(au, na.rm = TRUE), d2 = d2)
    }
    # profile of the decay length L in exp(−D/L): deviance of the plain glm fit
    # (the bayesglm profile in R/18 picks the same L: 50 / 20 / 200 km)
    for (L in c(2, 5, 10, 20, 50, 100, 200, 500)) {
      dd <- df; e <- exp(-dd$dist_km / L)
      dd$z_e <- (e - mean(exp(-P$bg$dist_km / L))) / sd(exp(-P$bg$dist_km / L))
      dd$w_ <- ifelse(dd$presence == 1, 1, sum(dd$presence == 1) / sum(dd$presence == 0))
      m <- suppressWarnings(glm(presence ~ z_SST + I(z_SST^2) + z_Salinity + z_sigk + z_e + z_log_discharge,
                                data = dd, family = binomial, weights = w_))
      Lprof[[length(Lprof) + 1]] <- data.frame(seed = P$seed, Type = tp, L = L, deviance = deviance(m))
    }
  }
  message("  done seed ", P$seed)
}
coefs <- dplyr::bind_rows(coefs); aucs <- dplyr::bind_rows(aucs); Lprof <- dplyr::bind_rows(Lprof)
write.csv(coefs, file.path(root, "onestage_checks_coef.csv"), row.names = FALSE)
write.csv(aucs,  file.path(root, "onestage_checks_auc.csv"), row.names = FALSE)
write.csv(Lprof, file.path(root, "onestage_checks_L.csv"), row.names = FALSE)

message("\nCV AUC and in-sample D² (median over draws), Δ vs main (median and range of paired differences):")
au <- aucs |> dplyr::group_by(seed, Type) |>
  dplyr::mutate(d = auc - auc[spec == "main"], dd2 = d2 - d2[spec == "main"]) |> dplyr::ungroup() |>
  dplyr::group_by(spec, Type) |> dplyr::summarise(d_min = round(min(d), 3), d_max = round(max(d), 3),
                                                  dd2_min = round(min(dd2), 3), dd2_max = round(max(dd2), 3),
                                                  auc = round(median(auc), 3), d_med = round(median(d), 3),
                                                  d2 = round(median(d2), 3), dd2_med = round(median(dd2), 3),
                                                  .groups = "drop")
print(as.data.frame(au), right = FALSE)
message("\nodds ratios per coastal SD, median [95%] (* = excludes 1):")
cs <- coefs |> dplyr::filter(!grepl("SST", term)) |> dplyr::group_by(spec, Type, term) |>
  dplyr::summarise(txt = sprintf("%.2f [%.2f, %.2f]%s", exp(median(estimate[boot == 0])),
                                 exp(quantile(estimate, .025)), exp(quantile(estimate, .975)),
                                 ifelse(quantile(estimate, .025) > 0 | quantile(estimate, .975) < 0, "*", "")),
                   .groups = "drop") |>
  tidyr::pivot_wider(names_from = Type, values_from = txt)
print(as.data.frame(cs), right = FALSE)
message("\nexp(−D/L) profile: best L per draw (deviance minimum), median:")
print(as.data.frame(Lprof |> dplyr::group_by(seed, Type) |> dplyr::slice_min(deviance, n = 1) |>
  dplyr::group_by(Type) |> dplyr::summarise(L_best = median(L), L_range = paste(range(L), collapse = "–"))))
