# =============================================================================
# R/onestage_lib.R — shared pieces of the one-stage model
# (sourced by R/08_onestage_glm.R, R/10_onestage_scenarios.R and
#  R/12_onestage_species.R)
#
# Logistic regression, presences against the whole coastal background:
#     SST (linear + quadratic: the thermal niche is unimodal),
#     salinity, σk (log Kd490 not explained by salinity and SST), log10 distance.
# Predictors are standardised on the coastal background (mean 0, SD 1).
# =============================================================================
ECO  <- c("Seagrass", "Mangrove", "Kelp")
VARS <- c("SST", "Salinity", "sigk", "log_dist")
FORM  <- presence ~ z_SST + I(z_SST^2) + z_Salinity + z_sigk + z_log_dist
FORM2 <- presence ~ z_Salinity + z_sigk + z_log_dist          # climate-matched, no SST

list_draws <- function(root) {
  runs <- list.dirs(root, recursive = FALSE)
  runs[grepl("^struct_s[0-9]+$", basename(runs))]
}

prep <- function(d) {
  bc <- as.data.frame(readRDS(file.path(d, "rds", "bc.rds")))
  bg <- as.data.frame(readRDS(file.path(d, "rds", "bg_df.rds")))
  # σk exactly as the pipeline (ST): log Kd490 ~ salinity + SST, presences + background
  kd <- dplyr::bind_rows(bc[, c("Kd490","Salinity","SST")], bg[, c("Kd490","Salinity","SST")]) |>
    dplyr::filter(Kd490 > 0)
  m  <- lm(log(Kd490) ~ Salinity + SST, data = kd)
  bc$sigk <- log(bc$Kd490) - predict(m, bc); bg$sigk <- log(bg$Kd490) - predict(m, bg)
  ok <- function(x) x[stats::complete.cases(x[, c("lon","lat",VARS)]), ]
  bc <- ok(bc); bg <- ok(bg)
  # standardise on the coastal background
  mu <- sapply(bg[, VARS], mean); sdv <- sapply(bg[, VARS], sd)
  z  <- function(x) { for (v in VARS) x[[paste0("z_", v)]] <- (x[[v]] - mu[v]) / sdv[v]; x }
  list(bc = z(bc), bg = z(bg), mu = mu, sd = sdv, z = z, sigk_model = m,
       seed = as.integer(sub(".*_s", "", basename(d))))
}

# Estimator. Background down-weighted to the presence total, so presences and
# background carry equal weight whatever the ratio. Default (since 2026-12-08):
# weakly informative Cauchy(0, 2.5) priors (arm::bayesglm; Gelman et al. 2008,
# Ann. Appl. Stat. 2:1360). Species with 30–100 records and a narrow range
# otherwise separate (salinity odds ratios in the thousands); for the
# ecosystems the prior changes the effects of interest by ≤ 0.03.
# BC_FIT=glm gives the plain maximum-likelihood fit of the 2026-12-07 runs.
FIT_METHOD <- Sys.getenv("BC_FIT", "bayes")
fit <- function(df, form) {
  df$w_ <- ifelse(df$presence == 1, 1, sum(df$presence == 1) / sum(df$presence == 0))
  if (FIT_METHOD == "glm")
    suppressWarnings(glm(form, data = df, family = binomial, weights = w_))
  else
    suppressWarnings(arm::bayesglm(form, data = df, family = binomial, weights = w_,
                                   prior.scale = 2.5, prior.df = 1))
}

# species = NULL: the whole ecosystem; otherwise only that species' presences,
# against the same (whole coastal) background
make_df <- function(P, tp, matched = FALSE, species = NULL) {
  pres <- P$bc[P$bc$Type == tp, ]; bg <- P$bg
  if (!is.null(species)) pres <- pres[!is.na(pres$species) & pres$species %in% species, ]
  if (matched) {
    sq <- quantile(pres$SST, c(.05, .95)); lq <- quantile(pres$lat, c(.05, .95))
    bg <- bg[bg$SST >= sq[1] & bg$SST <= sq[2] & bg$lat >= lq[1] & bg$lat <= lq[2], ]
  }
  df <- rbind(cbind(pres[, c("lon","lat",paste0("z_",VARS),VARS)], presence = 1L),
              cbind(bg[,   c("lon","lat",paste0("z_",VARS),VARS)], presence = 0L))
  df$cell <- paste(floor(df$lon), floor(df$lat))
  df
}

# bootstrap of 1-degree cells (spatial blocks)
boot_cells <- function(df) {
  cells <- unique(df$cell); take <- sample(cells, length(cells), replace = TRUE)
  idx <- split(seq_len(nrow(df)), df$cell)[take]
  df[unlist(idx, use.names = FALSE), ]
}

# ── regulation scenarios (PART 7 settings) ───────────────────────────────────
L_PLUME <- 50
SCEN <- data.frame(
  name = c("Baseline", "Kd490_only", "Dist_only", "Combined_30", "Combined_50", "Combined_70"),
  f    = c(0, 0.5, 0.5, 0.3, 0.5, 0.7),
  kd   = c(FALSE, TRUE, FALSE, TRUE, TRUE, TRUE),
  dk   = c(FALSE, FALSE, TRUE, TRUE, TRUE, TRUE))
TERMS <- c("(Intercept)", "z_SST", "I(z_SST^2)", "z_Salinity", "z_sigk", "z_log_dist")

# World grid as PART 7 uses it (depth-filtered), restricted to the coast
load_grid <- function(run) {
  g  <- readRDS(file.path(run, "rds", "sc_results.rds"))$Baseline
  ct <- readRDS(file.path(run, "rds", "coast_thresh.rds"))
  g  <- g[g$dist_km_baseline <= ct, c("lon", "lat", "SST", "Salinity", "Kd490", "dist_km")]
  g  <- g[stats::complete.cases(g), ]
  attr(g, "coast_thresh") <- ct
  g
}
scen_grid <- function(g, s) {
  decay <- exp(-g$dist_km / L_PLUME)
  if (s$kd) g$Kd490   <- pmax(g$Kd490 * (1 - s$f * decay), 1e-4)
  if (s$dk) g$dist_km <- g$dist_km * (1 + s$f * decay)
  g
}
# design matrix in TERMS order, with this draw's σk model and standardisation
design <- function(g, P) {
  g$log_dist <- log10(g$dist_km + 1)
  g$sigk     <- log(pmax(g$Kd490, 1e-6)) - as.numeric(predict(P$sigk_model, newdata = g))
  g <- P$z(g)
  cbind(1, g$z_SST, g$z_SST^2, g$z_Salinity, g$z_sigk, g$z_log_dist)
}
scen_designs <- function(g, P) {
  X <- lapply(seq_len(nrow(SCEN)), function(i) design(scen_grid(g, SCEN[i, ]), P))
  names(X) <- SCEN$name
  X
}
