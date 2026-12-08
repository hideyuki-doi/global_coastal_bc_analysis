# =============================================================================
# R/onestage_lib.R — shared pieces of the one-stage model
# (sourced by R/08_onestage_glm.R, R/10_onestage_scenarios.R and
#  R/12_onestage_species.R)
#
# Logistic regression, presences against the whole coastal background:
#     SST (linear + quadratic: the thermal niche is unimodal),
#     salinity, σk (log Kd490 not explained by salinity and SST), log10 distance,
#     log10 discharge of the nearest river mouth (added 2026-12-08, user decision).
# Predictors are standardised on the coastal background (mean 0, SD 1).
# =============================================================================
ECO  <- c("Seagrass", "Mangrove", "Kelp")
VARS <- c("SST", "Salinity", "sigk", "log_dist", "log_discharge")
FORM  <- presence ~ z_SST + I(z_SST^2) + z_Salinity + z_sigk + z_log_dist + z_log_discharge
FORM2 <- presence ~ z_Salinity + z_sigk + z_log_dist + z_log_discharge   # climate-matched, no SST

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
# Main (user decision 2026-12-08): the two pathways of manuscript v5, each
# fading with distance d from the mouth as exp(−d/L): Kd490 × (1 − f e^(−d/L))
# (reaches the model through σk) and effective distance × (1 + f e^(−d/L)).
# Discharge is a predictor but held fixed in the main scenarios. Sensitivity:
# a third pathway lowering discharge itself, × (1 − f e^(−d/L)) ("withQ") or
# × (1 − f) in every cell ("withQ_nodecay"); the discharge pathway alone
# applies the cross-sectional "fewer near big rivers" association to a flow
# change, so it is not in the main numbers.
L_PLUME <- 50
SCEN <- data.frame(
  name = c("Baseline", "Kd490_only", "Dist_only", "Combined_30", "Combined_50", "Combined_70",
           "Q_only", "Combined_50_withQ", "Q_only_nodecay", "Combined_50_withQ_nodecay"),
  f    = c(0, 0.5, 0.5, 0.3, 0.5, 0.7, 0.5, 0.5, 0.5, 0.5),
  kd   = c(FALSE, TRUE,  FALSE, TRUE,  TRUE,  TRUE,  FALSE, TRUE, FALSE, TRUE),
  dk   = c(FALSE, FALSE, TRUE,  TRUE,  TRUE,  TRUE,  FALSE, TRUE, FALSE, TRUE),
  q    = c(FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE,  TRUE, TRUE,  TRUE),
  qdecay = c(TRUE, TRUE, TRUE,  TRUE,  TRUE,  TRUE,  TRUE,  TRUE, FALSE, FALSE))
TERMS <- c("(Intercept)", "z_SST", "I(z_SST^2)", "z_Salinity", "z_sigk", "z_log_dist", "z_log_discharge")

# World grid as PART 7 uses it (depth-filtered), restricted to the coast
load_grid <- function(run) {
  g  <- readRDS(file.path(run, "rds", "sc_results.rds"))$Baseline
  ct <- readRDS(file.path(run, "rds", "coast_thresh.rds"))
  g  <- g[g$dist_km_baseline <= ct, c("lon", "lat", "SST", "Salinity", "Kd490", "dist_km", "discharge_cms")]
  g  <- g[stats::complete.cases(g), ]
  attr(g, "coast_thresh") <- ct
  g
}
scen_grid <- function(g, s) {
  decay <- exp(-g$dist_km / L_PLUME)
  if (s$kd) g$Kd490   <- pmax(g$Kd490 * (1 - s$f * decay), 1e-4)
  if (s$q)  g$discharge_cms <- g$discharge_cms * (1 - s$f * (if (s$qdecay) decay else 1))
  if (s$dk) g$dist_km <- g$dist_km * (1 + s$f * decay)   # after q: decay uses the true distance
  g
}
# design matrix in TERMS order, with this draw's σk model and standardisation
design <- function(g, P) {
  g$log_dist      <- log10(g$dist_km + 1)
  g$log_discharge <- log10(pmax(g$discharge_cms, 0) + 1)     # as blue_carbon_full.R
  g$sigk          <- log(pmax(g$Kd490, 1e-6)) - as.numeric(predict(P$sigk_model, newdata = g))
  g <- P$z(g)
  cbind(1, g$z_SST, g$z_SST^2, g$z_Salinity, g$z_sigk, g$z_log_dist, g$z_log_discharge)
}
scen_designs <- function(g, P) {
  X <- lapply(seq_len(nrow(SCEN)), function(i) design(scen_grid(g, SCEN[i, ]), P))
  names(X) <- SCEN$name
  X
}

# ── variable importance: how much of the explained deviance each variable carries
# D² = 1 − deviance / null deviance (weighted, as fitted). Every subset of the
# five variables is fitted (SST = linear + quadratic term together); the
# Shapley value of a variable is its gain in D² averaged over all orders of
# entry, so the five values add up to the full model's D² and variance shared
# between correlated variables is split fairly. "unique" = loss in D² when the
# variable alone is dropped from the full model. "local" = the same Shapley
# split of the gain over the SST-only model, among the four local variables.
IMP_GROUPS <- list(SST = c("z_SST", "I(z_SST^2)"), Salinity = "z_Salinity", sigk = "z_sigk",
                   log_dist = "z_log_dist", log_discharge = "z_log_discharge")
d2_subsets <- function(df) {
  k <- length(IMP_GROUPS); dev0 <- deviance(fit(df, presence ~ 1))
  S <- expand.grid(rep(list(c(FALSE, TRUE)), k)); names(S) <- names(IMP_GROUPS)
  S$d2 <- apply(S[, names(IMP_GROUPS)], 1, function(on) {
    if (!any(on)) return(0)
    f <- as.formula(paste("presence ~", paste(unlist(IMP_GROUPS[on]), collapse = " + ")))
    1 - deviance(fit(df, f)) / dev0
  })
  S
}
shapley_of <- function(S, vars = names(IMP_GROUPS), base = character(0)) {
  # Shapley split of D²(all) − D²(base) among `vars`; base variables always in
  key <- function(on) paste(as.integer(on), collapse = "")
  tab <- setNames(S$d2, apply(S[, names(IMP_GROUPS)], 1, key))
  v <- function(set) { on <- names(IMP_GROUPS) %in% c(set, base); tab[[key(on)]] }
  p <- length(vars)
  sapply(vars, function(j) {
    others <- setdiff(vars, j); tot <- 0
    for (m in 0:length(others)) {
      sets <- if (m == 0) list(character(0)) else utils::combn(others, m, simplify = FALSE)
      wgt <- factorial(m) * factorial(p - m - 1) / factorial(p)
      for (st in sets) tot <- tot + wgt * (v(c(st, j)) - v(st))
    }
    tot
  })
}
