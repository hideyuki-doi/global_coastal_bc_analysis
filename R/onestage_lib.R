# =============================================================================
# R/onestage_lib.R — shared pieces of the one-stage model
# (sourced by R/08_onestage_glm.R, R/10_onestage_scenarios.R and
#  R/12_onestage_species.R)
#
# One model per ecosystem, presences against the whole coastal background:
#     SST (linear + quadratic: the thermal niche is unimodal),
#     salinity, σk (log Kd490 not explained by salinity and SST), log10 distance,
#     log10 discharge of the nearest river mouth (added 2026-12-08, user decision).
# Predictors are standardised on the coastal background (mean 0, SD 1).
# Estimator: MaxEnt (maxnet) with exactly these features since 2026-12-14
# (user decision: back to MaxEnt, as the manuscript); the 2026-12-08–11
# logistic runs (arm::bayesglm) are BC_FIT=bayes, outputs in output_bgseeds/.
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

# Estimator. BC_FIT = "maxent" (default since 2026-12-14), "bayes" or "glm".
#
# maxent: maxnet (Phillips et al. 2017, Ecography 40:887) with the features
# fixed to the model formula — SST linear + quadratic, the other four linear —
# instead of the automatic linear/quadratic/product/hinge set, so each variable
# keeps one coefficient: the change in log relative occurrence rate (MaxEnt raw
# output) per coastal SD, the analogue of a log odds ratio. regmult 2, as the
# manuscript's MaxEnt models; presences added to the background (maxnet
# default; done here with a fast row-key match, same result). Prediction is the
# cloglog output with clamping to the training range (maxnet defaults).
# "Deviance" for the importance split: −2 × the summed log density of the
# presences (normalised over the background), against the uniform model,
# 2 n log(N_background); so D² = training gain / log N (the MaxEnt gain, scaled).
#
# bayes / glm (2026-12-08–11 runs): weighted logistic regression, background
# down-weighted to the presence total; Cauchy(0, 2.5) priors for "bayes"
# (arm::bayesglm; Gelman et al. 2008), plain maximum likelihood for "glm".
FIT_METHOD <- Sys.getenv("BC_FIT", "maxent")
MX_REGMULT <- as.numeric(Sys.getenv("BC_REGMULT", "2"))
# BC_ADDSAMPLES=0: presences not added to the background (check only; with
# ~1,200 background points the added presences are a third of it, which
# pulls the coefficients toward zero)
MX_ADDSAMPLES <- Sys.getenv("BC_ADDSAMPLES", "1") != "0"
fit <- function(df, form) {
  if (FIT_METHOD == "maxent") return(fit_maxent(df, form))
  df$w_ <- ifelse(df$presence == 1, 1, sum(df$presence == 1) / sum(df$presence == 0))
  if (FIT_METHOD == "glm")
    suppressWarnings(glm(form, data = df, family = binomial, weights = w_))
  else
    suppressWarnings(arm::bayesglm(form, data = df, family = binomial, weights = w_,
                                   prior.scale = 2.5, prior.df = 1))
}
fit_maxent <- function(df, form) {
  tl   <- attr(terms(form), "term.labels")
  vars <- all.vars(form)[-1]
  # the predictor columns maxnet would be given: the five model variables plus
  # any extra one in this formula (the same for every subset of a dataset, so
  # the background and the null model are the same across subsets)
  idc <- unique(c(intersect(paste0("z_", VARS), names(df)), vars))
  p   <- df$presence; dat <- df[, idc, drop = FALSE]
  key <- do.call(paste, c(unname(as.list(dat)), sep = "\r"))
  add <- p == 1 & !(key %in% key[p == 0])
  if (!MX_ADDSAMPLES) add[] <- FALSE
  dat <- rbind(dat, dat[add, , drop = FALSE]); p <- c(p, rep(0L, sum(add)))
  n_p <- sum(p == 1); n_b <- sum(p == 0)
  out <- list(null = TRUE, n_p = n_p, n_b = n_b, dev = 2 * n_p * log(n_b), converged = TRUE, cols = character(0))
  if (length(tl) == 0) return(structure(out, class = "bcmx"))
  f <- as.formula(paste("~", paste(tl, collapse = " + "), "- 1"))
  out$cols <- colnames(model.matrix(f, dat[1:2, , drop = FALSE]))
  # glmnet needs two or more columns: a one-feature model gets an all-zero
  # column (no penalty, coefficient stays 0, the penalty of the real feature
  # is unchanged after glmnet's rescaling of the penalty factors)
  if (length(out$cols) == 1) f <- update(f, paste("~ . + I(0 *", vars[1], ")"))
  m <- tryCatch(maxnet::maxnet(p, dat, f = f, regmult = MX_REGMULT, addsamplestobackground = FALSE),
                error = function(e) NULL)
  if (!is.null(m)) m$betas <- m$betas[names(m$betas) %in% out$cols]
  if (is.null(m)) { out$null <- FALSE; out$converged <- FALSE; out$dev <- NA_real_; return(structure(out, class = "bcmx")) }
  lp <- as.numeric(maxnet:::predict.maxnet(m, dat[p == 1, , drop = FALSE], type = "link", clamp = FALSE))
  m$null <- FALSE; m$n_p <- n_p; m$n_b <- n_b; m$dev <- -2 * sum(lp); m$converged <- TRUE; m$cols <- out$cols
  class(m) <- c("bcmx", class(m))
  m
}
coef.bcmx <- function(object, ...) {
  b <- setNames(rep(if (isTRUE(object$converged)) 0 else NA_real_, length(object$cols)), object$cols)
  if (!is.null(object$betas)) b[names(object$betas)] <- object$betas
  # intercept = alpha + entropy, so that 1 − exp(−exp(x'b)) is the cloglog output
  c(`(Intercept)` = if (is.null(object$alpha)) NA_real_ else object$alpha + object$entropy, b)
}
deviance.bcmx <- function(object, ...) object$dev
predict.bcmx <- function(object, newdata, type = "response", ...) {
  if (is.null(object$betas)) return(rep(NA_real_, nrow(newdata)))
  as.numeric(maxnet:::predict.maxnet(object, newdata, type = "cloglog"))
}
# inverse link for a design matrix × coefficients
inv_link <- if (FIT_METHOD == "maxent") function(eta) 1 - exp(-exp(eta)) else plogis
# linear predictor of a design matrix (columns named as TERMS, maybe more);
# for MaxEnt with maxnet's clamping: each variable to its range in the
# training data dd, then SST² to its training range
eta_of <- function(x, cf, dd = NULL) {
  if (FIT_METHOD == "maxent" && !is.null(dd)) {
    for (v in setdiff(colnames(x), c("(Intercept)", "I(z_SST^2)"))) {
      r <- range(dd[[v]]); x[, v] <- pmin(pmax(x[, v], r[1]), r[2])
    }
    if ("I(z_SST^2)" %in% colnames(x)) {
      r <- range(dd$z_SST^2); x[, "I(z_SST^2)"] <- pmin(pmax(x[, "z_SST"]^2, r[1]), r[2])
    }
  }
  as.numeric(x %*% cf[colnames(x)])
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
  x <- cbind(1, g$z_SST, g$z_SST^2, g$z_Salinity, g$z_sigk, g$z_log_dist, g$z_log_discharge)
  colnames(x) <- TERMS
  x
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
