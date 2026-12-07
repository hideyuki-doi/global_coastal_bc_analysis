# =============================================================================
# R/onestage_lib.R — shared pieces of the one-stage model
# (sourced by R/08_onestage_glm.R and R/10_onestage_scenarios.R)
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

fit <- function(df, form) {
  # background down-weighted to the presence total, so presences and background
  # carry equal weight whatever the ratio
  df$w_ <- ifelse(df$presence == 1, 1, sum(df$presence == 1) / sum(df$presence == 0))
  suppressWarnings(glm(form, data = df, family = binomial, weights = w_))
}

make_df <- function(P, tp, matched = FALSE) {
  pres <- P$bc[P$bc$Type == tp, ]; bg <- P$bg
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
