# =============================================================================
# R/25_salinity_other_models.R — other ways to predict salinity from the rivers
#
#   OMP_NUM_THREADS=1 BC_CORES=8 Rscript R/25_salinity_other_models.R output_maxent doc/reply_figs ja
#   (second and third argument: folder and language of the figure)
#
# Follows R/24 (S = b0 + b1 B + b2 log D). Question (user, 2026-12-23): would
# another model do better, e.g. D itself in place of log D? Compared here:
#   1 form of D       D, log10(D+1), 1/(D+1), exp(-D/50 km), with B = discharge Q
#                     or catchment area A
#   2 plume product   S = b0 - b1 Q^beta exp(-D/L), beta and L by grid search
#   3 free shape      GAM te(log Q, log D); random forest on Q, A, D
#   4 all rivers      sum over every mouth of Q exp(-d/L) (great-circle d), L by
#                     grid search, instead of the nearest mouth only
#   5 sea region      smooth surface over the sphere, alone and with Q + D
# R² and RMSE (PSU) in sample and in 10-fold cross-validation: whole 10° blocks
# left out (cv = "block": can the model predict a new region?) or random points
# (cv = "random": for the regional surface, which needs neighbours). Grid
# searches are repeated inside every training fold. Coastal background, ten
# draws; medians reported. Outputs: <root>/onestage_sal_models.csv; figure
# onestage_sal_models.png (observed against fitted for four of the models)
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(mgcv) })
a <- commandArgs(TRUE); root <- if (length(a) >= 1) a[1] else "output_maxent"
CORES <- as.integer(Sys.getenv("BC_CORES", "8"))
out_dir <- if (length(a) >= 2) a[2] else "doc/reply_figs"; lang <- if (length(a) >= 3) a[3] else "ja"
source("R/onestage_lib.R"); source("R/onestage_figlib.R"); runs <- list_draws(root); stopifnot(length(runs) == 10)

# river mouths as the pipeline (blue_carbon_full.R): sea outlets, ORD_FLOW <= 5
mf <- file.path(root, "river_mouths.rds")
if (!file.exists(mf)) {
  shp <- "HydroRIVERS_v10_shp/HydroRIVERS_v10_shp/HydroRIVERS_v10.shp"
  o <- sf::st_read(shp, quiet = TRUE, query = "SELECT DIS_AV_CMS, UPLAND_SKM FROM HydroRIVERS_v10 WHERE NEXT_DOWN = 0 AND ENDORHEIC = 0 AND ORD_FLOW <= 5")
  xy <- do.call(rbind, lapply(sf::st_geometry(o), function(g) { m <- sf::st_coordinates(g); m[nrow(m), 1:2] }))
  saveRDS(data.frame(lon = xy[, 1], lat = xy[, 2], Q = o$DIS_AV_CMS, A = o$UPLAND_SKM), mf)
}
M <- readRDS(mf); message("river mouths: ", nrow(M), ", Q ", paste(signif(range(M$Q), 3), collapse = " to "))
gc_km <- function(lon1, lat1, lon2, lat2) {               # points x mouths
  r <- pi / 180; s1 <- sin(lat1 * r); c1 <- cos(lat1 * r); s2 <- sin(lat2 * r); c2 <- cos(lat2 * r)
  6371 * acos(pmin(pmax(outer(s1, s2) + outer(c1, c2) * cos(outer(lon1 * r, lon2 * r, "-")), -1), 1))
}
LS <- c(10, 25, 50, 100, 200, 400, 800); BE <- c(0.1, 0.25, 0.5, 0.75, 1)
lm1 <- function(x, y) { m <- lm.fit(cbind(1, x), y); m$coefficients[is.na(m$coefficients)] <- 0; m$coefficients }
best <- function(cols) list(                              # one-column model, column chosen by training SSE
  fit = function(tr) { b <- lapply(cols, function(v) lm1(tr[[v]], tr$S)); e <- mapply(function(b, v) sum((tr$S - b[1] - b[2] * tr[[v]])^2), b, cols)
                       list(v = cols[which.min(e)], b = b[[which.min(e)]]) },
  pred = function(m, d) m$b[1] + m$b[2] * d[[m$v]], sel = function(m) m$v)
f_lm <- function(f) list(fit = function(tr) lm(as.formula(f), tr), pred = function(m, d) as.numeric(predict(m, d)))
f_gam <- function(f) list(fit = function(tr) gam(as.formula(f), data = tr, method = "REML"), pred = function(m, d) as.numeric(predict(m, d)))
f_rf <- list(fit = function(tr) ranger::ranger(S ~ Q + A + D, tr, num.trees = 500, min.node.size = 10, num.threads = 1, seed = 1),
             pred = function(m, d) predict(m, d, num.threads = 1)$predictions)
pcol <- as.vector(outer(BE, LS, function(b, l) paste0("P_", b, "_", l))); ccol <- c(paste0("C_", LS), paste0("lC_", LS))
MOD <- list(
  `Q + logD` = f_lm("S ~ Q + logD"), `Q + D` = f_lm("S ~ Q + D"), `Q + 1/(D+1)` = f_lm("S ~ Q + iD"), `Q + exp(-D/50)` = f_lm("S ~ Q + eD"),
  `A + logD` = f_lm("S ~ A + logD"), `A + D` = f_lm("S ~ A + D"), `A + 1/(D+1)` = f_lm("S ~ A + iD"), `A + exp(-D/50)` = f_lm("S ~ A + eD"),
  `logQ + D` = f_lm("S ~ logQ + D"), `Q * D` = f_lm("S ~ Q * D"), `logS: Q + D` = list(fit = function(tr) lm(log(S) ~ Q + D, tr), pred = function(m, d) exp(as.numeric(predict(m, d)))),
  `plume Q^b exp(-D/L)` = best(pcol), `GAM te(logQ, logD)` = f_gam("S ~ te(logQ, logD, k = 5)"), `random forest Q, A, D` = f_rf,
  `all rivers` = best(ccol))
REG <- list(
  `region` = f_gam("S ~ s(lat, lon, bs = 'sos', k = 150)"), `region + Q + logD` = f_gam("S ~ s(lat, lon, bs = 'sos', k = 150) + Q + logD"),
  `region + Q + D` = f_gam("S ~ s(lat, lon, bs = 'sos', k = 150) + Q + D"), `Q + logD` = MOD[["Q + logD"]], `Q + D` = MOD[["Q + D"]])
r2 <- function(y, p, p0 = mean(y)) 1 - sum((y - p)^2) / sum((y - p0)^2); rm_ <- function(e) sqrt(mean(e^2))

SHOW <- c("block Q + D", "block GAM te(logQ, logD)", "block all rivers", "random region")       # panels of the figure
res <- parallel::mclapply(runs, function(d) {
  x <- prep(d)$bg; x <- x[is.finite(x$upstream_km2), ]; sd <- as.integer(sub(".*_s", "", basename(d)))
  x <- transmute(x, lon, lat, S = Salinity, Q = discharge_cms, A = upstream_km2, D = dist_km, logQ = log10(Q + 1), logD = log10(D + 1),
                 iD = 1 / (D + 1), eD = exp(-D / 50))
  for (l in LS) for (b in BE) x[[paste0("P_", b, "_", l)]] <- x$Q^b * exp(-x$D / l)
  dm <- gc_km(x$lon, x$lat, M$lon, M$lat)
  for (l in LS) { s <- as.numeric(exp(-dm / l) %*% M$Q); x[[paste0("C_", l)]] <- s; x[[paste0("lC_", l)]] <- log10(s + 1) }
  set.seed(1); bl <- paste(floor(x$lon / 10), floor(x$lat / 10)); u <- unique(bl)
  fold <- list(block = setNames(sample(rep_len(1:10, length(u))), u)[bl], random = sample(rep_len(1:10, nrow(x))))
  out <- list(); pts <- list()
  for (cv in names(fold)) for (nm in names(L <- if (cv == "block") MOD else REG)) {
    k <- L[[nm]]; m <- k$fit(x); p <- k$pred(m, x); pc <- p0 <- numeric(nrow(x)); fo <- fold[[cv]]
    for (i in 1:10) { te <- fo == i; tr <- x[!te, ]; pc[te] <- k$pred(k$fit(tr), x[te, ]); p0[te] <- mean(tr$S) }
    if (sd == 42 && paste(cv, nm) %in% SHOW) pts[[nm]] <- data.frame(model = nm, obs = x$S, fit = p)
    out[[length(out) + 1]] <- data.frame(seed = sd, cv, model = nm, n = nrow(x), r2 = r2(x$S, p), rmse = rm_(x$S - p),
      r2_cv = r2(x$S, pc, p0), rmse_cv = rm_(x$S - pc), rmse_mean = rm_(x$S - p0), pick = if (is.null(k$sel)) NA else k$sel(m))
  }
  list(out = bind_rows(out), pts = bind_rows(pts))
}, mc.cores = CORES)
bad <- vapply(res, inherits, logical(1), "try-error"); if (any(bad)) stop(res[[which(bad)[1]]])
pts <- bind_rows(lapply(res, `[[`, "pts")); res <- bind_rows(lapply(res, `[[`, "out")); stopifnot(all(table(res$cv, res$model) %in% c(0, 10)))
write.csv(res, file.path(root, "onestage_sal_models.csv"), row.names = FALSE)
options(width = 170)
print(as.data.frame(res |> mutate(model = factor(model, unique(model))) |> group_by(cv, model) |>
  summarise(draws = n(), across(c(r2, rmse, r2_cv, rmse_cv, rmse_mean), ~ round(median(.x), 3)), r2_max = round(max(r2), 3),
            pick = paste(names(sort(-table(pick)))[1:2], collapse = " / "), .groups = "drop")), row.names = FALSE)

# ── figure: observed against fitted, seed-42 draw; R² and RMSE = medians over the draws ──
F <- fig_setup(lang)
lab <- if (F$EN) c("Discharge + D\n(D not logged)", "Smooth curves\n(GAM)", "All rivers\nsummed", "Latitude and\nlongitude only") else
  c("流量 + D\n（対数なし）", "曲線\n（GAM）", "近くの川を\n合算", "緯度・経度\nだけ")
names(lab) <- sub("^(block|random) ", "", SHOW); stopifnot(setequal(unique(pts$model), names(lab)))
tx <- res |> filter(paste(cv, model) %in% SHOW) |> group_by(model) |> summarise(n = n(), r2 = median(r2), rmse = median(rmse)) |>
  mutate(t = sprintf("R² = %.2f\nRMSE = %.1f PSU", r2, rmse)); stopifnot(all(tx$n == 10))
fm <- function(d) mutate(d, model = factor(lab[model], lab))
g <- ggplot(fm(pts), aes(fit, obs)) + geom_abline(linetype = 2, linewidth = 0.4, colour = "grey40") +
  geom_point(size = 0.7, alpha = 0.45, stroke = 0) +
  geom_text(data = fm(tx), aes(x = 0, y = 41, label = t), hjust = 0, vjust = 1, size = 2.8, lineheight = 1, family = F$th$text$family) +
  facet_wrap(~ model, nrow = 1) + coord_equal(xlim = c(-1.5, 42), ylim = c(-1.5, 42), expand = FALSE) +
  scale_x_continuous(breaks = seq(0, 40, 10)) + scale_y_continuous(breaks = seq(0, 40, 10)) +
  labs(x = if (F$EN) "Fitted salinity (PSU)" else "塩分の推定値（PSU）", y = if (F$EN) "Observed salinity (PSU)" else "実際の塩分（PSU）") +
  F$th + theme(strip.text = element_text(face = "plain", lineheight = 1), panel.spacing = grid::unit(2.5, "mm"), plot.margin = margin(1, 2, 1, 5), axis.title = element_text(size = 9))
ggsave(file.path(out_dir, "onestage_sal_models.png"), g, width = 164, height = 59, units = "mm", dpi = 250, bg = "white")
message("outside the plotted range: ", sum(pts$fit < -1.5 | pts$fit > 42))
