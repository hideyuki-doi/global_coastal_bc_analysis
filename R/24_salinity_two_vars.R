# =============================================================================
# R/24_salinity_two_vars.R — can river size and distance together predict salinity?
#
#   OMP_NUM_THREADS=1 Rscript R/24_salinity_two_vars.R output_maxent doc/reply_figs ja
#   (second and third argument: folder and language of the figure)
#
# Co-author (2026-12-23): salinity S, river size B (discharge or catchment area)
# and distance D may be related one-to-two rather than one-to-one:
#     S = b0 + b1 B + b2 log D      or      log S = b0 + b1 B + b2 log D
# Check observed against fitted S, R² and RMSE.
#   as proposed: B on its own scale; also log10 B (the scale used in the SDM)
#   checks:      D itself in place of log D; B or log D alone; B × log D; only points < 50 km from a mouth;
#                without the low-salinity seas (S < 20); regional level removed
#                (10° blocks); all coastal cells; 10-fold CV by 10° blocks
# RMSE is in PSU; for log S the fit is back-transformed (exp) first, and R² is
# given both on the log scale (r2) and for S itself (r2_psu, 1 − SSE/SST).
# Coastal background, ten draws; median over draws is reported.
# What salinity does follow is the sea region: each point predicted by the mean
# of the other points in its 10° block, and the Baltic as an example.
# Outputs in <root>: onestage_sal2_fit.csv, onestage_sal2_coef.csv,
# onestage_sal2_region.csv; figure onestage_sal2.png (observed against fitted)
# =============================================================================
suppressPackageStartupMessages(library(dplyr))
a <- commandArgs(TRUE); root <- if (length(a) >= 1) a[1] else "output_maxent"
out <- if (length(a) >= 2) a[2] else "doc/reply_figs"; lang <- if (length(a) >= 3) a[3] else "ja"
source("R/onestage_lib.R"); source("R/onestage_figlib.R"); runs <- list_draws(root); stopifnot(length(runs) == 10)
add <- function(x) {
  x$Q <- x$discharge_cms; x$D <- x$dist_km; x$logQ <- log10(x$Q + 1); x$logD <- log10(x$dist_km + 1); x$logS <- log(x$Salinity)
  if (!is.null(x$upstream_km2)) { x$A <- x$upstream_km2; x$logA <- log10(x$A + 1) }
  x$block <- paste(floor(x$lon / 10), floor(x$lat / 10)); x
}
# Baltic without the Kattegat, the Norwegian coast and the White Sea
baltic <- function(x) with(x, (lat > 53.5 & lat <= 56 & lon > 9.5 & lon < 23) | (lat > 56 & lat <= 60 & lon > 14 & lon < 30.5) |
                                (lat > 60 & lat < 66 & lon > 16.5 & lon < 30.5))
rmse <- function(e) sqrt(mean(e^2))
one <- function(x, rhs, resp = "Salinity", cv = TRUE) {
  f <- as.formula(paste(resp, "~", rhs)); m <- lm(f, x); s <- summary(m); S <- x$Salinity
  bt <- if (resp == "logS") exp else identity
  p <- bt(fitted(m)); r2cv <- rcv <- NA
  if (cv) {
    set.seed(1); b <- unique(x$block); fo <- setNames(sample(rep_len(1:10, length(b))), b)[x$block]; pc <- p0 <- numeric(nrow(x))
    for (k in 1:10) { tr <- fo != k; pc[!tr] <- bt(predict(lm(f, x[tr, ]), x[!tr, ])); p0[!tr] <- mean(S[tr]) }
    rcv <- rmse(S - pc); r2cv <- 1 - sum((S - pc)^2) / sum((S - p0)^2)
  }
  fs <- s$fstatistic
  data.frame(resp, rhs, n = nrow(x), r2 = s$r.squared, r2_psu = 1 - sum((S - p)^2) / sum((S - mean(S))^2), rmse = rmse(S - p),
             sd_s = rmse(S - mean(S)), rmse_cv = rcv, r2_cv = r2cv, pmin = min(p), pmax = max(p),
             p_f = unname(pf(fs[1], fs[2], fs[3], lower.tail = FALSE)))
}
RHS <- c("Q + logD", "A + logD", "logQ + logD", "logA + logD", "Q + D", "A + D", "logD", "Q", "A", "logQ", "logA", "Q * logD", "logQ * logD", "logA * logD")
fits <- list(); cf <- list(); rg <- list(); pts <- list()
for (d in runs) {
  x <- add(prep(d)$bg); x <- x[is.finite(x$logA), ]; sd <- as.integer(sub(".*_s", "", basename(d)))
  subs <- list(all = x, near50 = x[x$dist_km < 50, ], noLow = x[x$Salinity >= 20, ])
  for (w in names(subs)) for (rs in c("Salinity", "logS")) for (r in RHS)
    fits[[length(fits) + 1]] <- cbind(seed = sd, where = w, one(subs[[w]], r, rs))
  # regional level removed: deviations from the 10° block mean (blocks with >= 3 points)
  y <- x |> group_by(block) |> filter(n() >= 3) |> ungroup()
  dm <- function(v) v - ave(v, y$block)
  tot <- 1 - sum(dm(y$Salinity)^2) / sum((y$Salinity - mean(y$Salinity))^2)
  for (r in list(c("Q", "logD"), c("A", "logD"), c("logQ", "logD"), c("logA", "logD"))) {
    m <- lm(dm(y$Salinity) ~ dm(y[[r[1]]]) + dm(y[[r[2]]]) - 1)
    fits[[length(fits) + 1]] <- data.frame(seed = sd, where = "within_block", resp = "Salinity", rhs = paste(r, collapse = " + "), n = nrow(y),
      r2 = summary(m)$r.squared, rmse = rmse(resid(m)), sd_s = rmse(dm(y$Salinity)), r2_cv = NA, r2_psu = tot)   # r2_psu here = share of S explained by the block
  }
  for (rs in c("Salinity", "logS")) for (r in RHS[1:4]) {
    s <- summary(lm(as.formula(paste(rs, "~", r)), x)); k <- coef(s)
    cf[[length(cf) + 1]] <- data.frame(seed = sd, resp = rs, rhs = r, term = rownames(k), est = k[, 1], se = k[, 2], p = k[, 4])
  }
  nb <- ave(x$Salinity, x$block, FUN = length); k <- nb > 1
  loo <- (ave(x$Salinity, x$block) * nb - x$Salinity) / (nb - 1); bal <- baltic(x)
  rg[[length(rg) + 1]] <- data.frame(seed = sd, blocks = length(unique(x$block)), n_loo = sum(k),
    r2_loo = 1 - sum((x$Salinity - loo)[k]^2) / sum((x$Salinity[k] - mean(x$Salinity[k]))^2), rmse_loo = rmse((x$Salinity - loo)[k]),
    baltic_n = sum(bal), baltic_S = median(x$Salinity[bal]), baltic_fit = median(fitted(lm(Salinity ~ Q + logD, x))[bal]))
  if (sd == 42) {
    for (rs in c("Salinity", "logS")) for (b in c("Q", "A")) {
      f <- fitted(lm(as.formula(paste(rs, "~", b, "+ logD")), x))
      pts[[length(pts) + 1]] <- data.frame(resp = rs, B = b, obs = x$Salinity, fit = if (rs == "logS") exp(f) else f)
    }
    g <- add(load_grid(d))
    for (rs in c("Salinity", "logS")) for (r in c("Q + logD", "logQ + logD", "logQ * logD"))
      fits[[length(fits) + 1]] <- cbind(seed = sd, where = "grid", one(g, r, rs))
  }
}
fits <- bind_rows(fits); cf <- bind_rows(cf); rg <- bind_rows(rg); pts <- bind_rows(pts)
write.csv(rg, file.path(root, "onestage_sal2_region.csv"), row.names = FALSE)
write.csv(fits, file.path(root, "onestage_sal2_fit.csv"), row.names = FALSE)
write.csv(cf, file.path(root, "onestage_sal2_coef.csv"), row.names = FALSE)
options(width = 200)
print(as.data.frame(fits |> group_by(where, resp, rhs) |> summarise(draws = n(), n = median(n), across(c(r2, r2_psu, rmse, sd_s, rmse_cv, r2_cv, pmin, pmax), median), r2max = max(r2), .groups = "drop") |>
  mutate(across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)
print(as.data.frame(cf |> group_by(resp, rhs, term) |> summarise(est = signif(median(est), 3), p_med = signif(median(p), 2), p_max = signif(max(p), 2), .groups = "drop")), row.names = FALSE)
print(as.data.frame(cf |> filter(term != "(Intercept)") |> group_by(resp, rhs, term) |> summarise(neg = sum(est < 0), p05 = sum(p < .05), .groups = "drop")), row.names = FALSE)
print(rg, row.names = FALSE); print(sapply(rg, median))

# ── figure: observed against fitted, seed-42 draw; R² and RMSE = median over the draws ──
F <- fig_setup(lang)
lr <- if (F$EN) c(Salinity = "S = b0 + b1·B + b2·log D", logS = "log S = b0 + b1·B + b2·log D") else
  c(Salinity = "S を推定", logS = "logS を推定")
lb <- if (F$EN) c(Q = "B = river discharge", A = "B = catchment area") else c(Q = "B = 河川流量", A = "B = 流域面積")
fr <- function(d) mutate(d, resp = factor(lr[resp], lr), B = factor(lb[B], lb))
tx <- fits |> filter(where == "all", rhs %in% c("Q + logD", "A + logD")) |> group_by(resp, B = substr(rhs, 1, 1)) |>
  summarise(n = n(), r2 = median(r2), rmse = median(rmse), .groups = "drop") |>
  mutate(lab = sprintf("R² = %.2f\nRMSE = %.1f PSU", r2, rmse))
stopifnot(nrow(tx) == 4, all(tx$n == 10)); print(as.data.frame(tx))
g <- ggplot(fr(pts), aes(fit, obs)) + geom_abline(linetype = 2, linewidth = 0.4, colour = "grey40") +
  geom_point(size = 0.7, alpha = 0.45, stroke = 0) +
  geom_text(data = fr(tx), aes(x = 0, y = 41, label = lab), hjust = 0, vjust = 1, size = 2.8, lineheight = 1, family = F$th$text$family) +
  facet_wrap(~ resp + B, nrow = 1, labeller = label_wrap_gen(multi_line = TRUE)) + coord_equal(xlim = c(-1.5, 42), ylim = c(-1.5, 42), expand = FALSE) +
  scale_x_continuous(breaks = seq(0, 40, 10)) + scale_y_continuous(breaks = seq(0, 40, 10)) +
  labs(x = if (F$EN) "Fitted salinity (PSU)" else "塩分の推定値（PSU）", y = if (F$EN) "Observed salinity (PSU)" else "実際の塩分（PSU）") +
  F$th + theme(strip.text = element_text(face = "plain"), panel.spacing = grid::unit(2.5, "mm"), plot.margin = margin(1, 2, 1, 5), axis.title = element_text(size = 9))
ggsave(file.path(out, "onestage_sal2.png"), g, width = 164, height = 62, units = "mm", dpi = 250, bg = "white")
