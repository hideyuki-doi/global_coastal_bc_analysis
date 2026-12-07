# =============================================================================
# R/09_onestage_figs.R — figures for the one-stage effects (R/08_onestage_glm.R)
#
#   Rscript R/09_onestage_figs.R output_bgseeds doc/reply_figs
#
#   onestage_effects.png   standardised effect of salinity, σk and distance,
#                          per ecosystem (log-odds per coastal SD, shown as an
#                          odds ratio), median and 95% over draws × bootstrap
#   onestage_curves.png    relative likelihood of occurrence along each
#                          variable on its own scale (1 = coastal median),
#                          others held fixed; band = 95% over draws × bootstrap
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(ggplot2) })
a <- commandArgs(TRUE); root <- if (length(a) >= 1) a[1] else "output_bgseeds"
out <- if (length(a) >= 2) a[2] else "doc/reply_figs"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
cf <- read.csv(file.path(root, "onestage_coef_reps.csv"))
sc <- read.csv(file.path(root, "onestage_scaling.csv"))
eco <- c(海草 = "#009E73", マングローブ = "#E69F00", コンブ = "#0072B2")
jp  <- function(x) factor(dplyr::recode(x, Seagrass = "海草", Mangrove = "マングローブ", Kelp = "コンブ"), levels = names(eco))
th  <- theme_bw(base_size = 10, base_family = "Noto Sans CJK JP") +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom")

# ── effect sizes ─────────────────────────────────────────────────────────────
lab <- c(log_dist = "河口からの距離", Salinity = "塩分", sigk = "濁りの残差 σk")
e <- cf |> dplyr::filter(term %in% names(lab)) |> dplyr::group_by(Type, term) |>
  dplyr::summarise(est = median(estimate[boot == 0]), lo = quantile(estimate, .025),
                   hi = quantile(estimate, .975), .groups = "drop") |>
  dplyr::mutate(term = factor(lab[term], levels = rev(lab)), Type = jp(Type))
br <- c(0.25, 0.5, 1, 2, 4)
p1 <- ggplot(e, aes(est, term, colour = Type)) +
  geom_vline(xintercept = 0, colour = "grey45") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.8, orientation = "y",
                position = position_dodge(width = 0.6)) +
  geom_point(size = 2.6, position = position_dodge(width = 0.6)) +
  scale_colour_manual(values = eco, name = NULL) +
  scale_x_continuous(breaks = log(br), labels = paste0("×", br),
                     sec.axis = sec_axis(~., name = "標準化係数（log オッズ / 沿岸の 1 SD）")) +
  labs(x = "1 SD 増えたときの出現しやすさ（オッズ比）", y = NULL) + th
ggsave(file.path(out, "onestage_effects.png"), p1, width = 150, height = 85, units = "mm", dpi = 250, bg = "white")

# ── response curves on the original scale ───────────────────────────────────
s0 <- sc |> dplyr::group_by(var) |> dplyr::summarise(mean = mean(mean), sd = mean(sd))
mu <- setNames(s0$mean, s0$var); sdv <- setNames(s0$sd, s0$var)
rng <- list(SST = c(0, 30), Salinity = c(25, 38), sigk = c(-1, 1), log_dist = log10(c(0.5, 500) + 1))
w <- tidyr::pivot_wider(cf, id_cols = c(seed, boot, Type), names_from = term, values_from = estimate)
curve <- function(v) {
  x  <- seq(rng[[v]][1], rng[[v]][2], length.out = 60)
  z  <- (x - mu[v]) / sdv[v]; z0 <- 0      # reference: coastal mean (z = 0)
  dplyr::bind_rows(lapply(seq_len(nrow(w)), function(i) {
    r <- w[i, ]
    lp <- switch(v,
      SST      = r$`SST (linear)` * (z - z0) + r$`SST (quadratic)` * (z^2 - z0^2),
      Salinity = r$Salinity * (z - z0), sigk = r$sigk * (z - z0), log_dist = r$log_dist * (z - z0))
    data.frame(Type = r$Type, boot = r$boot, var = v, x = x, rel = exp(lp))
  }))
}
cv <- dplyr::bind_rows(lapply(names(rng), curve)) |>
  dplyr::group_by(Type, var, x) |>
  dplyr::summarise(med = median(rel), lo = quantile(rel, .025), hi = quantile(rel, .975), .groups = "drop") |>
  dplyr::mutate(Type = jp(Type),
                x = ifelse(var == "log_dist", 10^x - 1, x),
                var = factor(dplyr::recode(var, SST = "水温（°C）", Salinity = "塩分（PSU）",
                                           sigk = "濁りの残差 σk", log_dist = "河口からの距離（km）"),
                             levels = c("水温（°C）", "塩分（PSU）", "濁りの残差 σk", "河口からの距離（km）")))
p2 <- ggplot(cv, aes(x, med, colour = Type, fill = Type)) +
  geom_hline(yintercept = 1, colour = "grey55", linewidth = 0.3) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.18, colour = NA) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~var, scales = "free_x", nrow = 1) +
  scale_colour_manual(values = eco, name = NULL) + scale_fill_manual(values = eco, name = NULL) +
  scale_y_log10(breaks = c(0.01, 0.1, 1, 10), labels = c("0.01", "0.1", "1", "10")) +
  coord_cartesian(ylim = c(0.005, 20)) +
  labs(x = NULL, y = "出現しやすさ（沿岸の平均 = 1）") + th
p2 <- p2 + ggh4x::facetted_pos_scales(x = list(NULL, NULL, NULL,
        scale_x_log10(breaks = c(1, 10, 100), labels = c("1", "10", "100"))))
ggsave(file.path(out, "onestage_curves.png"), p2, width = 175, height = 72, units = "mm", dpi = 250, bg = "white")
cat("ok\n")
