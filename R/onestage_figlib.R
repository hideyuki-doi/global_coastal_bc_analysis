# =============================================================================
# R/onestage_figlib.R — labels, theme and response-curve helper shared by the
# one-stage figure scripts (R/09, R/13). lang = "en" (manuscript) or "ja"
# (replies to the co-author).
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(ggplot2) })

fig_setup <- function(lang = "en") {
  EN <- lang == "en"
  type_lab <- if (EN) c(Seagrass = "Seagrass", Mangrove = "Mangrove", Kelp = "Kelp") else
    c(Seagrass = "海草", Mangrove = "マングローブ", Kelp = "コンブ")
  list(
    EN = EN, type_lab = type_lab,
    pal = setNames(c("#009E73", "#E69F00", "#0072B2"), type_lab),
    ty  = function(x) factor(type_lab[as.character(x)], levels = type_lab),
    th  = theme_bw(base_size = 10, base_family = if (EN) "" else "Noto Sans CJK JP") +
      theme(panel.grid.minor = element_blank(), legend.position = "bottom",
            strip.background = element_rect(fill = "grey92", colour = NA),
            strip.text = element_text(face = "bold")),
    var_lab = if (EN) c(log_dist = "Distance to river mouth", Salinity = "Salinity", sigk = "Turbidity residual σk",
                        log_discharge = "River discharge") else
      c(log_dist = "河口からの距離", Salinity = "塩分", sigk = "濁りの残差 σk", log_discharge = "河川流量"),
    imp_lab = if (EN) c(SST = "SST", log_dist = "Distance to river mouth", sigk = "Turbidity residual σk",
                        Salinity = "Salinity", log_discharge = "River discharge") else
      c(SST = "水温", log_dist = "河口からの距離", sigk = "濁りの残差 σk", Salinity = "塩分", log_discharge = "河川流量"),
    curve_lab = if (EN) c(SST = "SST (°C)", Salinity = "Salinity (PSU)", sigk = "σk (× expected turbidity)",
                          log_dist = "Distance to mouth (km)", log_discharge = "Discharge (m³/s)") else
      c(SST = "水温（°C）", Salinity = "塩分（PSU）", sigk = "濁りの残差 σk（予想の何倍か）", log_dist = "河口からの距離（km）",
        log_discharge = "河川流量（m³/s）"),
    # exp(coefficient): change in MaxEnt relative occurrence (odds ratio in the logistic runs)
    or_x  = if (EN) "Change in relative occurrence per coastal SD (×)" else "1 SD 増えたときの出現しやすさの倍率",
    coef_x = if (EN) "Standardised coefficient (per coastal SD)" else "標準化係数（沿岸の 1 SD あたり）",
    rel_y = if (EN) "Relative occurrence (coastal mean = 1)" else "出現しやすさ（沿岸の平均 = 1）")
}

CURVE_RNG <- list(SST = c(0, 30), Salinity = c(25, 38), sigk = c(-1, 1), log_dist = log10(c(0.5, 500) + 1),
                  log_discharge = log10(c(10, 10000) + 1))
LOG_VARS <- c("log_dist", "log_discharge")          # shown back on the original scale, log axis

# Relative odds along each variable (others at the coastal mean, z = 0).
# w: one row per fit, columns "SST (linear)", "SST (quadratic)", Salinity, sigk,
# log_dist, log_discharge, plus whatever id columns (kept); mu/sdv: background mean and SD.
curve_df <- function(w, mu, sdv, rng = CURVE_RNG) {
  ids <- setdiff(names(w), c("SST (linear)", "SST (quadratic)", "Salinity", "sigk", "log_dist", "log_discharge"))
  dplyr::bind_rows(lapply(names(rng), function(v) {
    x <- seq(rng[[v]][1], rng[[v]][2], length.out = 60); z <- (x - mu[[v]]) / sdv[[v]]
    lp <- if (v == "SST") outer(w$`SST (linear)`, z) + outer(w$`SST (quadratic)`, z^2) else outer(w[[v]], z)
    out <- w[rep(seq_len(nrow(w)), each = length(x)), ids, drop = FALSE]
    out$var <- v; out$x <- rep(x, nrow(w)); out$rel <- as.vector(t(exp(lp)))
    out
  }))
}
# σk = ln(Kd490 / Kd490 expected from salinity and SST): shown as that ratio
dist_axis <- function() ggh4x::facetted_pos_scales(x = list(NULL, NULL,
  scale_x_continuous(breaks = log(c(0.5, 1, 2)), labels = c("×0.5", "×1", "×2")),
  scale_x_log10(breaks = c(1, 10, 100), labels = c("1", "10", "100")),
  scale_x_log10(breaks = c(10, 100, 1000, 10000), labels = c("10", "100", "1000", "10⁴"))))
back_x <- function(var, x) ifelse(var %in% LOG_VARS, 10^x - 1, x)
