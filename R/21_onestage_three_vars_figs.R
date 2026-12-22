# =============================================================================
# R/21_onestage_three_vars_figs.R — figure for R/20 (salinity, distance, discharge)
#
#   Rscript R/21_onestage_three_vars_figs.R output_maxent output_onestage en
#   Rscript R/21_onestage_three_vars_figs.R output_maxent doc/reply_figs  ja
#
#   onestage_three_vars(.png/_small.png)  salinity, discharge of the nearest
#       mouth and σk against distance to the mouth, over all coastal cells
#       (≤ 275 km): median and interquartile range per distance band; each
#       panel title gives the correlation with log distance
# =============================================================================
a <- commandArgs(TRUE); root <- if (length(a) >= 1) a[1] else "output_maxent"
out  <- if (length(a) >= 2) a[2] else "doc/reply_figs"
lang <- if (length(a) >= 3) a[3] else "ja"
source("R/onestage_figlib.R"); F <- fig_setup(lang)
dir.create(out, showWarnings = FALSE, recursive = TRUE)
prof <- read.csv(file.path(root, "onestage_3v_profile.csv"))
cr   <- read.csv(file.path(root, "onestage_3v_cor.csv")) |> dplyr::filter(where == "grid", v2 == "log_dist")
rr   <- setNames(cr$r, cr$v1); rr["discharge_cms"] <- rr["log_discharge"]
LAB  <- c("0–10", "10–25", "25–50", "50–100", "100–275")
ttl  <- if (F$EN) c(Salinity = "Salinity (PSU)", discharge_cms = "Discharge of the nearest mouth (m³/s)",
                    sigk = "Turbidity residual σk") else
  c(Salinity = "塩分（PSU）", discharge_cms = "最寄りの河口の流量（m³/s）", sigk = "濁りの残差 σk")
rlab <- if (F$EN) "r with log distance = %.2f" else "距離との相関 r = %.2f"
rtxt <- function(r) gsub("-", "\u2212", sprintf(rlab, r))   # true minus sign
prof <- prof |> dplyr::mutate(band = factor(band, levels = LAB),
                              panel = factor(sprintf("%s\n%s", ttl[var], rtxt(rr[var])),
                                             levels = sprintf("%s\n%s", ttl, rtxt(rr[names(ttl)]))))
xl <- if (F$EN) "Distance to the river mouth (km)" else "河口からの距離（km）"
one <- function(v) {
  d <- dplyr::filter(prof, var == v)
  g <- ggplot(d, aes(band, med)) +
    geom_errorbar(aes(ymin = q25, ymax = q75), width = 0, linewidth = 0.7) +
    geom_point(size = 2) + facet_wrap(~panel) + labs(x = NULL, y = NULL) + F$th +
    theme(strip.text = element_text(face = "plain", size = 9),
          axis.text.x = element_text(size = 8, angle = 35, hjust = 1))
  if (v == "discharge_cms") g <- g + scale_y_log10(labels = function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE))
  g
}
suppressPackageStartupMessages(library(patchwork))
p <- (one("Salinity") | one("discharge_cms") | one("sigk")) +
  plot_annotation(caption = xl, theme = theme(plot.caption = element_text(hjust = 0.5, size = 10,
                                                family = F$th$text$family)))
ggsave(file.path(out, "onestage_three_vars.png"), p, width = 185, height = 62, units = "mm", dpi = 250, bg = "white")
if (F$EN) ggsave(file.path(out, "onestage_three_vars.pdf"), p, width = 185, height = 62, units = "mm", device = cairo_pdf)
if (!F$EN) ggsave(file.path(out, "onestage_three_vars_small.png"), p, width = 160, height = 60, units = "mm", dpi = 250, bg = "white")
message("figures → ", out)
