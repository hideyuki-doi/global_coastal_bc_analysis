# =============================================================================
# R/23_onestage_pairs_area_figs.R — pair plot of the predictors (R/20) and the
# catchment-area sensitivity figure (R/22)
#
#   Rscript R/23_onestage_pairs_area_figs.R output_maxent output_onestage en
#   Rscript R/23_onestage_pairs_area_figs.R output_maxent doc/reply_figs  ja
#
#   onestage_pairs      the five predictors on the coastal background. Below the
#                       diagonal: the background points of one draw (seed 42)
#                       with the least-squares line; diagonal: histograms; above:
#                       Pearson r, median over the ten draws (onestage_3v_cor.csv),
#                       cell tint = strength; the three variables in question bold
#   onestage_area_sens  river discharge (main) against catchment area
#                       (sensitivity): effects per SD, importance beyond SST and
#                       regulation scenarios; median of the full-data fits and
#                       95% over draws × bootstrap
# =============================================================================
a <- commandArgs(TRUE); root <- if (length(a) >= 1) a[1] else "output_maxent"
out  <- if (length(a) >= 2) a[2] else "doc/reply_figs"
lang <- if (length(a) >= 3) a[3] else "ja"
source("R/onestage_lib.R"); source("R/onestage_figlib.R"); F <- fig_setup(lang)
suppressPackageStartupMessages(library(patchwork))
dir.create(out, showWarnings = FALSE, recursive = TRUE)
FAM <- F$th$text$family; MINUS <- "\u2212"
save2 <- function(p, name, w, h) {
  ggsave(file.path(out, paste0(name, ".png")), p, width = w, height = h, units = "mm", dpi = 250, bg = "white")
  if (F$EN) ggsave(file.path(out, paste0(name, ".pdf")), p, width = w, height = h, units = "mm", device = cairo_pdf)
}

# ── pair plot ────────────────────────────────────────────────────────────────
PV  <- c("Salinity", "log_dist", "log_discharge", "sigk", "SST")      # the three in question first
KEY <- PV[1:3]
X   <- prep(file.path(root, "struct_s42"))$bg[, PV]
r10 <- read.csv(file.path(root, "onestage_3v_cor.csv")) |> dplyr::filter(where == "background") |>
  dplyr::group_by(v1, v2) |> dplyr::summarise(r = median(r), n = dplyr::n(), .groups = "drop")
stopifnot(all(r10$n == 10))
# the points must be the ones behind the seed-42 correlations
c42 <- read.csv(file.path(root, "onestage_3v_cor.csv")) |> dplyr::filter(where == "background", seed == 42)
for (i in PV) for (j in PV) stopifnot(abs(cor(X[[i]], X[[j]]) - c42$r[c42$v1 == i & c42$v2 == j]) < 0.01)
lab <- if (F$EN) c(Salinity = "Salinity\n(PSU)", log_dist = "Distance to\nmouth (km)", log_discharge = "Discharge\n(m³/s)",
                   sigk = "Turbidity\nresidual σk", SST = "SST\n(°C)") else
  c(Salinity = "塩分\n（PSU）", log_dist = "河口からの\n距離（km）", log_discharge = "河川流量\n（m³/s）",
    sigk = "濁りの残差\nσk", SST = "水温\n（°C）")
tick <- c(10, 100, 1000)
RNG  <- lapply(X, range)
ax <- function(v, f) if (v %in% LOG_VARS) f(breaks = log10(tick + 1), labels = tick) else
  f(n.breaks = 4, labels = function(x) gsub("-", MINUS, x))
bare <- theme(panel.grid = element_blank(), axis.title = element_blank(), plot.margin = margin(1, 1, 1, 1),
              axis.text = element_text(size = 7), plot.title = element_text(size = 9, hjust = 0.5, lineheight = 0.95))
cell <- function(i, j) {                                               # row i, column j
  vx <- PV[j]; vy <- PV[i]; both <- all(c(vx, vy) %in% KEY)
  if (i == j) {
    g <- ggplot(data.frame(x = X[[vx]]), aes(x)) + geom_histogram(bins = 24, fill = "grey55", colour = "white", linewidth = 0.1) +
      ax(vx, scale_x_continuous) + scale_y_continuous(expand = expansion(mult = c(0, 0.08))) + coord_cartesian(xlim = RNG[[vx]])
  } else if (i > j) {
    g <- ggplot(data.frame(x = X[[vx]], y = X[[vy]]), aes(x, y)) + geom_point(size = 0.55, alpha = 0.35, stroke = 0) +
      geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "#D55E00", linewidth = 0.9) +
      ax(vx, scale_x_continuous) + ax(vy, scale_y_continuous) + coord_cartesian(xlim = RNG[[vx]], ylim = RNG[[vy]])
  } else {
    r <- r10$r[r10$v1 == vx & r10$v2 == vy]
    g <- ggplot(data.frame(r = r), aes(0, 0)) + geom_tile(aes(fill = r), width = 2, height = 2) +
      annotate("text", 0, 0, label = gsub("-", MINUS, sprintf("%.2f", r)), family = FAM, size = if (both) 5 else 4.2,
               fontface = if (both) "bold" else "plain") +
      scale_fill_gradient2(low = "#5e9ccf", mid = "white", high = "#e58a5c", limits = c(-1, 1), guide = "none") +
      coord_cartesian(xlim = c(-1, 1), ylim = c(-1, 1), expand = FALSE)
  }
  g <- g + F$th + bare
  if (i < length(PV) || i < j) g <- g + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  if (j > 1 || i <= j) g <- g + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
  if (i == 1) g <- g + labs(title = lab[[vx]]) + theme(plot.title = element_text(face = if (vx %in% KEY) "bold" else "plain"))
  if (j == 1) g <- g + labs(y = lab[[vy]]) +
    theme(axis.title.y = element_text(size = 9, angle = 0, vjust = 0.5, lineheight = 0.95, face = if (vy %in% KEY) "bold" else "plain"))
  g
}
n <- length(PV)
pp <- wrap_plots(lapply(seq_len(n * n), function(k) cell((k - 1) %/% n + 1, (k - 1) %% n + 1)), ncol = n)
save2(pp, "onestage_pairs", 165, 118)

# ── sensitivity: catchment area in place of discharge ────────────────────────
rd  <- function(f) read.csv(file.path(root, f))
sm  <- function(d) d |> dplyr::group_by(model, Type, y) |>
  dplyr::summarise(est = median(v[boot == 0]), lo = quantile(v, .025), hi = quantile(v, .975), n = dplyr::n(), .groups = "drop")
co  <- rd("onestage_area_coef.csv") |> dplyr::filter(!grepl("SST", term)) |>
  dplyr::transmute(model, Type, boot, y = sub("^z_", "", term), v = exp(estimate)) |> sm()
# discharge importance: all 210 fits are in onestage_imp_reps.csv (R/16); R/22 holds its 10 full-data fits only
im  <- dplyr::bind_rows(dplyr::filter(rd("onestage_area_imp.csv"), model == "area"),
                        rd("onestage_imp_reps.csv") |> dplyr::filter(is.na(species)) |> dplyr::mutate(model = "discharge")) |>
  dplyr::filter(var != "SST") |>
  dplyr::transmute(model, Type, boot, y = var, v = 100 * local / (d2_full - d2_sst)) |> sm()
sc  <- rd("onestage_area_scen.csv") |> dplyr::filter(grepl("^Combined", scenario)) |>
  dplyr::transmute(model, Type, boot, y = sub("Combined_", "", scenario), v = pct) |> sm()
stopifnot(all(c(co$n, im$n, sc$n) == 210))
mod <- if (F$EN) c(discharge = "River discharge (main model)", area = "Catchment area (sensitivity)") else
  c(discharge = "流量（本解析）", area = "流域面積（感度分析）")
yv  <- if (F$EN) c(log_dist = "Distance", Salinity = "Salinity", sigk = "σk", log_discharge = "River size") else
  c(log_dist = "河口からの距離", Salinity = "塩分", sigk = "濁りの残差 σk", log_discharge = "川の大きさ")
ys  <- setNames(if (F$EN) paste0(MINUS, c(30, 50, 70), "%") else paste0(c(30, 50, 70), "%減"), c(30, 50, 70))
tt  <- if (F$EN) c("a  Effect per SD (×)", "b  Importance (%)", "c  Change in suitability (%)") else
  c("a  効果（倍率）", "b  重要度（%）", "c  規制時の好適度の変化（%）")
pan <- function(d, yl, title, ref = NULL) {
  d <- dplyr::mutate(d, y = factor(yl[y], levels = rev(yl)), Type = F$ty(Type), model = factor(mod[model], levels = rev(mod)))
  g <- ggplot(d, aes(est, y, colour = model, shape = model, group = model))
  if (!is.null(ref)) g <- g + geom_vline(xintercept = ref, linewidth = 0.4, linetype = 2, colour = "grey40")
  g + geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.7, orientation = "y",
                    position = position_dodge(width = 0.6), show.legend = FALSE) +
    geom_point(size = 2, position = position_dodge(width = 0.6), fill = "white", stroke = 0.8) +
    facet_grid(Type ~ .) + scale_colour_manual(values = setNames(c("black", "#D55E00"), mod), breaks = unname(mod), name = NULL) +
    scale_shape_manual(values = setNames(c(16, 21), mod), breaks = unname(mod), name = NULL) +
    labs(x = NULL, y = NULL, title = title) + F$th +
    theme(plot.title = element_text(size = 10, face = "bold"), plot.title.position = "plot", panel.grid.major.y = element_blank())
}
nostrip <- theme(strip.text.y = element_blank(), strip.background = element_blank())
pa <- pan(co, yv, tt[1], 1) + scale_x_log10(breaks = c(0.7, 0.8, 1, 1.2, 1.4)) + nostrip
pb <- pan(im, yv, tt[2]) + scale_x_continuous(limits = c(-1, 100), expand = expansion(mult = c(0.03, 0.05))) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank()) + nostrip
pc <- pan(sc, ys, tt[3], 0) + scale_x_continuous(breaks = c(-10, -5, 0), labels = function(x) gsub("-", MINUS, x)) +
  theme(strip.text.y = element_text(angle = 0, size = 8.5))
ps <- (pa | pb | pc) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(-6, 0, 0, 0),
        plot.margin = margin(2, 3, 0, 2))
save2(ps, "onestage_area_sens", 170, 76)

message("effects, river size row:"); print(as.data.frame(dplyr::filter(co, y == "log_discharge")), digits = 3)
message("importance beyond SST:");  print(as.data.frame(dplyr::filter(im, y %in% c("log_dist", "log_discharge", "Salinity"))), digits = 3)
message("scenarios, 50%:");         print(as.data.frame(dplyr::filter(sc, y == "50")), digits = 3)
message("figures → ", out)
