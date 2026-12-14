# =============================================================================
# R/11_onestage_scenario_figs.R — figures for the one-stage main analysis
#
#   Rscript R/11_onestage_scenario_figs.R output_bgseeds output_onestage en
#   Rscript R/11_onestage_scenario_figs.R output_bgseeds doc/reply_figs  ja
#
#   onestage_scenarios.png  (a) % change in mean coastal suitability against
#                           flow reduction (the two pathways of v5); (b) the
#                           pathways at 50%, plus the discharge pathway added
#                           as a sensitivity check
#   onestage_map.png        baseline suitability, one-stage model
# (No map of the change: it sits in a thin band near river mouths and does not
#  show at global scale; onestage_maps.rds holds it per cell.)
# Inputs come from R/10_onestage_scenarios.R.
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(patchwork) })
a <- commandArgs(TRUE)
root <- if (length(a) >= 1) a[1] else "output_bgseeds"
out  <- if (length(a) >= 2) a[2] else "output_onestage"
lang <- if (length(a) >= 3) a[3] else "en"
dir.create(out, showWarnings = FALSE, recursive = TRUE)

EN <- lang == "en"
type_lab <- if (EN) c(Seagrass = "Seagrass", Mangrove = "Mangrove", Kelp = "Kelp") else
  c(Seagrass = "海草", Mangrove = "マングローブ", Kelp = "コンブ")
pal <- setNames(c("#009E73", "#E69F00", "#0072B2"), type_lab)
ty  <- function(x) factor(type_lab[x], levels = type_lab)
fam <- if (EN) "" else "Noto Sans CJK JP"
th  <- theme_bw(base_size = 10, base_family = fam) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        strip.background = element_rect(fill = "grey92", colour = NA),
        strip.text = element_text(face = "bold"))
L <- if (EN) list(
  x_grad = "River flow reduction by dams (%)", y_pct = "Change in mean coastal suitability (%)",
  path = c(Kd490_only = "Clearer water only\n(σk pathway)", Dist_only = "Weaker river link only\n(distance pathway)",
           Combined_50 = "Both",
           Combined_50_withQ = "Both + lower discharge\n(sensitivity)"),
  t_a = "a  Regulation intensity", t_b = "b  Pathways at 50% reduction",
  suit = "Suitability") else list(
  x_grad = "ダムによる河川流量の減少（%）", y_pct = "沿岸の平均好適度の変化（%）",
  path = c(Kd490_only = "水が澄むだけ\n（σk の経路）", Dist_only = "河川とのつながりが\n弱まるだけ（距離の経路）",
           Combined_50 = "両方",
           Combined_50_withQ = "両方＋流量そのものの\n減少（感度分析）"),
  t_a = "a  流量の減少と好適度", t_b = "b  50% 減少時の経路の内訳",
  suit = "好適度")

reps <- read.csv(file.path(root, "onestage_scen_reps.csv"))
band <- function(r) r |> dplyr::group_by(Type, scenario) |>
  dplyr::summarise(pct = median(pct_chg[boot == 0]), lo = quantile(pct_chg, .025),
                   hi = quantile(pct_chg, .975), .groups = "drop")

# ── (a) gradient ─────────────────────────────────────────────────────────────
grad_x <- c(Baseline = 0, Combined_30 = 30, Combined_50 = 50, Combined_70 = 70)
g <- band(dplyr::filter(reps, scenario %in% names(grad_x))) |>
  dplyr::mutate(x = grad_x[scenario], Type = ty(Type))
dg <- position_dodge(width = 4)
pa <- ggplot(g, aes(x, pct, colour = Type)) +
  geom_hline(yintercept = 0, colour = "grey55", linetype = "dashed") +
  geom_line(linewidth = 0.9, position = dg, show.legend = FALSE) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.7, position = dg, show.legend = FALSE) +
  geom_point(size = 2.4, position = dg) +
  scale_colour_manual(values = pal, name = NULL) +
  scale_x_continuous(breaks = c(0, 30, 50, 70)) +
  labs(x = L$x_grad, y = L$y_pct, title = L$t_a) + th

# ── (b) pathways at 50% ──────────────────────────────────────────────────────
pw <- band(dplyr::filter(reps, scenario %in% names(L$path))) |>
  dplyr::mutate(path = factor(L$path[scenario], levels = rev(L$path)), Type = ty(Type))
pb <- ggplot(pw, aes(pct, path, colour = Type, group = factor(Type, levels = rev(levels(Type))))) +
  geom_vline(xintercept = 0, colour = "grey55", linetype = "dashed") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.8, orientation = "y",
                position = position_dodge(width = 0.6), show.legend = FALSE) +
  geom_point(size = 2.4, position = position_dodge(width = 0.6)) +
  scale_colour_manual(values = pal, name = NULL) +
  labs(x = L$y_pct, y = NULL, title = L$t_b) + th
p <- (pa | pb) + plot_layout(widths = c(1, 1.15), guides = "collect") & theme(legend.position = "bottom")
ggsave(file.path(out, "onestage_scenarios.png"), p, width = 185, height = 100, units = "mm", dpi = 250, bg = "white")
if (EN) ggsave(file.path(out, "onestage_scenarios.pdf"), p, width = 185, height = 100, units = "mm", device = cairo_pdf)
# compact copy for the two-page reply (doc/report_part3_*): same plot, text larger relative to the panels
if (!EN) ggsave(file.path(out, "onestage_scenarios_small.png"), p & theme(legend.box.margin = margin(-6, 0, 0, 0)),
                width = 160, height = 80, units = "mm", dpi = 250, bg = "white")

# ── maps ─────────────────────────────────────────────────────────────────────
maps  <- readRDS(file.path(root, "onestage_maps.rds")) |> dplyr::mutate(Type = ty(as.character(Type)))
world <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")
map_base <- function(d, fill_var) ggplot() +
  geom_sf(data = world, fill = "grey85", colour = "white", linewidth = 0.1) +
  geom_tile(data = d, aes(lon, lat, fill = .data[[fill_var]])) +
  geom_sf(data = world, fill = NA, colour = "white", linewidth = 0.1) +
  facet_wrap(~Type, ncol = 1) + coord_sf(ylim = c(-65, 75), expand = FALSE) +
  th + theme(axis.title = element_blank(), axis.text = element_text(size = 7), legend.position = "right")
m1 <- map_base(maps, "base") +
  scale_fill_viridis_c(option = "mako", direction = -1, name = L$suit, limits = c(0, 1),
                       labels = scales::label_percent())
ggsave(file.path(out, "onestage_map.png"), m1, width = 130, height = 128, units = "mm", dpi = 250, bg = "white")
if (EN) ggsave(file.path(out, "onestage_map.pdf"), m1, width = 130, height = 128, units = "mm", device = cairo_pdf)
# compact 2 x 2 version for the short report (legend in the empty fourth slot)
if (!EN) {
  m2 <- m1 + facet_wrap(~Type, ncol = 2) +
    theme(legend.position = "inside", legend.position.inside = c(0.75, 0.25),
          legend.direction = "horizontal", legend.key.width = unit(10, "mm"),
          legend.title.position = "top", strip.text = element_text(size = 9))
  ggsave(file.path(out, "onestage_map_small.png"), m2, width = 160, height = 82, units = "mm", dpi = 250, bg = "white")
}
message("figures → ", out)
