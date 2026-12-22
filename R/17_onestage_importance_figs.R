# =============================================================================
# R/17_onestage_importance_figs.R — importance figures (R/16_onestage_importance.R)
#
#   Rscript R/17_onestage_importance_figs.R output_bgseeds output_onestage en
#   Rscript R/17_onestage_importance_figs.R output_bgseeds doc/reply_figs  ja
#
#   onestage_importance.png     (a) share of the explained deviance per variable
#                               (Shapley split of D², all five variables);
#                               (b) the four local variables' split of the gain
#                               over the SST-only model. Median and 95% over
#                               draws × bootstrap, per ecosystem. Panel b marks
#                               the direction of each effect (sign of the
#                               coefficient, R/08; in brackets when its 95%
#                               interval includes 0).
#   onestage_sp_importance.png  the local split per species (bootstrap 0, median
#                               over draws), with the ecosystem model on top
# =============================================================================
a <- commandArgs(TRUE); root <- if (length(a) >= 1) a[1] else "output_bgseeds"
out  <- if (length(a) >= 2) a[2] else "doc/reply_figs"
lang <- if (length(a) >= 3) a[3] else "ja"
source("R/onestage_figlib.R"); F <- fig_setup(lang)
suppressPackageStartupMessages(library(patchwork))
dir.create(out, showWarnings = FALSE, recursive = TRUE)
save2 <- function(p, name, w, h) {
  ggsave(file.path(out, paste0(name, ".png")), p, width = w, height = h, units = "mm", dpi = 250, bg = "white")
  if (F$EN) ggsave(file.path(out, paste0(name, ".pdf")), p, width = w, height = h, units = "mm", device = cairo_pdf)
}
ECO <- c("Seagrass", "Mangrove", "Kelp")
imp <- read.csv(file.path(root, "onestage_imp_reps.csv")) |>
  dplyr::mutate(share = 100 * shapley / d2_full, lshare = 100 * local / (d2_full - d2_sst))
eco <- dplyr::filter(imp, is.na(species))
# user 2026-12-14: axis = plain "importance"; the panel titles say what sums to 100%
L <- if (F$EN) list(xa = "Importance (%)", xb = "Importance (%)",
                    ta = "a  All five variables (sum 100%)", tb = "b  The four beyond SST (sum 100%)",
                    sp_x = "Importance among the four beyond SST (%)") else
  list(xa = "重要度（%）", xb = "重要度（%）",
       ta = "a  5つの変数（合計100%）", tb = "b  水温以外の4つ（合計100%）",
       sp_x = "水温以外の4つの中での重要度（%）")

band <- function(d, col) d |> dplyr::group_by(Type, var) |>
  dplyr::summarise(est = median(.data[[col]][boot == 0]), lo = quantile(.data[[col]], .025),
                   hi = quantile(.data[[col]], .975), .groups = "drop")
ord <- eco |> dplyr::filter(boot == 0) |> dplyr::group_by(var) |> dplyr::summarise(m = mean(share)) |>
  dplyr::arrange(m) |> dplyr::pull(var)
dot <- function(d, xlab, title, lim, sign = NULL) {
  if (!is.null(sign)) d <- dplyr::left_join(d, sign, by = c("Type", "var"))
  d <- dplyr::mutate(d, var = factor(F$imp_lab[var], levels = F$imp_lab[ord]), Type = F$ty(Type))
  g <- ggplot(d, aes(est, var, colour = Type, group = factor(Type, levels = rev(levels(Type))))) +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.8, orientation = "y",
                  position = position_dodge(width = 0.6), show.legend = FALSE) +
    geom_point(size = 2.4, position = position_dodge(width = 0.6))
  if (!is.null(sign))
    g <- g + geom_text(aes(x = hi + 1.5, label = lab), hjust = 0, size = 3.8, fontface = "bold",
                       family = F$th$text$family, position = position_dodge(width = 0.6), show.legend = FALSE)
  g + scale_colour_manual(values = F$pal, name = NULL) +
    scale_x_continuous(limits = lim, expand = expansion(mult = c(0, 0.02))) +
    labs(x = xlab, y = NULL, title = title) + F$th + theme(plot.title.position = "plot")
}
# direction of each local effect: sign of the coefficient (median of the
# full-data fits), bracketed when the 95% interval over draws × bootstrap includes 0
sgn <- read.csv(file.path(root, "onestage_coef_reps.csv")) |>
  dplyr::filter(term %in% c("Salinity", "sigk", "log_dist", "log_discharge")) |>
  dplyr::group_by(Type, var = term) |>
  dplyr::summarise(m = median(estimate[boot == 0]), lo = quantile(estimate, .025), hi = quantile(estimate, .975),
                   .groups = "drop") |>
  # a MaxEnt (lasso) coefficient can be exactly 0 in most full-data fits: shown as (0)
  dplyr::mutate(lab = ifelse(m > 0, "+", ifelse(m < 0, "\u2212", "0")),
                lab = ifelse(lo > 0 | hi < 0, lab, paste0("(", lab, ")"))) |>
  dplyr::select(Type, var, lab)
pa <- dot(band(eco, "share"), L$xa, L$ta, c(0, 80))
pb <- dot(band(dplyr::filter(eco, var != "SST"), "lshare"), L$xb, L$tb, c(0, 105), sign = sgn)
p  <- (pa | pb) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
save2(p, "onestage_importance", 185, 85)
# compact copy for the two-page reply (doc/report_part2_*): same plot, text larger relative to the panels
if (!F$EN) save2(p & theme(legend.box.margin = margin(-6, 0, 0, 0)), "onestage_importance_small", 160, 70)
# user 2026-12-16: in the short report (doc/report_onestage_*) the directions have their own
# figure, so its importance figure carries no +/−/0 marks
# (English: the manuscript figure, same choice)
pb0 <- dot(band(dplyr::filter(eco, var != "SST"), "lshare"), L$xb, L$tb, c(0, 105))
p0  <- (pa | pb0) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
if (F$EN) save2(p0, "onestage_importance_nosign", 185, 85) else
  save2(p0 & theme(legend.box.margin = margin(-6, 0, 0, 0)), "onestage_importance_nosign_small", 160, 70)

# ── species: local split, stacked ────────────────────────────────────────────
auc <- read.csv(file.path(root, "onestage_sp_auc.csv")) |> dplyr::group_by(Type, species) |>
  dplyr::summarise(n = n[1], .groups = "drop") |> dplyr::arrange(match(Type, ECO), dplyr::desc(n))
all_lab <- if (F$EN) paste0("All ", tolower(F$type_lab)) else paste0(F$type_lab, "（全体）")
names(all_lab) <- names(F$type_lab)
sp <- imp |> dplyr::filter(var != "SST", boot == 0) |>
  dplyr::mutate(who = ifelse(is.na(species), all_lab[Type], species)) |>
  dplyr::group_by(Type, who, var) |> dplyr::summarise(s = median(lshare), .groups = "drop") |>
  dplyr::group_by(Type, who) |> dplyr::mutate(s = 100 * pmax(s, 0) / sum(pmax(s, 0))) |> dplyr::ungroup()
rows <- unlist(lapply(ECO, function(tp) c(all_lab[[tp]], auc$species[auc$Type == tp])))
loc_ord <- c("log_dist", "sigk", "Salinity", "log_discharge")
vpal <- setNames(c("#264653", "#e9c46a", "#2a9d8f", "#e76f51"), F$imp_lab[loc_ord])
sp <- dplyr::mutate(sp, who = factor(who, levels = rev(rows)), Type = F$ty(Type),
                    var = factor(F$imp_lab[var], levels = rev(F$imp_lab[loc_ord])))
p2 <- ggplot(sp, aes(s, who, fill = var)) +
  geom_col(width = 0.75) +
  facet_grid(Type ~ ., scales = "free_y", space = "free_y") +
  scale_fill_manual(values = vpal, breaks = unname(F$imp_lab[loc_ord]), name = NULL) +
  scale_x_continuous(expand = c(0, 0), breaks = seq(0, 100, 25)) +
  # species in italics (plotmath: per-row faces break with free_y facets); Noto Sans has an italic face
  scale_y_discrete(labels = function(x) parse(text = ifelse(x %in% all_lab, sprintf("bold('%s')", x),
                                                            sprintf("italic('%s')", x)))) +
  labs(x = L$sp_x, y = NULL) + F$th + theme(axis.text.y = element_text(size = 8, family = "Noto Sans"))
save2(p2, "onestage_sp_importance", 160, 140)
message("figures → ", out)
