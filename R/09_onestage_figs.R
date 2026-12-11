# =============================================================================
# R/09_onestage_figs.R — figures for the one-stage effects (R/08_onestage_glm.R)
#
#   Rscript R/09_onestage_figs.R output_bgseeds output_onestage en
#   Rscript R/09_onestage_figs.R output_bgseeds doc/reply_figs  ja
#
#   onestage_effects.png   standardised effect of salinity, σk and distance,
#                          per ecosystem (log-odds per coastal SD, shown as an
#                          odds ratio), median and 95% over draws × bootstrap
#   onestage_curves.png    relative odds of occurrence along each variable on
#                          its own scale (1 = coastal mean), others held fixed;
#                          band = 95% over draws × bootstrap
# =============================================================================
a <- commandArgs(TRUE); root <- if (length(a) >= 1) a[1] else "output_bgseeds"
out  <- if (length(a) >= 2) a[2] else "doc/reply_figs"
lang <- if (length(a) >= 3) a[3] else "ja"
source("R/onestage_figlib.R"); F <- fig_setup(lang)
dir.create(out, showWarnings = FALSE, recursive = TRUE)
cf <- read.csv(file.path(root, "onestage_coef_reps.csv"), check.names = FALSE)
sc <- read.csv(file.path(root, "onestage_scaling.csv"))
save2 <- function(p, name, w, h) {
  ggsave(file.path(out, paste0(name, ".png")), p, width = w, height = h, units = "mm", dpi = 250, bg = "white")
  if (F$EN) ggsave(file.path(out, paste0(name, ".pdf")), p, width = w, height = h, units = "mm", device = cairo_pdf)
}

# ── effect sizes ─────────────────────────────────────────────────────────────
e <- cf |> dplyr::filter(term %in% names(F$var_lab)) |> dplyr::group_by(Type, term) |>
  dplyr::summarise(est = median(estimate[boot == 0]), lo = quantile(estimate, .025),
                   hi = quantile(estimate, .975), .groups = "drop") |>
  dplyr::mutate(term = factor(F$var_lab[term], levels = rev(F$var_lab)), Type = F$ty(Type))
br <- c(0.25, 0.5, 1, 2, 4)
p1 <- ggplot(e, aes(est, term, colour = Type, group = factor(Type, levels = rev(levels(Type))))) +
  geom_vline(xintercept = 0, colour = "grey45") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.8, orientation = "y",
                position = position_dodge(width = 0.6), show.legend = FALSE) +
  geom_point(size = 2.6, position = position_dodge(width = 0.6)) +
  scale_colour_manual(values = F$pal, name = NULL) +
  scale_x_continuous(breaks = log(br), labels = paste0("×", br)) +
  labs(x = F$or_x, y = NULL) + F$th
save2(p1, "onestage_effects", 150, 100)
# compact copy for the two-page reply (doc/report_part1_*): same plot, text larger relative to the panel
if (!F$EN) save2(p1 + theme(legend.box.margin = margin(-6, 0, 0, 0)), "onestage_effects_small", 120, 68)

# ── response curves on the original scale ───────────────────────────────────
s0 <- sc |> dplyr::group_by(var) |> dplyr::summarise(mean = mean(mean), sd = mean(sd))
mu <- setNames(s0$mean, s0$var); sdv <- setNames(s0$sd, s0$var)
w  <- tidyr::pivot_wider(cf, id_cols = c(seed, boot, Type), names_from = term, values_from = estimate)
cv <- curve_df(as.data.frame(w), mu, sdv) |>
  dplyr::group_by(Type, var, x) |>
  dplyr::summarise(med = median(rel), lo = quantile(rel, .025), hi = quantile(rel, .975), .groups = "drop") |>
  dplyr::mutate(Type = F$ty(Type), x = back_x(var, x),
                var = factor(F$curve_lab[var], levels = F$curve_lab))
p2 <- ggplot(cv, aes(x, med, colour = Type, fill = Type)) +
  geom_hline(yintercept = 1, colour = "grey55", linewidth = 0.3) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.18, colour = NA) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~var, scales = "free_x", nrow = 2) +
  scale_colour_manual(values = F$pal, name = NULL) + scale_fill_manual(values = F$pal, name = NULL) +
  scale_y_log10(breaks = c(0.01, 0.1, 1, 10), labels = c("0.01", "0.1", "1", "10")) +
  coord_cartesian(ylim = c(0.003, 60)) +
  labs(x = NULL, y = F$rel_y) + F$th + dist_axis()
save2(p2, "onestage_curves", 175, 125)
message("figures → ", out)
