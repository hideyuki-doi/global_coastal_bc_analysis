# =============================================================================
# R/13_onestage_species_figs.R — species-level figures, one-stage model
#
#   Rscript R/13_onestage_species_figs.R output_bgseeds output_onestage en
#   Rscript R/13_onestage_species_figs.R output_bgseeds doc/reply_figs  ja
#
#   onestage_sp_effects.png    odds ratio per coastal SD for distance, salinity
#                              and σk, every species, with its ecosystem (replaces
#                              FigSp1 importance)
#   onestage_sp_scenarios.png  % change in mean coastal suitability against flow
#                              reduction: species (thin), species mean ± 95%
#                              (thick), ecosystem model (dashed) (replaces FigSc2b)
#   en only:
#   onestage_sp_curves.png     response curves per species (replaces FigS3 band)
#   onestage_sp_maps.png       predicted suitability per species (FigSup_SpeciesPred)
#   onestage_sp_occ.png        records per species with training AUC (FigSup_SpeciesMap)
# Inputs: R/08, R/10 and R/12 outputs in <root>.
# =============================================================================
a <- commandArgs(TRUE); root <- if (length(a) >= 1) a[1] else "output_bgseeds"
out  <- if (length(a) >= 2) a[2] else "output_onestage"
lang <- if (length(a) >= 3) a[3] else "en"
source("R/onestage_figlib.R"); F <- fig_setup(lang)
dir.create(out, showWarnings = FALSE, recursive = TRUE)
save2 <- function(p, name, w, h) {
  ggsave(file.path(out, paste0(name, ".png")), p, width = w, height = h, units = "mm", dpi = 250, bg = "white")
  if (F$EN) ggsave(file.path(out, paste0(name, ".pdf")), p, width = w, height = h, units = "mm", device = cairo_pdf)
}
ECO <- c("Seagrass", "Mangrove", "Kelp")
spc <- read.csv(file.path(root, "onestage_sp_coef_reps.csv"))
eco <- read.csv(file.path(root, "onestage_coef_reps.csv"))
auc <- read.csv(file.path(root, "onestage_sp_auc.csv")) |> dplyr::group_by(Type, species) |>
  dplyr::summarise(n = n[1], auc = median(auc), .groups = "drop") |>
  dplyr::arrange(match(Type, ECO), dplyr::desc(n))
all_lab <- if (F$EN) paste0("All ", tolower(F$type_lab)) else paste0(F$type_lab, "（全体）")
names(all_lab) <- names(F$type_lab)

# ── per-species effects ──────────────────────────────────────────────────────
summ <- function(d) d |> dplyr::filter(term %in% names(F$var_lab)) |>
  dplyr::group_by(Type, who, term) |>
  dplyr::summarise(est = median(estimate[boot == 0]), lo = quantile(estimate, .025),
                   hi = quantile(estimate, .975), .groups = "drop")
e <- dplyr::bind_rows(
  summ(dplyr::mutate(spc, who = species)) |> dplyr::mutate(level = "species"),
  summ(dplyr::mutate(eco, who = all_lab[Type])) |> dplyr::mutate(level = "ecosystem"))
rows <- unlist(lapply(ECO, function(tp) c(all_lab[[tp]], auc$species[auc$Type == tp])))
LIM <- log(c(1 / 30, 30))
e <- e |> dplyr::mutate(
  who  = factor(who, levels = rev(rows)), Type = F$ty(Type),
  term = factor(F$var_lab[term], levels = F$var_lab),
  out  = est < LIM[1] | est > LIM[2],
  est_c = pmin(pmax(est, LIM[1]), LIM[2]), lo_c = pmin(pmax(lo, LIM[1]), LIM[2]), hi_c = pmin(pmax(hi, LIM[1]), LIM[2]))
face_of <- ifelse(levels(e$who) %in% all_lab, "bold", "italic")
br <- c(1/30, 0.1, 0.3, 1, 3, 10, 30)
p1 <- ggplot(e, aes(est_c, who, colour = Type)) +
  geom_vline(xintercept = 0, colour = "grey45") +
  geom_errorbar(aes(xmin = lo_c, xmax = hi_c), width = 0, linewidth = 0.6, orientation = "y") +
  geom_point(aes(shape = level, size = level)) +
  scale_shape_manual(values = c(ecosystem = 18, species = 16), guide = "none") +
  scale_size_manual(values = c(ecosystem = 3.4, species = 1.9), guide = "none") +
  facet_wrap(~term, nrow = 1) +
  scale_colour_manual(values = F$pal, name = NULL) +
  scale_x_continuous(breaks = log(br), labels = c("1/30", "0.1", "0.3", "1", "3", "10", "30")) +
  coord_cartesian(xlim = LIM) +
  labs(x = F$or_x, y = NULL) + F$th +
  theme(axis.text.y = element_text(face = face_of, size = 8, family = "Noto Sans"))  # has an italic face
save2(p1, "onestage_sp_effects", 190, 135)

# ── per-species scenarios ────────────────────────────────────────────────────
gx <- c(Baseline = 0, Combined_30 = 30, Combined_50 = 50, Combined_70 = 70)
ss <- read.csv(file.path(root, "onestage_sp_scen_reps.csv")) |> dplyr::filter(scenario %in% names(gx))
sp_line <- ss |> dplyr::filter(boot == 0) |> dplyr::group_by(Type, species, scenario) |>
  dplyr::summarise(pct = median(pct_chg), .groups = "drop")
sp_mean <- ss |> dplyr::group_by(seed, boot, Type, scenario) |> dplyr::summarise(m = mean(pct_chg), .groups = "drop") |>
  dplyr::group_by(Type, scenario) |>
  dplyr::summarise(pct = median(m[boot == 0]), lo = quantile(m, .025), hi = quantile(m, .975), .groups = "drop")
ec <- read.csv(file.path(root, "onestage_scen_reps.csv")) |> dplyr::filter(scenario %in% names(gx), boot == 0) |>
  dplyr::group_by(Type, scenario) |> dplyr::summarise(pct = median(pct_chg), .groups = "drop")
fx <- function(d) dplyr::mutate(d, x = gx[scenario], Type = F$ty(Type))
abbr <- function(x) sub("^(\\w)\\w*\\s+", "\\1. ", x)        # Zostera marina → Z. marina
sp_end <- dplyr::filter(sp_line, scenario == "Combined_70") |>
  dplyr::mutate(lab = abbr(species),          # Laguncularia / Lumnitzera racemosa: keep the genus apart
                lab = ifelse(lab %in% lab[duplicated(lab)], sub("^(\\w{3})\\w*\\s+", "\\1. ", species), lab))
lg <- if (F$EN) c(sp = "Species", mean = "Species mean (95%)", eco = "Ecosystem model") else
  c(sp = "各種", mean = "種の平均（95%区間）", eco = "生態系単位のモデル")
p2 <- ggplot(mapping = aes(x, pct)) +
  geom_hline(yintercept = 0, colour = "grey60", linetype = "dotted") +
  geom_line(data = fx(sp_line), aes(group = species, colour = Type), alpha = 0.45, linewidth = 0.4) +
  geom_ribbon(data = fx(sp_mean), aes(ymin = lo, ymax = hi, fill = Type), alpha = 0.2) +
  geom_line(data = fx(sp_mean), aes(colour = Type, linetype = "mean"), linewidth = 1.1) +
  geom_line(data = fx(ec), aes(linetype = "eco"), colour = "grey20", linewidth = 0.6) +
  ggrepel::geom_text_repel(data = fx(sp_end), aes(label = lab, colour = Type), direction = "y", hjust = 0,
                           nudge_x = 4, xlim = c(72, NA), size = 2.3, family = "Noto Sans", fontface = "italic",
                           segment.size = 0.2, segment.alpha = 0.5, min.segment.length = 0, box.padding = 0.08,
                           max.overlaps = Inf, seed = 1, show.legend = FALSE) +
  facet_wrap(~Type, nrow = 1) +
  scale_colour_manual(values = F$pal, guide = "none") + scale_fill_manual(values = F$pal, guide = "none") +
  scale_linetype_manual(values = c(mean = "solid", eco = "dashed"), labels = lg[c("mean", "eco")],
                        breaks = c("mean", "eco"), name = NULL) +
  scale_x_continuous(breaks = c(0, 30, 50, 70), limits = c(0, 100), expand = expansion(mult = c(0.03, 0))) +
  labs(x = if (F$EN) "River flow reduction by dams (%)" else "ダムによる河川流量の減少（%）",
       y = if (F$EN) "Change in mean coastal suitability (%)" else "沿岸の平均好適度の変化（%）",
       caption = if (F$EN) "Thin lines: individual species" else "細線：各種") + F$th
save2(p2, "onestage_sp_scenarios", 190, 100)

if (F$EN) {
  # ── per-species response curves ────────────────────────────────────────────
  sc <- read.csv(file.path(root, "onestage_scaling.csv")) |> dplyr::group_by(var) |>
    dplyr::summarise(mean = mean(mean), sd = mean(sd))
  mu <- setNames(sc$mean, sc$var); sdv <- setNames(sc$sd, sc$var)
  wsp <- spc |> dplyr::filter(boot == 0) |> dplyr::group_by(Type, species, term) |>
    dplyr::summarise(estimate = median(estimate), .groups = "drop") |>
    tidyr::pivot_wider(names_from = term, values_from = estimate)
  weco <- eco |> dplyr::filter(boot == 0) |> dplyr::group_by(Type, term) |>
    dplyr::summarise(estimate = median(estimate), .groups = "drop") |>
    tidyr::pivot_wider(names_from = term, values_from = estimate)
  fxc <- function(d) dplyr::mutate(d, Type = F$ty(Type), x = back_x(var, x),
                                   var = factor(F$curve_lab[var], levels = F$curve_lab))
  c_sp <- fxc(curve_df(as.data.frame(wsp), mu, sdv)); c_ec <- fxc(curve_df(as.data.frame(weco), mu, sdv))
  p3 <- ggplot(mapping = aes(x, rel)) +
    geom_hline(yintercept = 1, colour = "grey60", linewidth = 0.3) +
    geom_line(data = c_sp, aes(group = species, colour = Type), alpha = 0.5, linewidth = 0.4) +
    geom_line(data = c_ec, colour = "grey15", linewidth = 0.9) +
    ggh4x::facet_grid2(Type ~ var, scales = "free_x", independent = "none") +
    scale_colour_manual(values = F$pal, guide = "none") +
    scale_y_log10(breaks = c(0.01, 1, 100), labels = c("0.01", "1", "100")) +
    coord_cartesian(ylim = c(1e-3, 1e3)) +
    labs(x = NULL, y = F$rel_y, caption = "Thin lines: species; thick: ecosystem model") + F$th +
    ggh4x::facetted_pos_scales(x = list(var == levels(c_sp$var)[3] ~ scale_x_continuous(breaks = log(c(0.5, 1, 2)),
                                                                                        labels = c("×0.5", "×1", "×2")),
                                        var == levels(c_sp$var)[4] ~ scale_x_log10(breaks = c(1, 10, 100)),
                                        var == levels(c_sp$var)[5] ~ scale_x_log10(breaks = c(10, 100, 1000, 10000),
                                                                                   labels = c("10", "100", "1000", "10⁴"))))
  save2(p3, "onestage_sp_curves", 200, 130)

  # ── maps: predicted suitability and records per species ────────────────────
  world <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")
  maps  <- readRDS(file.path(root, "onestage_sp_maps.rds"))
  runs  <- list.dirs(root, recursive = FALSE); runs <- runs[grepl("^struct_s[0-9]+$", basename(runs))]
  bc    <- readRDS(file.path(runs[1], "rds", "bc.rds"))
  ord <- auc |> dplyr::group_by(Type) |> dplyr::mutate(rank = dplyr::row_number()) |> dplyr::ungroup() |>
    dplyr::arrange(rank, match(Type, ECO))
  panel <- function(i, what) {
    tp <- ord$Type[i]; spp <- ord$species[i]
    g <- ggplot() + geom_sf(data = world, fill = "grey85", colour = "white", linewidth = 0.1)
    g <- if (what == "pred")
      g + geom_tile(data = maps[maps$species == spp, ], aes(lon, lat, fill = base)) +
        scale_fill_viridis_c(option = "mako", direction = -1, limits = c(0, 1), name = "Suitability",
                             labels = scales::label_percent())
    else g + geom_point(data = bc[!is.na(bc$species) & bc$species == spp, ], aes(lon, lat),
                        colour = F$pal[[F$type_lab[[tp]]]], size = 0.6, alpha = 0.7, shape = 16)
    g + annotate("text", x = Inf, y = -Inf, label = sprintf("AUC = %.3f", ord$auc[i]),
                 hjust = 1.05, vjust = -0.4, size = 2, colour = "grey35") +
      coord_sf(ylim = c(-65, 75), expand = FALSE) + labs(title = spp) + theme_bw(base_size = 7) +
      theme(axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(),
            panel.grid = element_blank(), legend.position = "bottom",
            plot.title = element_text(size = 7, face = "italic", colour = F$pal[[F$type_lab[[tp]]]]))
  }
  # fill the grid column by column (seagrass | mangrove | kelp), blanks where a type runs out
  grid_panels <- function(what) {
    nr <- max(table(ord$Type))
    lapply(seq_len(nr * 3), function(k) {
      r <- (k - 1) %/% 3 + 1; tp <- ECO[(k - 1) %% 3 + 1]
      i <- which(ord$Type == tp & ord$rank == r)
      if (length(i)) panel(i, what) else patchwork::plot_spacer()
    })
  }
  nr <- max(table(ord$Type))
  pm <- patchwork::wrap_plots(grid_panels("pred"), ncol = 3) + patchwork::plot_layout(guides = "collect") &
    theme(legend.position = "bottom", legend.key.width = unit(1.2, "cm"), legend.key.height = unit(0.3, "cm"))
  save2(pm, "onestage_sp_maps", 170, nr * 27 + 16)
  po <- patchwork::wrap_plots(grid_panels("occ"), ncol = 3)
  save2(po, "onestage_sp_occ", 170, nr * 26 + 4)
}
message("figures → ", out)
