# =============================================================================
# R/12_onestage_species.R — the one-stage model fitted species by species
#
#   OMP_NUM_THREADS=4 BC_N_BOOT=20 Rscript R/12_onestage_species.R output_bgseeds
#
# Replaces the species-level MaxEnt of PART 5c/5d (FigSp1, FigS3 species band,
# FigSup_SpeciesPred, FigSup_SpeciesMap AUCs, FigSc2b species band). Every
# species with ≥ 30 presences (after the per-species cap of 100) gets the same
# model as its ecosystem (R/onestage_lib.R: SST + SST², salinity, σk, log10
# distance, log10 discharge), fitted against the same whole-coast background, on the same
# standardised scale — so a species' coefficient reads exactly like the
# ecosystem one. Uncertainty: ten background draws × N_BOOT 1-degree-cell
# bootstraps. Scenarios as R/10. A thinned refit (one presence per 1° cell)
# checks that clustered records do not drive the signs (was FigDiag).
#
# Outputs (in <root>):
#   onestage_sp_coef_reps.csv   coefficients per draw × bootstrap × species
#   onestage_sp_auc.csv         training AUC per draw × species
#   onestage_sp_scen_reps.csv   mean coastal suitability per scenario
#   onestage_sp_thin.csv        full vs thinned coefficients (bootstrap 0)
#   onestage_sp_maps.rds        baseline suitability per cell (median over draws)
# =============================================================================
suppressPackageStartupMessages(library(dplyr))
a <- commandArgs(TRUE); root <- if (length(a) >= 1) a[1] else "output_bgseeds"
N_BOOT   <- as.integer(Sys.getenv("BC_N_BOOT", "20"))
MIN_PRES <- 30
source("R/onestage_lib.R")
runs  <- list_draws(root)
grid0 <- load_grid(runs[1])
auc_of <- function(y, p) as.numeric(pROC::auc(y, p, quiet = TRUE))
TERM_LAB <- c(z_SST = "SST (linear)", `I(z_SST^2)` = "SST (quadratic)",
              z_Salinity = "Salinity", z_sigk = "sigk", z_log_dist = "log_dist",
              z_log_discharge = "log_discharge")

coefs <- list(); aucs <- list(); scen <- list(); cellp <- list(); thin <- list()
for (d in runs) {
  P <- prep(d); set.seed(P$seed)
  X <- scen_designs(grid0, P)
  sp <- P$bc |> dplyr::filter(!is.na(species), species != "") |>
    dplyr::count(Type, species) |> dplyr::filter(n >= MIN_PRES) |>
    dplyr::arrange(match(Type, ECO), dplyr::desc(n))
  for (i in seq_len(nrow(sp))) {
    tp <- sp$Type[i]; spp <- sp$species[i]
    df <- make_df(P, tp, species = spp)
    for (b in 0:N_BOOT) {
      dd <- if (b == 0) df else boot_cells(df)
      m  <- fit(dd, FORM); cf <- coef(m)[TERMS]
      if (any(!is.finite(cf))) next
      topt <- if (cf[["I(z_SST^2)"]] < 0) P$mu[["SST"]] - cf[["z_SST"]] / (2 * cf[["I(z_SST^2)"]]) * P$sd[["SST"]] else NA
      coefs[[length(coefs) + 1]] <- data.frame(seed = P$seed, boot = b, Type = tp, species = spp, n = sp$n[i],
        term = unname(TERM_LAB[names(cf)[-1]]), estimate = unname(cf[-1]), T_opt = topt,
        converged = m$converged, max_abs = max(abs(cf[-1])))
      p <- lapply(X, function(x) plogis(as.numeric(x %*% cf)))
      scen[[length(scen) + 1]] <- data.frame(seed = P$seed, boot = b, Type = tp, species = spp,
        scenario = SCEN$name, mean_suit = sapply(p, mean))
      if (b == 0) {
        aucs[[length(aucs) + 1]] <- data.frame(seed = P$seed, Type = tp, species = spp, n = sp$n[i],
          auc = auc_of(df$presence, predict(m, df, type = "response")))
        cellp[[length(cellp) + 1]] <- data.frame(seed = P$seed, Type = tp, species = spp,
          cell = seq_len(nrow(grid0)), base = p$Baseline)
        # thinned refit: one presence per 1-degree cell
        pr <- df[df$presence == 1, ]; pr <- pr[sample(nrow(pr)), ]; pr <- pr[!duplicated(pr$cell), ]
        ct <- coef(fit(rbind(pr, df[df$presence == 0, ]), FORM))[TERMS]
        thin[[length(thin) + 1]] <- data.frame(seed = P$seed, Type = tp, species = spp,
          n = sp$n[i], n_thin = nrow(pr), term = unname(TERM_LAB[names(cf)[-1]]),
          full = unname(cf[-1]), thinned = unname(ct[-1]))
      }
    }
  }
  message("  done seed ", P$seed, " (", nrow(sp), " species)")
}
coefs <- dplyr::bind_rows(coefs)
scen  <- dplyr::bind_rows(scen) |> dplyr::group_by(seed, boot, Type, species) |>
  dplyr::mutate(pct_chg = 100 * (mean_suit / mean_suit[scenario == "Baseline"] - 1)) |> dplyr::ungroup()
write.csv(coefs, file.path(root, "onestage_sp_coef_reps.csv"), row.names = FALSE)
write.csv(dplyr::bind_rows(aucs), file.path(root, "onestage_sp_auc.csv"), row.names = FALSE)
write.csv(scen,  file.path(root, "onestage_sp_scen_reps.csv"), row.names = FALSE)
write.csv(dplyr::bind_rows(thin), file.path(root, "onestage_sp_thin.csv"), row.names = FALSE)
maps <- dplyr::bind_rows(cellp) |> dplyr::group_by(Type, species, cell) |>
  dplyr::summarise(base = median(base), .groups = "drop") |>
  dplyr::mutate(lon = grid0$lon[cell], lat = grid0$lat[cell])
saveRDS(maps, file.path(root, "onestage_sp_maps.rds"))

# ── summaries ────────────────────────────────────────────────────────────────
message(sprintf("\nfits: %d; not converged: %d; any |coef| > 10: %d",
  dplyr::n_distinct(coefs[, c("seed","boot","species")]),
  dplyr::n_distinct(coefs[!coefs$converged, c("seed","boot","species")]),
  dplyr::n_distinct(coefs[coefs$max_abs > 10, c("seed","boot","species")])))
or <- coefs |> dplyr::filter(term %in% c("log_dist", "Salinity", "sigk", "log_discharge")) |>
  dplyr::group_by(Type, species, term) |>
  dplyr::summarise(OR = exp(median(estimate[boot == 0])), lo = exp(quantile(estimate, .025)),
                   hi = exp(quantile(estimate, .975)), .groups = "drop") |>
  dplyr::mutate(txt = sprintf("%.2f [%.2f, %.2f]%s", OR, lo, hi, ifelse(lo > 1 | hi < 1, "*", ""))) |>
  tidyr::pivot_wider(id_cols = c(Type, species), names_from = term, values_from = txt)
au <- dplyr::bind_rows(aucs) |> dplyr::group_by(Type, species) |>
  dplyr::summarise(n = n[1], auc = round(median(auc), 3), .groups = "drop")
to <- coefs |> dplyr::filter(term == "SST (linear)") |> dplyr::group_by(Type, species) |>
  dplyr::summarise(T_opt = round(median(T_opt[boot == 0], na.rm = TRUE), 1), .groups = "drop")
tab <- or |> dplyr::left_join(au, by = c("Type", "species")) |> dplyr::left_join(to, by = c("Type", "species")) |>
  dplyr::arrange(match(Type, ECO), dplyr::desc(n))
write.csv(tab, file.path(root, "onestage_sp_summary.csv"), row.names = FALSE)
message("\nodds ratio per coastal SD, median [95%] (* = interval excludes 1):")
print(as.data.frame(tab[, c("Type","species","n","log_dist","Salinity","sigk","log_discharge","T_opt","auc")]), right = FALSE)

message("\nspecies-mean % change in mean coastal suitability (95% over draws × bootstrap):")
sm <- scen |> dplyr::filter(scenario != "Baseline") |>
  dplyr::group_by(seed, boot, Type, scenario) |> dplyr::summarise(m = mean(pct_chg), .groups = "drop") |>
  dplyr::group_by(Type, scenario) |>
  dplyr::summarise(mean = round(median(m[boot == 0]), 1), lo = round(quantile(m, .025), 1),
                   hi = round(quantile(m, .975), 1), .groups = "drop")
print(as.data.frame(sm))
write.csv(sm, file.path(root, "onestage_sp_scen_summary.csv"), row.names = FALSE)

message("\nthinned vs full (bootstrap 0, median over draws): sign agreement for distance / salinity / σk")
th <- dplyr::bind_rows(thin) |> dplyr::filter(term %in% c("log_dist", "Salinity", "sigk", "log_discharge")) |>
  dplyr::group_by(Type, species, term) |> dplyr::summarise(full = median(full), thinned = median(thinned), .groups = "drop")
print(as.data.frame(th |> dplyr::group_by(term) |>
  dplyr::summarise(same_sign = sum(sign(full) == sign(thinned)), n = dplyr::n(),
                   r = round(cor(full, thinned), 2))))
