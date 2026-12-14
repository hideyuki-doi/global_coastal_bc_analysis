# =============================================================================
# R/16_onestage_importance.R — how much each variable matters, one-stage model
#
#   BC_N_BOOT=20 BC_CORES=8 Rscript R/16_onestage_importance.R output_bgseeds
#
# User decision 2026-12-08: compare the variables by importance rather than
# by AUC. (MaxEnt since 2026-12-14: "deviance" = −2 × log density of the presences,
# so D² = training gain / log N; see R/onestage_lib.R.)
# Importance = the share of the model's explained deviance that each
# variable carries (Shapley split of D² over all 32 subsets of SST, salinity,
# σk, distance and discharge; R/onestage_lib.R: d2_subsets(), shapley_of()).
# Three views from the same fits:
#   shapley   share of the full model's D², all five variables (adds up to D²)
#   local     the gain over the SST-only model, split among the four local
#             variables (climate held in the model)
#   unique    loss of D² when the variable alone is dropped from the full model
# Ecosystems and species (≥ 30 records), ten background draws × N_BOOT
# 1-degree-cell bootstraps, same model and background as R/08 and R/12.
#
# Output: <root>/onestage_imp_reps.csv (one row per draw × bootstrap × unit × variable)
# =============================================================================
suppressPackageStartupMessages(library(dplyr))
a <- commandArgs(TRUE); root <- if (length(a) >= 1) a[1] else "output_bgseeds"
N_BOOT   <- as.integer(Sys.getenv("BC_N_BOOT", "20"))
CORES    <- as.integer(Sys.getenv("BC_CORES", "8"))   # server cap
MIN_PRES <- 30
source("R/onestage_lib.R")
runs <- list_draws(root)
V <- names(IMP_GROUPS); LOC <- setdiff(V, "SST")

one_unit <- function(df) {
  S <- d2_subsets(df)
  full <- max(S$d2[rowSums(S[, V]) == length(V)])
  drop1 <- sapply(V, function(v) { on <- V != v; full - S$d2[apply(S[, V], 1, function(r) all(r == on))] })
  sst_only <- S$d2[apply(S[, V], 1, function(r) all(r == (V == "SST")))]
  data.frame(var = V, shapley = unname(shapley_of(S)), unique = unname(drop1),
             local = c(NA, unname(shapley_of(S, LOC, base = "SST"))),
             d2_full = full, d2_sst = sst_only)
}

res <- parallel::mclapply(runs, function(d) {
  P <- prep(d); set.seed(P$seed + 7919)
  out <- list()
  units <- c(lapply(ECO, function(tp) list(Type = tp, species = NA_character_)),
             {
               sp <- P$bc |> dplyr::filter(!is.na(species), species != "") |>
                 dplyr::count(Type, species) |> dplyr::filter(n >= MIN_PRES)
               lapply(seq_len(nrow(sp)), function(i) list(Type = sp$Type[i], species = sp$species[i]))
             })
  for (u in units) {
    df <- if (is.na(u$species)) make_df(P, u$Type) else make_df(P, u$Type, species = u$species)
    for (b in 0:N_BOOT) {
      dd <- if (b == 0) df else boot_cells(df)
      r <- one_unit(dd)
      out[[length(out) + 1]] <- cbind(data.frame(seed = P$seed, boot = b, Type = u$Type,
                                                 species = u$species), r)
    }
  }
  message("  done seed ", P$seed)
  dplyr::bind_rows(out)
}, mc.cores = CORES)
bad <- vapply(res, inherits, logical(1), "try-error")
if (any(bad)) stop("failed draws: ", paste(runs[bad], collapse = ", "), "\n", res[bad][[1]])
imp <- dplyr::bind_rows(res)
write.csv(imp, file.path(root, "onestage_imp_reps.csv"), row.names = FALSE)

# ── summaries ────────────────────────────────────────────────────────────────
sm <- function(x, b) sprintf("%4.1f [%4.1f, %4.1f]", median(x[b == 0]), quantile(x, .025), quantile(x, .975))
eco <- imp |> dplyr::filter(is.na(species)) |>
  dplyr::mutate(share = 100 * shapley / d2_full, lshare = 100 * local / (d2_full - d2_sst),
                uniq = 100 * unique / d2_full)
message("\nexplained deviance D² of the full model / SST only (median over draws):")
print(as.data.frame(eco |> dplyr::distinct(seed, boot, Type, d2_full, d2_sst) |> dplyr::group_by(Type) |>
  dplyr::summarise(d2_full = round(median(d2_full[boot == 0]), 3), d2_sst = round(median(d2_sst[boot == 0]), 3))))
message("\nShapley share of D² (%), median [95% over draws × bootstrap]:")
print(as.data.frame(eco |> dplyr::group_by(Type, var) |> dplyr::summarise(txt = sm(share, boot), .groups = "drop") |>
  tidyr::pivot_wider(names_from = Type, values_from = txt)), right = FALSE)
message("\nlocal variables: share of the gain over SST only (%):")
print(as.data.frame(eco |> dplyr::filter(var != "SST") |> dplyr::group_by(Type, var) |>
  dplyr::summarise(txt = sm(lshare, boot), .groups = "drop") |>
  tidyr::pivot_wider(names_from = Type, values_from = txt)), right = FALSE)
message("\nunique (drop-one) loss as % of D²:")
print(as.data.frame(eco |> dplyr::group_by(Type, var) |> dplyr::summarise(txt = sm(uniq, boot), .groups = "drop") |>
  tidyr::pivot_wider(names_from = Type, values_from = txt)), right = FALSE)
message("\nrank of the local variables (1 = largest local share), share of draws × bootstraps:")
print(as.data.frame(eco |> dplyr::filter(var != "SST") |> dplyr::group_by(seed, boot, Type) |>
  dplyr::mutate(rank = rank(-local)) |> dplyr::group_by(Type, var) |>
  dplyr::summarise(first = round(mean(rank == 1), 2), median_rank = median(rank), .groups = "drop")))
message("\nspecies: local variable ranked first (bootstrap 0, median share over draws):")
spp <- imp |> dplyr::filter(!is.na(species), var != "SST", boot == 0) |>
  dplyr::mutate(lshare = 100 * local / (d2_full - d2_sst)) |>
  dplyr::group_by(Type, species, var) |> dplyr::summarise(lshare = median(lshare), .groups = "drop") |>
  dplyr::group_by(Type, species) |> dplyr::slice_max(lshare, n = 1)
print(as.data.frame(spp)); print(table(spp$var))
