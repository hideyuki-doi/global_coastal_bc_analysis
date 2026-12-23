# Run notes — revision on RStudio Server

Working document for the revision run. Status doc for this project: record what
was run, what came out, and what it decides.

Started: 2026-10-29

---

## 1. How to run

```bash
cd global_coastal_bc_analysis
git pull                              # brings data/bc_analysis.rds
bash scripts/get_external_data.sh     # skips anything already present
Rscript R/blue_carbon_full.R 2>&1 | tee output/run_$(date +%Y%m%d).log
```

Run from the repository root. The script resolves `data/`, `output/` and
`R/02_reviewer_analyses.R` against the **working directory**, and if it cannot
find them it prints a skip message and carries on rather than stopping — so a
run from the wrong directory looks like it worked.

`data/bc_analysis.rds` and `data/ecklonia_records.csv` both ship with the
repository; `R/01_ecklonia_gbif.R` only needs rerunning to refresh the latter
from GBIF. The log's first lines print `Occurrence table: data/bc_analysis.rds`
— if it names the root copy instead, `data/bc_analysis.rds` is missing (the
pull did not bring it) and the run is using whatever old copy sits in the root.

One-stage main analysis (after the ten struct draws in `output_bgseeds/` exist;
each step takes seconds to minutes). Since 2026-12-14 the estimator is MaxEnt
(`BC_FIT=maxent`, the default; §3s) and the outputs go to `output_maxent/`, whose
`struct_s*` entries are symlinks to the draws in `output_bgseeds/`
(`for d in output_bgseeds/struct_s*; do ln -sfn ../$d output_maxent/$(basename $d); done`).
`output_bgseeds/onestage_*.csv` keep the logistic runs (`BC_FIT=bayes`).

```bash
export OMP_NUM_THREADS=1 BC_N_BOOT=20
Rscript R/08_onestage_glm.R output_maxent          # effects, CV AUC
Rscript R/10_onestage_scenarios.R output_maxent    # regulation scenarios (after 08)
Rscript R/12_onestage_species.R output_maxent      # species models
Rscript R/14_onestage_checks.R output_maxent       # co-author's alternatives
Rscript R/15_onestage_rf.R output_maxent           # random forest check
BC_CORES=8 Rscript R/16_onestage_importance.R output_maxent    # importance (Shapley split of the gain), ~9 min on 8 cores
BC_CORES=8 Rscript R/18_onestage_sensitivity.R output_maxent   # review checks (city, 10° blocks, weights, L, mouth), ~5 min; needs PROJ_DATA
Rscript R/19_onestage_kelp_L500.R output_maxent      # kelp scenarios at L = 500 km (its best) + kelp top-1% coasts, ~2 min
BC_CORES=8 Rscript R/20_onestage_three_vars.R output_maxent   # salinity / distance / discharge: correlations, VIF, drop-one, catchment area, ~3 min
BC_CORES=8 Rscript R/22_onestage_area_sens.R output_maxent    # sensitivity: catchment area for discharge (effects, scenarios, importance, AUC), ~1.5 min
for L in "output_onestage en" "doc/reply_figs ja"; do
  for f in 09_onestage_figs 11_onestage_scenario_figs 13_onestage_species_figs 17_onestage_importance_figs 21_onestage_three_vars_figs; do
    Rscript R/$f.R output_maxent $L; done; done
```

The scripts are independent except 10 after 08 (10 checks it reproduces 08's
coefficients). On the RTX server call the env's R directly
(`~/miniforge3/envs/gcbc/bin/Rscript`; `/usr/bin/Rscript` lacks `arm`) and, for
the map figures (R/11, R/13), export `PROJ_DATA=$HOME/miniforge3/envs/gcbc/share/proj`
and `GDAL_DATA=$HOME/miniforge3/envs/gcbc/share/gdal` — without an activated env
sf cannot find proj.db.

Budget: the main pipeline as before, plus 10–20 min for PART 8 (≈165 maxnet
fits: 3 ecosystems × 11 model specifications × 5 fits each).

### Checkpoints to watch in the log

| message | meaning |
|---|---|
| `Ecklonia: N recovered coordinates, M with complete environment` | the merge landed; M should be in the hundreds |
| `bc after Ecklonia merge: ... records` | total should exceed 2,040 |
| `=> best distance form: ...` | drives the `DIST_VAR` decision below |
| `Pearson r(log area, log discharge)` | how much area and discharge actually differ |

---

## 2. Run log

All runs on the RTX server (conda env `gcbc`: R 4.5.3, terra 1.9.50, sf 1.1.3,
maxnet 0.1.4, xgboost 3.4.2.1, ranger 0.18.0; EOT20 tides present).

| date | what | status | notes |
|---|---|---|---|
| 2026-10-29 | run 1 — revision as pushed (`eb145fe`), no cap | done (6 min) | exposed the scenario bug (§3e) and *E. cava* swamping kelp (§3f); outputs kept in `output_run1_prefix/` |
| 2026-10-29 | v5 code (`f5593e1`) on the same server | done | reference for "what the revision changed" (§3g); worktree `../gcbc_v5_baseline` |
| 2026-10-29 | run 2 — scenario fix + per-species cap 100 | done | **main results**, `output/` |
| 2026-10-29 | sensitivity — cap 200, no cap | done | `output_cap200/`, `output_capInf/` |
| 2026-10-29 | sensitivity — cap 50 | done | `output_cap50/` |
| 2026-10-29 | `R/03_robustness.R`, 50 bootstrap replicates, caps 50/100/200/none | done | §3h–3i; `TabS_robust_*.csv` |
| 2026-10-29 | v5 code + terra 1.8.86 (side library) | done | reproduces the v5 manuscript (§3g); worktree `../gcbc_v5_terra18` |
| 2026-10-30 | `R/04_structural.R`, co-author's structural model, 50 replicates | done | §3k |
| 2026-10-30 | main pipeline with `BC_FEAT=struct` (S, σk, log D), cap 100 | done | §3l; `output_struct/` |
| 2026-10-30 | 10 background draws × {current, struct}, 20 runs | done | §3m; `output_bgseeds/` |
| 2026-10-30 | struct made default; main run → `output/`; figures compared with v5 | done | report §図の比較 |
| 2026-10-30 | σk definitions STx and T, ten draws each | done | §3n |
| 2026-12-07 | one-stage logistic model, ten draws × 20 cell bootstraps (`R/08_onestage_glm.R`) | done | §3o |
| 2026-12-08 | **main design switched to one-stage**; scenarios recomputed (`R/10_onestage_scenarios.R`, figures `R/11_onestage_scenario_figs.R`) | done | §3o; `output_onestage/`, reply 4 |
| 2026-12-08 | all one-stage fits → bayesglm (Cauchy 2.5); species models (`R/12`, figs `R/13`), co-author alternatives (`R/14`), random forest check (`R/15`); report rewritten after the co-author's critique | done | §3p; `doc/report_onestage_20261208.docx`, artifact 35BWsS5JSBtYhBrmpnnjCi |
| 2026-12-08 | **discharge added to the main model**; scenarios with a third (discharge) pathway; importance by Shapley split of D² (`R/16`, figs `R/17`); everything rerun; report v2 | done | §3q; same report files and artifact (version 2) |
| 2026-12-08 | scenarios: v5 two pathways made main again, discharge pathway → sensitivity (`R/10`, `R/12` rerun); report v3 | done | §3q; artifact version 3 |
| 2026-12-08 | internal review (3 reviewers: co-author view, statistics/code, numbers); sensitivity checks `R/18`; figures redrawn (direction marks, italics, labels); report v4 | done | §3r; artifact version 4 |
| 2026-12-11 | report split into short installments (user: two A4 pages at most). Part 1 = the one-stage model and its effects only (importance, scenarios, replies to follow); compact effects figure `onestage_effects_small.png` from `R/09` | done | `doc/report_part1_onestage_20261211.{html,docx}`, artifact 1mxjuGzokerzCmqbj7iDa4 |
| 2026-12-14 | **back to MaxEnt** (user): the one-stage model refitted with maxnet, features fixed to the same formula; all of R/08–R/18 rerun into `output_maxent/`, figures redrawn; part 1 rewritten with the MaxEnt numbers | done | §3s; part 1 docx, artifact 1mxjuGzokerzCmqbj7iDa4 v3 |
| 2026-12-14 | reply part 2 = importance (MaxEnt), two pages | done | §3s; `doc/report_part2_importance_20261214.{html,docx}` |
| 2026-12-14 | importance figure axes relabelled "重要度（%）" (user: the old axis text was hard to read); panel titles say what sums to 100% | done | R/17; part 2 artifact FjrkD4yk… v2 |
| 2026-12-14 | reply part 3 = flow-regulation scenarios (MaxEnt), two pages; R/11 writes a compact figure | done | §3s; `doc/report_part3_scenarios_20261214.{html,docx}`, artifact VVdJx1EL7j1UXJahJnT8aV |
| 2026-12-14 | kelp L = 500 km scenarios + kelp top-1% check (R/19); report v4 rewritten with the MaxEnt numbers | done | §3s; artifact 35BWsS5JSBtYhBrmpnnjCi v5 |
| 2026-12-14 | report v4 cut to four sections at the user's request (importance, direction, map, projection; ~3.5 pages), following the user's own cuts in the docx (no comments came through in the file); compact 2×2 map from R/11 | done | artifact 35BWsS5JSBtYhBrmpnnjCi v6; long version in commit 3ce5b1b |
| 2026-12-16 | short report: Fig 1 without the +/−/0 direction marks (user: the directions are in Fig 2); new `onestage_importance_nosign_small.png`; part 2 keeps the marked figure | done | R/17; report_onestage_20261208 artifact 35BWsS5… v7 |
| 2026-12-16 | report style (user): Hiragino Kaku Gothic, 12 pt for everything, black text, emphasis by bold only. Word: pandoc `--reference-doc=doc/reference_ja_hiragino12.docx` (reference_ja.docx with every rFonts = "ヒラギノ角ゴシック W3", every sz = 24, colours and italics removed, headings bold, East Asian language ja-JP); page CSS the same. Figure text unchanged | done | report_onestage_20261208 artifact 35BWsS5… v8 |
| 2026-12-22 | short report OK'd; co-author asks to defend salinity + distance + discharge in one model and doubts the discharge estimate → `R/20` (correlations, VIF, drop-one, catchment area instead of discharge), figure `R/21`; reply part 4 (2 pages); table shading/borders in reference_ja_hiragino12.docx made black and white | done | §3t; artifact 8f1puseHswhmCpsVunBGFo |
| 2026-12-22 | user decision: discharge stays in the main model, catchment area = sensitivity analysis → `R/22` (paired effects, scenarios, importance, CV AUC); reply part 4 reworded (its first version said the swap changes no conclusion — not true for the river-size effect) | done | §3t; artifact 8f1puseH… |
| 2026-12-22 | part 4: correlation table rewritten as one row per pair (user: hard to read); cover reply as Word (`doc/reply_mail_part4_20261222.docx`) | done | commit 74d9589 |
| 2026-12-22 | **manuscript text for the one-stage model** (user): abstract sentences, Methods, Results, Discussion, limitations, Tables 1/S1/S2, legends, references → `doc/manuscript_text_20261222.{html,docx}` (Word reference `doc/reference_manuscript_en.docx`: Times New Roman / Hiragino, 12 pt, black). English importance figure without direction marks (`output_onestage/onestage_importance_nosign`). Every table cell checked against the CSVs. The v5 manuscript itself is not on the server or in the user's Drive, so nothing was inserted in it | done | part 4 gain-loss numbers corrected (§3t) |
| 2026-12-22 | part 4: correlation table and distance-profile figure replaced by a **pair plot**, and a **figure for the catchment-area sensitivity** added (user) → `R/23` (ja: `doc/reply_figs`, en: `output_onestage`); still 2 pages (Word reference with 2 cm top/bottom margins, `doc/reference_ja_hiragino12_m20.docx`). Kelp river-size share with catchment area corrected 31 → 30% (30.496; had been rounded twice) in part 4, the manuscript text and §3t | done | artifact 8f1puseH… |
| 2026-12-23 | analysis report as sent and OK'd (Word, 2026-12-16): section 5 with the catchment-area sensitivity figure added; conclusion now says "fewer near big rivers" is clear for kelp only, and section 2 that the seagrass effect disappears with catchment area (user) → `doc/261223BC_解析レポート_v2.docx` (5 pages; edited in Word format directly, the HTML/page version of the report is not changed) | done | §3t, `R/23` |
| 2026-12-23 | co-author: salinity from river size and distance together (S or log S = b0 + b1·B + b2·log D) → `R/24`; other models incl. D itself (user) → `R/25`; two-page reply doc/261223BC_塩分の推定.docx (format of the excerpt the user sent) | done | §3u |

Environment notes: conda-forge GDAL needs `libgdal-hdf5 libgdal-netcdf` or terra
cannot open the EOT20 `.nc` files (run halts at the tidal step). Running three
pipelines at once needs `OMP_NUM_THREADS` set — xgboost otherwise takes every
core in each process and the runs thrash. EOT20 downloads without
registration from https://www.seanoe.org/data/00683/79489/data/85762.zip; the
`ocean_tides.zip` the script wants is the inner of the two zips in it.

Checkpoints (run 2):

| message | value |
|---|---|
| `Ecklonia: N recovered coordinates, M with complete environment` | 1,447 → 1,388 |
| `bc after Ecklonia merge` | 3,428 (kelp 1,843); 3,049 after the depth filter |
| `Per-species cap (100)` | *E. cava* 1,273 → 100; *Z. marina* 173 → 100; bc 3,049 → 1,803 |
| `=> best distance form` | `exp_dist`, by 0.002 — within noise, see §3b |
| `Pearson r(log area, log discharge)` | 0.764 |

---

## 3. Results

Main results are run 2 (cap 100). Spatial-block CV AUC throughout.

### 3a. Turbidity decomposition

**Question.** Kd490 at a coastal cell sums ocean optics (phytoplankton,
resuspension — both latitudinal) and terrestrial delivery (CDOM, mineral
sediment). How much is each?

**Reads.** `output/TabS_Kd490_variance_partition.csv`,
`output/TabS_Kd490_residual_model.csv`, `output/FigR1_Turbidity_Decomposition`

| component | deviance explained |
|---|---|
| Total (climate + river) | 40.7% |
| Unique to climate | 19.1% |
| Unique to river | 23.0% |
| Shared | −1.4% (suppression; read as ~0) |

Residual model (`kd_resid ~ log_discharge + log_dist`, n = 2,986), R² = 0.224

| term | estimate | p | ×per 10-fold |
|---|---|---|---|
| log_discharge | 0.151 | 6 × 10⁻¹⁶ | 1.42 |
| log_dist | −0.442 | 1 × 10⁻¹⁵³ | 0.36 |

Stable across caps (river-unique 22.2–23.0%, elasticities 1.39–1.42 and
0.36–0.38).

**Decision.** The river-unique share is as large as the climate-unique share.
The Discussion can state that roughly a quarter of the Kd490 variation is
attributable to river terms alone, rather than hedging that turbidity is hard
to interpret. This is the decomposition the review asked for (Kd ~ SST + |lat|,
then residual ~ river size + distance on the log scale, i.e. multiplicative).

---

### 3b. Distance functional form

**Reads.** `output/TabS_distance_form_comparison.csv`, `FigR2` panel a

| form | seagrass | mangrove | kelp | mean |
|---|---|---|---|---|
| `log_dist` log₁₀(d+1) | 0.675 | 0.689 | 0.697 | 0.687 |
| `inv_dist` 1/(d+1) | 0.669 | 0.684 | 0.694 | 0.682 |
| `exp_dist` exp(−d/50) | 0.683 | 0.677 | 0.706 | 0.689 |

Best: `exp_dist` by 0.002 over `log_dist`; per-ecosystem SD 0.05–0.09. The
ranking flips between runs (no cap: `log_dist` first, cap 200: `exp_dist`
first by 0.0005).

**Decision.** Keep `DIST_VAR = "log_dist"`. The three forms are
indistinguishable (spread ≤ 0.007 in mean AUC), so switching on a 0.002
difference would be fitting noise. One line in Methods: the result does not
depend on the transform; 1/d, the form suggested in review for radial
dilution, performs the same.

---

### 3c. River size: catchment area vs discharge

**Reads.** `output/TabS_riversize_comparison.csv`

r(log area, log discharge) = 0.764

| predictor set | seagrass | mangrove | kelp |
|---|---|---|---|
| area only | 0.651 | 0.700 | 0.698 |
| discharge only | 0.675 | 0.689 | 0.697 |
| both | 0.652 | 0.744 | 0.688 |
| neither | 0.667 | 0.692 | 0.712 |

Discharge importance: 1.3–11.6% in the ecosystem MaxEnt models, 1.6–2.5%
median across thinned species models.

**Decision.** "Proximity matters, river size does not" stands, now on the
better measure: no row beats `neither` beyond the CV noise, and discharge
importance is as small as area's was.

One thing to mention but not claim: mangrove `both` (0.744) is 0.05 above
`neither`, about one SD, and identical in every run (mangrove data are
untouched by the cap). Area conditional on discharge is in effect inverse
runoff — an aridity signal. That is the nearest the data come to the review's
point about catchment composition (vegetated vs barren).

---

### 3d. One stage or two

**Reads.** `output/TabS_onestage_vs_twostage.csv`, `FigR2` panel b

Run 2 changed the importance to 10 permutations per variable and kept the raw
AUC loss (`dAUC`) beside the share. The share is not comparable across
designs: the one-stage model has six predictors (SST and lat included), stage 2
has four, so distance's *share* is larger in stage 2 partly by arithmetic. The
raw ΔAUC has no such dependence.

AUC lost when river distance is permuted (raw ΔAUC):

| design | seagrass | mangrove | kelp |
|---|---|---|---|
| 1-stage, ocean-wide bg | 0.061 | 0.053 | 0.051 |
| 1-stage, Kd residual | 0.043 | 0.053 | 0.052 |
| 2-stage (stage 2) | 0.143 | 0.101 | 0.168 |
| 2-stage, Kd residual | 0.124 | 0.134 | 0.174 |

Share of total importance, for reference: 12–18% one-stage, 12–15% one-stage
with Kd residual, 50–72% stage 2.

**Decision.** The central methodological claim holds on the raw scale:
distance is worth two to three times more AUC within the climatic range than in
a one-stage model. The review's proposal — remove the temperature signal from
turbidity and fit one stage — does not recover it (ΔAUC 0.04–0.05, no better
than the plain one-stage model). The reason is that a one-stage model is
dominated by the range question (where the climate allows the group at all),
and the within-range river gradient is a small part of that discrimination
whatever is done to turbidity. Same pattern in every cap setting.

> **Superseded by §3h.** These are training-data numbers from one background
> draw. Out of sample with 50 bootstrap replicates the gap is about 2×, not
> 2–3×, and the refit-based contrast includes zero.

---

### 3e. Scenario bug (new)

PART 7 rescales `dist_km` for the "dist↑" pathway but the models read
`log_dist`, which was never recomputed. In v5 (`f5593e1`) and in run 1,
"dist↑ only" therefore returned exactly zero change for all three ecosystems,
and every combined scenario carried the Kd490 pathway alone. Fixed in both the
ecosystem and species scenario loops (`wg[[DIST_VAR]] <- km_to_dist(...)`).

Effect, run 2: "dist↑ only (50%)" now lowers mean suitability by 0.006–0.010,
the same order as "Kd490↓ only" (0.007–0.015). 70% regulation, mean % change
across species: seagrass −10.1, mangrove −12.1, kelp −5.7 (v5 code on this
server: −6.5 / −7.7 / −3.0). The regulation effects reported in v5 were
underestimates by roughly a factor of 1.5–2, and FigSc3 (distance pathway
only) was flat. This needs a sentence in the response letter.

### 3f. Per-species cap (new)

After the merge, *E. cava* was 1,273 of 1,677 kelp presences (76%), at
19.4 ± 1.6 °C and median |lat| 34° against 11.9 ± 4.0 °C and 49.6° for the other
kelps, and the main SDM is not thinned. Without a cap the kelp models describe
*E. cava*: CV AUC 0.649 ± 0.145, Stage 1 AUC up to 0.945 because the range
model learns one narrow thermal band, and an occupancy hump at 15–20 km from
Japanese/Korean observer density (`output_run1_prefix/FigD4`).

Decided 2026-10-29 (option b): cap each species at 100 records, removing the
excess by round-robin over 1° cells so the kept records stay spread. maxnet has
no case weights, hence a cap. Genus-only records are untouched. On these data
the cap touches only *E. cava* (1,273 → 100) and *Z. marina* (173 → 100).

| kelp | no cap | cap 200 | **cap 100** |
|---|---|---|---|
| presences | 1,677 | 604 | 504 |
| *E. cava* share | 76% | 33% | 20% |
| SST (°C), median \|lat\| | 17.6 ± 4.0, 34.3° | 14.2 ± 4.8, 41.5° | 13.3 ± 4.6, 44.9° |
| CV AUC | 0.649 ± 0.145 | 0.708 ± 0.099 | 0.697 ± 0.079 |
| Stage 1 AUC | 0.945 | 0.902 | 0.891 |
| distance / salinity (ecosystem MaxEnt) | 57 / 29% | 68 / 19% | 72 / 18% |
| 70% regulation | −8.3% | −7.1% | −5.7% |

Caps 100 and 200 agree on everything that matters; no cap is the outlier.
Seagrass under cap 100 (*Z. marina* capped): CV AUC 0.675 vs 0.683, Stage 1
0.793 vs 0.804 — small.

The kelp group is now temperate to subpolar rather than
"cool-temperate to subpolar" (13.3 ± 4.6 °C, median |lat| 44.9°); the v5
wording has to change.

### 3g. Stage 1 AUC drift — cause found (new)

Run 1 gave seagrass and mangrove Stage 1 AUC 0.804 / 0.816 against v5's
0.834 / 0.880, although the revision does not touch those groups' Stage 1
inputs. The v5 code itself (`f5593e1`) gives the same 0.804 / 0.816 under
terra 1.9.50. Cause: `terra::spatSample` draws a completely different set of
20,000 background points for the same `set.seed(42)` in terra 1.8.86
(RStudio Server) and 1.9.50 (here) — 1,437 vs 1,183 survive the depth filter.

Confirmed by running the v5 code with terra 1.8.86 built into a side library
(`~/R/terra18_lib`; needs `PKG_CXXFLAGS=-fpermissive` against GDAL 3.13):

| | v5 manuscript | v5 code + terra 1.8.86 | v5 code + terra 1.9.50 |
|---|---|---|---|
| Stage 1 AUC sg / mg / kp | 0.834 / 0.880 / 0.914 | 0.834 / 0.880 / 0.914 | 0.804 / 0.816 / 0.907 |
| CV AUC sg | 0.611 ± 0.104 | 0.612 ± 0.099 | 0.655 ± 0.099 |
| CV AUC mg | 0.687 ± 0.045 | 0.681 ± 0.049 | 0.700 ± 0.036 |
| CV AUC kp | 0.749 ± 0.014 | 0.742 ± 0.017 | 0.719 ± 0.068 |
| 70% regulation sg / mg / kp | −8.3 / −6.0 / −3.1% | −8.3 / −6.0 / −3.8% | −6.5 / −7.7 / −3.0% |

The point that matters for the paper: one background redraw moves Stage 1 AUC
by 0.03–0.06 and CV AUC by 0.02–0.04. Headline numbers should be the median
over several background draws, from one environment.

### 3h. Robustness of the design comparison (new, `R/03_robustness.R`)

50 replicates, each with presences and background resampled with replacement
and the four longitude blocks rotated by a random offset; everything scored on
the held-out block; designs paired within a replicate. Distance contribution
measured two ways: permutation on the held-out block, and drop-variable
(refit without distance).

Paired difference, two-stage minus one-stage, cap 100 (median [95% interval]):

| metric | seagrass | mangrove | kelp |
|---|---|---|---|
| permutation ΔAUC | +0.078 [+0.024, +0.153] | +0.061 [+0.030, +0.092] | +0.080 [−0.039, +0.131] |
| drop-variable ΔAUC | +0.013 [−0.037, +0.095] | +0.020 [−0.010, +0.050] | +0.047 [−0.071, +0.141] |
| 1-stage Kd residual minus 1-stage (perm.) | −0.008 [−0.034, +0.038] | −0.001 [−0.008, +0.004] | −0.003 [−0.008, +0.002] |

Same pattern at caps 50, 200 and none (`output_cap*/TabS_robust_design_contrasts.csv`):
the permutation contrast excludes zero for seagrass and mangrove in all four,
for kelp at cap 200 and none (borderline, p≤0 = 0.06–0.08, at 50 and 100).

**Decision.** The in-sample result of §3d (2–3× on raw ΔAUC) overstated the
case. Out of sample, distance is worth about twice as much in stage 2 by
permutation; the unique (refit) contribution points the same way but its
interval includes zero, and distance is detectable in the one-stage model too.
The manuscript's "the river signal collapses in one stage" becomes "the
two-stage design measures about twice the distance contribution". The
reviewer's Kd-residual one-stage model does not help — robust everywhere.

### 3i. Runoff depth (new)

log10(discharge / catchment area, mm per year + 1). r = −0.79 with log area,
−0.21 with log discharge. CV AUC gain over `none`, 50 replicates, cap 100:

| set | seagrass | mangrove | kelp |
|---|---|---|---|
| area | −0.012 [−0.040, +0.009] | −0.003 [−0.019, +0.012] | +0.011 [−0.032, +0.059] |
| discharge | +0.006 [−0.011, +0.041] | −0.006 [−0.020, +0.000] | −0.004 [−0.046, +0.036] |
| both | +0.004 [−0.018, +0.054] | +0.010 [−0.009, +0.027] | +0.010 [−0.025, +0.057] |
| runoff | −0.005 [−0.039, +0.028] | **+0.025 [+0.007, +0.051]** | +0.021 [−0.010, +0.074] |
| discharge + runoff | +0.003 [−0.033, +0.055] | +0.019 [−0.000, +0.043] | +0.014 [−0.013, +0.063] |

Mangrove presences sit at LOWER runoff than climate-matched background
(median 748 vs 1,090 mm/yr; kelp the reverse, 841 vs 507). So the gain is not
"arid catchments exclude mangroves", and GBIF's lean toward dry coasts
(N Australia, Red Sea, Florida) could produce it. One sentence as a lead, not a
claim. River size (area, discharge) still adds nothing anywhere.

### 3j. Cap 50 (new)

Touches eight species (incl. three mangroves). Kelp: 428 presences, *E. cava*
12%, 12.8 ± 4.5 °C, |lat| 46.5°, CV AUC 0.713, Stage 1 0.890, distance /
salinity 72 / 22%, 70% regulation −8.0%. Caps 50–200 agree; no cap is the
outlier.

---

### 3k. Co-author's structural model (new, `R/04_structural.R`, 2026-10-30)

Proposal: salinity carries land input, S = S_ref − c·B^β·exp(−D/L); turbidity
log K = a0 + a1·S + a2·T + σk with σk read as ocean-derived; SDM on T, S, σk
with D and B acting only through S. S_ref = 90th percentile of Bio-ORACLE
salinity in a 2° block (1° and 4° as checks). Bootstrap CV as in §3h, cap 100.

| step | result |
|---|---|
| (1) salinity equation, coastal grid | ΔS ∝ B^0.03, L ≈ 590 km (log fit; nls 325 km), R² 0.02. Median ΔS 0.31 PSU at 0–10 km vs 0.20 at 200–500 km — Bio-ORACLE salinity (~9 km climatology) does not resolve plumes |
| (2) log K ~ S + T | R² 0.17; σk still tracks distance (r = −0.45; σk ~ log D + log Q R² 0.22) — not ocean-only |
| (3) structural (S, σk) − current, 2-stage | −0.041 / −0.047 / −0.089 (sg / mg / kp) |
| (3) adding exp(−D/L̂) back, 1-stage | +0.040 / +0.024 / +0.045, all intervals > 0 |
| (4) doubling B, via S | < 0.03% change in suitability |
| (5) plume index log10(1 + Q·exp(−D/L)) in place of D + Q | never better than current; L = 10 km closest (−0.018 / −0.009 / −0.028), longer L worse; S, K, log D alone ≈ current |

**Update — b0 by IDW (co-author's suggestion).** Mask ocean cells within M km
of land, fill by IDW from offshore 0.5° means (radius 3°, power 2); M = 50
main, 25 and 100 as checks. With this reference the decay becomes visible:
median ΔS 0.15 PSU at 0–10 km, 0.09 at 25–50, 0.02 at 50–100, ~0 beyond 100
(90th pct 2.4 → 1.6 → 1.1 → 0.07). Nonlinear fit L = 58 km (M = 25: 36, M =
100: 92 — L follows the mask width, partly by construction). But catchment
area still does not explain ΔS (elasticity −0.005, p = 0.60), only 38% of
coastal cells are fresher than the reference, R² ≈ 0.05, B-via-S effect zero,
and every SDM contrast is unchanged (σk does not depend on b0). Written as
S = b0 − b1·B^β·exp(−D/L), b1 > 0 and the log form is well defined.

**Update — literal form and 1/D (2026-10-30).** Fitting the comment's form
literally, log(b0 − S) = log(b1)·log(B) − b2·D with no intercept, gives
log(b1) = −0.16 (it absorbs the mean level, since ΔS is mostly < 1 PSU),
b2 = 0.0042 km⁻¹ and R² = 0.046 — the same poor fit. Distance as 1/(D+1)
added to (S, σk) recovers the same AUC as log or exp (2-stage +0.045 / +0.040 /
+0.053; 1-stage +0.044 / +0.025 / +0.038, all 1-stage intervals > 0): the form
of D does not matter. (S, σk, D) matches the current model (0.664 / 0.741 /
0.698 vs 0.670 / 0.734 / 0.698) — an interpretable variable set at no cost.

**Decision.** The process model is sound but the data cannot carry it: global
salinity does not resolve river plumes, so S cannot stand in for D or B, and
σk keeps the land signal salinity misses. Distance stays in the SDM. If an
exponential form is wanted for distance, its scale is short (~10 km), not the
300–600 km that salinity implies. River size × decay adds nothing over
distance alone, consistent with §3c/§3i. Catchment vegetation (RiverATLAS)
not tested: figshare's bot check blocks a server-side download; the
2.33 GB geodatabase (figshare file 20087321) has to be fetched in a browser.

---

### 3l. Main pipeline with salinity, σk, distance (new, 2026-10-30)

`BC_FEAT=struct` sets stage 2 to Salinity, σk, log_dist; σk = residual of
log Kd490 ~ Salinity + SST (R² 0.166), refitted on presences + background and
reapplied to the grid and inside every scenario (`sigk_of()`), so the Kd490
pathway reaches it. Default stays `current`. Cap 100, `output_struct/`.

| | current (S, Kd490, log D, log Q) | struct (S, σk, log D) |
|---|---|---|
| CV AUC sg / mg / kp | 0.675 ± 0.082 / 0.689 ± 0.050 / 0.697 ± 0.079 | 0.670 ± 0.091 / 0.699 ± 0.048 / 0.699 ± 0.077 |
| Stage 1 AUC | 0.793 / 0.816 / 0.891 | same |
| ecosystem MaxEnt, distance | 56 / 42 / 72% | 70 / 53 / 74% |
| ecosystem MaxEnt, turbidity term | Kd 9 / 56 / 6% | σk 10 / 46 / 5% |
| thinned species median, sal / dist / turb | sg 14 / 14 / 8; mg 6 / 56 / 26; kp 52 / 37 / 4 | sg 12 / 20 / 6; mg 8 / 61 / 31; kp 51 / 27 / 11 |
| 70% regulation, species mean | −10.1 / −12.1 / −5.7% | −15.1 / −14.4 / −12.6% |

Response to σk is unimodal in all three groups, peaking at σk ≈ +0.2 to +0.5
(somewhat more turbid than salinity and SST predict); clearing the water near
mouths pushes cells down the left limb, which is why the regulation effects
grow, most for kelp. Same predictive skill, one variable fewer, cleaner
reading — but the regulation magnitudes depend on how turbidity enters, so
whichever set is adopted, report the other as sensitivity.

Also fixed in passing: the PART 5 partial-dependence curve for distance varied
`dist_km`, which is not a predictor, so it was flat; it now varies DIST_VAR.

---

### 3m. Ten background draws × two variable sets (new, 2026-10-30)

`BC_BG_SEED` (default 42) sets the background draw; seeds 42 and 101–109,
cap 100, PART 8 skipped (`BC_SKIP_PART8=1`), each for `current` and `struct`.
`output_bgseeds/`, summarised by `R/06_bgseed_summary.R`. Background points
after the depth filter: 1,151–1,266.

Median [min, max] over the ten draws:

| | current | struct |
|---|---|---|
| CV AUC sg | 0.651 [0.621, 0.678] | 0.657 [0.628, 0.675] |
| CV AUC mg | 0.725 [0.689, 0.749] | 0.732 [0.699, 0.758] |
| CV AUC kp | 0.737 [0.685, 0.765] | 0.731 [0.691, 0.765] |
| Stage 1 AUC sg / mg / kp | 0.789 / 0.823 / 0.894 (ranges 0.78–0.81, 0.82–0.84, 0.88–0.90) | same |
| distance importance (ecosystem MaxEnt) sg / mg / kp | 65 / 52 / 70% | 75 / 57 / 69% |
| 70% regulation sg | −10.6 [−12.1, −9.1]% | −15.1 [−17.7, −10.1]% |
| 70% regulation mg | −11.2 [−13.1, −9.1]% | −13.5 [−16.7, −11.6]% |
| 70% regulation kp | −7.2 [−9.7, −5.1]% | −11.3 [−12.6, −9.0]% |

Paired by draw (struct − current): CV AUC −0.001 / +0.009 / +0.004 (all
within ±0.03); 70% regulation −5.1 / −2.3 / −3.4 points, more negative in
9/10, 10/10, 10/10 draws.

**Decision input.** The two sets predict equally well in every draw. The
regulation effect is larger under struct consistently, not by chance of one
draw. Seed 42 sat at the low end for kelp (CV AUC 0.697 vs median 0.737):
single-draw numbers should not be quoted. Revised Table S1:
`data/TableS1_taxa_revised.csv` (`R/05_tableS1.R`) — 25 genera, 94 species,
3,428 records, 3,049 after the depth filter, 1,803 used (cap 100); Ecklonia
2 species, 1,439 records.

---

### 3n. σk definition: interaction or temperature only (new, 2026-10-30)

Co-author: land-derived material also decays on the way out at a
temperature-dependent rate, so try log K = a0 + a1·S + a2·T + a3·S·T + σk, or
σk from log K ~ T alone. `BC_SIGK` = ST (default) / STx / T; ten draws each
(`output_bgseeds/structSTx_s*`, `structT_s*`), compared by `R/07_sigk_compare.R`.

Turbidity model: ST R² 0.166; STx R² 0.191, S·T term t = −9.6; T R² 0.058.
σk still tracks distance under all three (r = −0.45 / −0.43 / −0.47); under T
it also overlaps salinity (r = −0.32). The interaction runs the other way from
the decay idea: per PSU fresher, Kd rises ~5% at 10 °C and ~10% at 28 °C, i.e.
the land–turbidity link is stronger in warm water (sediment- and CDOM-rich
tropical rivers outweigh faster decay).

| ten draws, median | ST | STx | T |
|---|---|---|---|
| CV AUC sg / mg / kp | 0.657 / 0.732 / 0.731 | 0.661 / 0.725 / 0.732 | 0.634 / 0.733 / 0.744 |
| σk importance sg / mg / kp | 9 / 40 / 4% | 11 / 36 / 1% | 2 / 41 / 6% |
| distance importance sg / mg / kp | 75 / 57 / 69% | 75 / 59 / 70% | 80 / 58 / 72% |
| 70% regulation sg / mg / kp | −15.1 / −13.5 / −11.3% | −14.0 / −12.9 / −9.7% | −11.4 / −12.4 / −7.5% |
| σk at peak suitability sg / mg / kp | 0.53 / 0.43 / 0.19 | 0.52 / 0.39 / 0.11 | 0.52 / 0.47 / −0.02 |

Paired with ST in the same draw: STx AUC ±0.01, regulation +0.6 to +1.4
points; T AUC −0.021 for seagrass (others ±0.01), regulation +1.0 to +4.0.

**Decision (revised 2026-10-30).** Keep ST as the main definition. Drop STx: its
sign is opposite to the decay rationale, because S·T picks up the regional
contrast (warm seas = sediment- and CDOM-rich tropical rivers), not decay —
temperature and river type move together, so decay cannot be isolated with
these data. One sentence in the supplement; the limitation goes in the
Discussion. Keep T as the sensitivity analysis. Regulation range from ST and T
(STx lies between them): sg −11 to −15, mg −12 to −14, kp −8 to −11%.

### 3o. One-stage main analysis (new, 2026-12-07/08)

Co-author (2026-12-07): keep distance as an independent predictor, fit one
stage, read the sign and relative size of each effect; some loss of skill is
acceptable. Adopted as the main design on 2026-12-08 (user decision); the
two-stage MaxEnt stays as the comparison.

Model (`R/onestage_lib.R`): weighted logistic regression, presences against
the whole coastal background (background down-weighted to the presence
total); SST + SST², salinity, σk (ST), log10 distance, all standardised on the
coastal background. Ten background draws (`output_bgseeds/struct_s*`) × 20
bootstraps of 1° cells. R/10 reuses R/08's seeds, so the resamples and
coefficients are identical (checked: max |diff| 5e-15).

Effects, odds ratio per coastal SD, median [95%]:

| | seagrass | mangrove | kelp |
|---|---|---|---|
| distance (1 SD = ×3.2) | 0.58 [0.48, 0.65] | 0.58 [0.49, 0.65] | 0.31 [0.25, 0.41] |
| salinity (1 SD = 5.7 PSU) | 1.08 [0.93, 1.27] | 0.96 [0.69, 1.36] | 2.19 [1.71, 3.12] |
| σk (1 SD = Kd ×1.73) | 1.06 [0.92, 1.22] | 1.40 [1.21, 1.70] | 0.90 [0.68, 1.15] |
| thermal optimum | 18.1 °C | 28.5 °C | 12.8 °C |
| CV AUC, GLM / MaxEnt same variables | 0.757 / 0.739 | 0.866 / 0.865 | 0.909 / 0.903 |

VIF ≤ 1.43. Climate-matched background without SST (stage-2 analogue):
distance 0.57 / 0.58 / 0.37, kelp salinity 1.84; mangrove salinity flips to
0.65.

Scenarios (PART 7 settings: Kd490 × (1 − f e^(−d/50)), distance ×
(1 + f e^(−d/50)), salinity and SST fixed; Kd490 reaches the model through
σk). All 13,707 coastal cells (≤ 275 km); % change in mean suitability, median
of the full-data fits [95% over draws × bootstrap]:

| | seagrass | mangrove | kelp |
|---|---|---|---|
| 30% | −2.7 [−4.1, −1.2] | −4.3 [−5.6, −3.3] | −2.6 [−4.6, −0.7] |
| 50% | −4.4 [−6.9, −1.7] | −7.5 [−9.8, −5.6] | −4.0 [−7.3, −0.6] |
| 70% | −6.1 [−9.9, −2.1] | −11.2 [−14.7, −8.2] | −5.0 [−10.2, 0.2] |
| 50%, Kd490 (σk) pathway only | −1.0 [−3.6, 1.6] | −4.8 [−7.1, −2.6] | +1.6 [−2.0, 5.8] |
| 50%, distance pathway only | −3.4 [−4.4, −2.6] | −2.6 [−3.5, −2.0] | −5.6 [−6.8, −4.5] |

Reads: the distance pathway drives seagrass and kelp; mangrove loses through
both, more through clearer water — the scenario split follows the effect
table. Changes sit near mouths: 95% of the summed Δ within 100 km; 72–85%
inside the presences' 1–99% SST range.

Comparison, same ten draws, ecosystem level, Stage 1 × Stage 2 (product)
(`output_bgseeds/twostage_scen_ecosystem.csv`): 70% −5.8 / −7.9 / −5.1%;
Kd490 only −1.3 / −3.2 / −0.7; distance only −2.3 / −1.5 / −1.9. Same size
overall (mangrove larger one-stage); the one-stage distance pathway is
larger, the Kd490 pathway no longer negative for kelp. The manuscript's
FigSc2b numbers (v5 −8.3 / −6.0 / −3.1; revised two-stage −15.1 / −13.5 /
−11.3) are species means — about twice the ecosystem level — and are not
comparable with the one-stage numbers.

Check metric Σ odds (intercept-free): 50% −11.8 / −25.4 / −14.5% — same signs,
larger because odds weight the high-suitability cells at mouths.

Range edges are softer than the stage-1 range model: outside the presences'
SST 1–99% range, mean suitability 0.10 / 0.02 / 0.04 (inside 0.52 / 0.60 /
0.50); 6–11% of summed suitability lies outside.

Outputs: `output_bgseeds/onestage_*.csv`, `onestage_maps.rds`;
figures `output_onestage/` (en) and `doc/reply_figs/onestage_*.png` (ja);
reply `doc/reply4_onestage.docx`.

### 3p. Everything redone one-stage; species, alternatives, random forest (new, 2026-12-08)

Co-author on the October report: "the thing I most wanted to know is passed
over, while second- and third-tier parts get the figures." User: redo all of
it one-stage and answer the comments again; the comment pasted last (the
original, first one) matters most.

**Estimator.** Species with 30–100 records separate under plain glm (salinity
OR in the thousands for *Posidonia oceanica*, *Laminaria hyperborea*). All
one-stage fits now use `arm::bayesglm`, Cauchy(0, 2.5) (`BC_FIT=glm` restores
the plain fit). Ecosystem effects of interest move ≤ 0.03 (log-odds per SD);
all §3o tables re-run: distance 0.58 / 0.58 / 0.32, salinity 1.08 / 0.99 /
2.14, σk 1.06 / 1.40 / 0.92, T_opt 18.1 / 29.1 / 12.8 °C; scenarios 50%
−4.4 / −7.6 / −4.1, 70% −6.1 / −11.2 / −5.3 (kelp now excludes 0).
`r-arm` added to the gcbc env (pulled python 3.15 + nlopt; terra/sf unchanged).

**Species (R/12, 19 species ≥ 30 records, same model and background).**
Distance < 1 in 19/19, interval excludes 1 in 17 (not *P. australis*,
*R. mangle*). σk splits by species: positive *Z. marina* 2.27, *Z. noltii*
3.18, *S. latissima* 2.09, *L. digitata* 1.46, *L. hyperborea* 1.63, four
mangroves; negative *P. oceanica* 0.53, *E. cava* 0.63, *E. radiata* 0.54 —
which is why the seagrass and kelp ecosystem σk sits near 0. Salinity is a
region marker for species confined to salty seas (*P. oceanica* 487,
*L. hyperborea* 27, *P. australis* 21, *E. radiata* 9.5): read salinity at the
ecosystem level only. T_opt above the observed range for several mangroves
(monotone within range). Species-mean scenarios: 50% −6.8 / −6.8 / −6.8,
70% −9.6 / −10.0 / −9.5. Thinned (1 per 1° cell) refit: signs agree 19/19
distance and σk, 17/19 salinity.

**Alternatives (R/14, ten draws × 20 boots; ΔAUC paired vs main).**
exp(−D/50): ±0.003. 1/(D+1): −0.012 seagrass, −0.015 kelp. Profile of L in
exp(−D/L): best 20–50 km seagrass and mangrove, 100–200 km kelp. + log
discharge: OR 0.82* / 0.95 / 0.70* (sg / mg / kp), ΔAUC ≤ +0.003; + log
catchment area: 0.98 / 1.15 / 0.62*; other effects unchanged. σk STx / T:
mangrove σk 1.36 / 1.44, AUC identical — with S and T in the model σk vs
log K is a reparametrisation (Frisch–Waugh–Lovell): same fit, same turbidity
coefficient; only the salinity coefficient's meaning changes. No distance:
ΔAUC −0.027 / −0.029 / −0.045 (all draws < −0.017); the distance signal moves
into σk (σk OR 1.33 / 1.73 / 1.47), not salinity.

**Random forest (R/15, ranger, balanced, same data).** CV AUC 0.733 / 0.859 /
0.864 vs logistic 0.757 / 0.869 / 0.909; logistic higher in 29/30 draw ×
ecosystem pairs. Partial dependence agrees on distance (negative, all three),
kelp salinity (+), mangrove σk (+); differs on σk for seagrass and kelp (RF +)
and seagrass salinity (RF +) — RF averages the species-specific σk directions.

Outputs: `output_bgseeds/onestage_{sp_*,checks_*,rf_*}.csv`; English figures
`output_onestage/` (effects, curves, scenarios, map, sp_effects, sp_curves,
sp_maps, sp_occ, sp_scenarios); Japanese `doc/reply_figs/`. Report
`doc/report_onestage_20261208.{html,docx}` supersedes reply 4 (whose numbers
are the plain-glm run).

### 3q. Discharge in the main model; importance instead of AUC (new, 2026-12-08)

User: "流量は本モデルに入れて、AUCよりも重要度の比較をしたい". Main model now
SST + SST² + S + σk + log D + log10(discharge + 1) (discharge of the nearest
mouth, HydroRIVERS DIS_AV_CMS, rivers of ORD_FLOW ≤ 5). VIF ≤ 1.44;
r(log Q, log D) = −0.08 on the background.

**Effects (OR per SD; sg / mg / kp).** Distance 0.58 / 0.58 / 0.33; salinity
1.07 / 0.97 / 2.07*; σk 1.07 / 1.42* / 0.93; discharge 0.82* / 0.95 / 0.70*
(1 SD ≈ ×3.3 discharge); T_opt 18.2 / 28.9 / 13.0 °C. The other effects
barely move from §3p. Climate-matched background: discharge 0.87 / 0.96 / 0.77.
Species: discharge < 1 in 17/19 (interval excludes 1 in 3: *B. gymnorhiza*,
*L. hyperborea*, *U. pinnatifida*; none > 1 with an interval excluding 1);
distance < 1 in 19/19 (17 excluding 1); thinned refit keeps the discharge sign
in 18/19.

**Importance (R/16).** D² = 1 − deviance / null deviance (weighted, as fitted)
for all 32 subsets of {SST (lin + quad), S, σk, D, Q}; Shapley split; plus the
split of the gain over SST-only among the four local variables, and drop-one.
Full D² 0.185 / 0.355 / 0.536 (SST alone 0.130 / 0.277 / 0.432).
Shapley share of D² (%): SST 61 / 63 / 71; distance 27 / 22 / 18; σk 5 / 8 / 5;
salinity 4.5 / 5 / 4; discharge 1.5 / 0.2 / 1.9. Local split (% of the gain over
SST): distance 79 / 63 / 64 (ranked first in 100 / 93 / 100% of draws ×
boots); σk 12 / 36 / 5; salinity 0.5 / 1 / 22; discharge 8 / 0.6 / 10.
Salinity's 4–5% in the full split for seagrass and mangrove is variance shared
with SST (r = 0.45). Species: the top local variable is distance in 11/19, σk in
4 (*Z. noltii*, *A. marina*, *R. mangle*, *C. tagal*), salinity in 4 (the two
*Posidonia*, *L. hyperborea*, *E. radiata* — the region markers); never discharge.

**Random forest (R/15, now with discharge).** Permutation importance share
SST 33 / 51 / 54, salinity 32 / 16 / 22, distance 18 / 16 / 15, σk 12 / 14 / 6,
discharge 6 / 2 / 3. Agrees: SST first, discharge last, discharge negative in all
three (PD), plus the §3p agreements. Differs: salinity ranks much higher
(interactions / region marker). CV AUC 0.744 / 0.858 / 0.879 vs logistic
0.761 / 0.868 / 0.912 (logistic higher in 28/30).

**Alternatives (R/14, rebased on the model with Q; in-sample D² added).**
No distance: D² 0.185 → 0.147, 0.355 → 0.320, 0.536 → 0.468 (AUC −0.042 /
−0.029 / −0.025); σk takes over (1.35 / 1.75 / 1.48). 1/(D+1): kelp D² −0.041.
exp(−D/50) ≈ log D. L profile unchanged (20–50 / 20–50 / 100–200 km). No Q: D²
−0.004 / 0.000 / −0.007. Catchment area on top of discharge: the two take
opposite signs (r = 0.76) — not separable, so discharge only. σk STx / T:
mangrove σk 1.37 / 1.45.

**Scenarios (R/10).** Main = the two pathways of v5 (σk via Kd490, effective
distance), discharge held fixed — user decision 2026-12-08, after a first pass
that made a third discharge pathway the main. 30% −2.8 / −4.4 / −2.7; 50% −4.6 /
−7.6 / −4.2; 70% −6.4 / −11.4 / −5.4 (all intervals exclude 0). Pathways at
50%: σk −1.3 / −4.9* / +1.2; distance −3.3* / −2.6* / −5.4*. Sensitivity, a
third pathway lowering discharge itself, Q × (1 − f e^(−d/50)) (`SCEN$q`,
`qdecay`): alone +1.5* / +0.3 / +2.3*; added to the two, 50% −3.2 / −7.2 /
−1.9 (kelp crosses 0); discharge × (1 − f) everywhere: −0.4 / −6.3 / +2.4. It
applies a cross-sectional "fewer near big rivers" association to a flow
change, hence not in the main numbers.
Species means (two pathways): 50% −6.8 / −7.0 / −7.1; 70% −9.6 / −10.3 / −10.1.

Outputs: `output_bgseeds/onestage_imp_reps.csv` (new), all other
`onestage_*.csv` overwritten; figures `onestage_importance`,
`onestage_sp_importance` (new) in `output_onestage/` and `doc/reply_figs/`.
Report v2 leads with importance (Fig. 1), then effects, then scenarios with
the pathway table including the v5 two-pathway and no-decay rows.

### 3r. Internal review and sensitivity checks (new, 2026-12-08, `R/18_onestage_sensitivity.R`)

User asked for a three-reviewer check of the report (answers the requests?
analysis sound?). Verified OK: Shapley importance recomputed independently
(match to 6e-16), scenario code = v5 PART 7, ~140 of ~150 report numbers. Fixed:
rounding (mangrove D² 0.36 → 0.35; Table 1 seagrass distance 27 → 26%, seagrass
discharge 2 → 1.5%, mangrove σk local 36 → 35% — RUN_NOTES' 3-digit values had
been rounded twice); an untraceable "climate 19% / rivers 23% of turbidity"
(now computed in R/18); single-draw values (background n, salinity SD 5.7, r(Q,D)
≈ −0.06); prior claim limited to the four local effects.

User decision 2026-12-08: the sampling-effort proxy stays a **sensitivity
check, not in the main model**.

R/18 results (ten draws × 20 bootstraps unless noted; sg / mg / kp):

- **City** (+ log10 distance to the nearest Natural Earth populated place;
  presences median 43 km vs background ~105 km; r with log distance
  0.49–0.60). City OR 0.62 / 0.54 / 0.47*. Distance 0.58 → 0.68 / 0.58 → 0.71
  / 0.33 → 0.43, all still excluding 1. Local split with city as a fifth
  variable: city 52 / 54 / 37%, distance 36 / 28 / 36%, σk 6 / 17 / 3,
  salinity 0.4 / 0.6 / 18, discharge 6 / 0.8 / 8; distance still first among
  the four environmental variables in 100 / 90 / 98% of fits. Scenarios 50%:
  −3.1 [−5.6, −0.2] / −5.8 [−7.6, −3.6] / −1.3 [−4.4, +2.9] (kelp decline
  gone).
- **10° blocks** (bootstrap of 10° cells): intervals 1.3–3× wider; only seagrass
  discharge crosses 1 [0.68, 1.01]; distance first 100 / 85 / 96%. Scenarios
  50%: [−9.1, −0.3] / [−11.4, −4.3] / [−10.3, +1.4].
- **Background weight** ×0.25 / ×4 (prevalence assumption; full data): 50%
  −2.7 / −7.0, −4.1 / −13.3, −2.9 / −7.4. Intercept-free Σe^η (R/10 pct_occ):
  −12.4 / −25.9 / −15.6. Signs, mangrove largest, and the dominant pathway
  per group hold on every scale.
- **L = 150 km** (kelp's best L): kelp 50% −6.9 [−13.2, −1.0].
- **Mouth mismatch**: distance runs along an over-water route for 40 / 32 /
  34% of presences and ~50% of background; discharge always comes from the
  straight-line nearest mouth. Refit without those points: discharge 0.75 /
  0.84 / 0.75, distance 0.40 / 0.31 / 0.36 (signs hold).
- **Q × D interaction**: ΔD² ≤ 0.004 — no support for a discharge effect that
  fades with distance; the uniform reduction is the coherent sensitivity.
- **L profile with bayesglm**: 50 / 20 / 200 km, as the glm profile.
- **Turbidity**: R² of log Kd490 on the background: S + SST 0.22, log D +
  log Q 0.20, all four 0.40 (presences + background 0.17 / 0.18 / 0.35).

Also from the review: kelp predicted suitability is in the top 1% on sediment
coasts without kelp records (Buenos Aires, Río de la Plata, Jiangsu: no
substrate layer) → limitations paragraph; ~65% of records from Europe/Med,
N America, Australia/NZ.

Report v4: lead starts from the result and says which scenario declines
survive the checks (mangrove always; seagrass except under the uniform
discharge cut; kelp not robust); direction marks in Table 1 and Fig. 1b; new
§3 robustness table (Table 4); new §4 "changes from v5"; §5.1 (1) rewritten as
the process-separation answer; §6 methods + limitations. Figures: Fig. 1b
signs, Fig. 2 without the log-odds axis, Fig. 3 σk axis as × expected
turbidity, italics in A1/A2, species labels in A3, English titles no longer
clipped.


### 3s. Back to MaxEnt (new, 2026-12-14)

User (2026-12-14), after asking why the one-stage model had become a logistic
regression: "MaxEnt に戻して。1モデルもそれでやり直して、同じ結果でいい". The
co-author's request (one stage, distance independent, read the sign and size
of each effect) had not named an estimator; the logistic choice was ours.

**Estimator** (`R/onestage_lib.R`, `BC_FIT=maxent`, default now). maxnet with
the features fixed to the model formula — SST linear + quadratic, salinity,
σk, log D, log Q linear — instead of the automatic lqph set, so each variable
keeps one coefficient (change in log relative occurrence per coastal SD;
exp = multiplicative change, the analogue of the odds ratio). regmult 2 and
presences added to the background, both as the manuscript's maxnet calls
(the addition is done with a row-key match instead of maxnet's O(n²)
`identical()` loop; same rows). Prediction: cloglog, clamped to the training
range (maxnet defaults; `eta_of()` clamps the scenario design matrices the
same way). Importance: "deviance" = −2 Σ log density of the presences
(normalised over the background), null = 2 n log N, so D² = training gain /
log N; Shapley split as before. A one-feature model gets an all-zero dummy
column (glmnet needs two columns; first R/16 pass failed on this, rerun).
Same draws, seeds and resamples as the logistic runs (R/10 and R/18 reproduce
R/08's coefficients: max |diff| 5e-16).

**Why the coefficients are about half the logistic ones.** Not the penalty
(regmult 0.01 moves the four local effects by ≤ 0.02; only mangrove's SST
terms shrink noticeably, quadratic −1.44 → −0.95) but the presences in
the background: ~600 presences join ~1,200 background points, a third of it,
which pulls every slope toward 0. Logistic without that contamination and
MaxEnt without it (`BC_ADDSAMPLES=0`, `output_maxent_noadd/`, R/08 only) agree
in size: distance 0.53 / 0.45 / 0.45, kelp salinity 1.66, mangrove σk 1.15.
Kept the manuscript's default; relative sizes and signs do not depend on it.

**Effects** (exp(b) per coastal SD, median [95%], sg / mg / kp; R/08):
SST 1 SD from the optimum 0.41 [0.35, 0.47] / 0.39 [0.30, 0.47] / 0.11 [0.08, 0.14];
distance 0.76 [0.70, 0.81] / 0.80 [0.76, 0.84] / 0.71 [0.66, 0.76];
salinity 1.01 / 1.00 / 1.29 [1.14, 1.47]; σk 1.04 / 1.13 [1.07, 1.23] / 1.00;
discharge 0.91 [0.84, 0.997] / 0.98 / 0.88 [0.79, 0.97]. T_opt 18.5 / 29.3 /
13.2 °C. Climate-matched background, no SST: distance 0.77 / 0.84 / 0.78, kelp
salinity 1.28, mangrove salinity 0.96 (the logistic flip to 0.65 is gone).
CV AUC: this model 0.759 / 0.876 / 0.899; MaxEnt lqph (manuscript features)
0.743 / 0.864 / 0.904; logistic 0.761 / 0.868 / 0.912. Same pattern as the
logistic runs: SST largest; besides SST distance strongest in all three;
salinity only kelp, σk only mangrove; discharge small, negative.

**Species (R/12).** Distance < 1 in 19/19, interval excludes 1 in 16 (not
*P. oceanica* 0.82, *P. australis* 0.92, *C. tagal* 0.69). σk positive with
interval excluding 1: *Z. marina* 1.66, *Z. noltii* 2.01, *A. marina* 1.42,
*R. mangle* 1.55, *A. germinans* 1.46, *S. latissima* 1.68, *L. digitata*
1.51; negative: *E. cava* 0.79 (*P. oceanica* 0.81, *E. radiata* 0.92 n.s.).
Salinity again a region marker (*P. oceanica* 31, *L. hyperborea* 17, *P.
australis* 8.6, *E. radiata* 6.0). Thinned refit: same sign 19/19 distance
and salinity, 18/19 σk and discharge. Species-mean scenarios 50% −9.5 / −9.0 /
−11.3, 70% −13.4 / −12.9 / −16.0 (larger than the logistic species means).

**Scenarios (R/10; % change in mean cloglog suitability).** 30% −2.2 / −3.1 /
−2.0; 50% −3.6 / −5.2 / −3.2; 70% −5.0 [−8.0, −2.7] / −7.7 [−10.3, −5.6] /
−4.3 [−7.4, −1.2] (all exclude 0; kelp now too). Pathways at 50%: Kd490 (σk)
−1.1 / −3.3* / 0.0; distance −2.4* / −1.9* / −3.3*. Discharge pathway alone
+0.9 / +0.2 / +1.5*; added to the two, 50% −2.7 / −5.0 / −1.8 (kelp interval
crosses 0); discharge × (1 − f) everywhere −1.4 / −4.7 / +0.6. Intercept-free
Σe^η: 50% −6.2 / −8.9 / −5.2.

**Alternatives (R/14).** No distance: AUC −0.039 / −0.029 / −0.022, σk takes
over (σk 1.16 / 1.26 / 1.16). 1/(D+1): AUC −0.021 / −0.010 / −0.018. exp(−D/50) ≈ log D.
σk STx / T / raw log K: identical fits. + catchment area: kelp AUC +0.004.
**Random forest (R/15):** CV AUC 0.744 / 0.858 / 0.879, below MaxEnt in 28/30
draw × ecosystem pairs; PD directions as before.

**Sensitivity (R/18).** City: distance 0.76 → 0.83 / 0.80 → 0.88 / 0.71 →
0.77, all still excluding 1; city 0.80 / 0.83 / 0.81; distance first among the
four environmental local variables in 100 / 97 / 98%; scenarios 50% −2.5
[−4.2, −0.9] / −3.9 [−5.3, −2.5] / −1.9 [−3.2, +1.1] (kelp decline gone, as
with the logistic model). 10° blocks: distance excludes 1 everywhere; 50%
seagrass [−6.8, −0.8], mangrove [−7.8, −3.0], kelp [−7.1, +0.3]. Background
weight (for MaxEnt: intercept shifted by −log w) ×0.25 / ×4: 50% −1.3 / −5.3,
−1.9 / −7.8, −1.8 / −4.6. L = 150 km: kelp 50% −5.5 [−9.0, −1.7]. L profile
best 50 / 50 / 500 km. Refit without land-blocked routes: distance 0.66 /
0.71 / 0.75. Q × D: ΔD² ≤ 0.0004.

**Importance (R/16, Shapley split of the gain).** Training gain full model
0.22 / 0.39 / 0.66 (SST alone 0.16 / 0.32 / 0.57; D² = gain / log N 0.029 /
0.052 / 0.089). Share (%): SST 60 / 68 / 74; distance 26 / 19 / 15; σk 5 / 7 /
5; salinity 5 / 5 / 3; discharge 1.4 / 0.2 / 1.9. Local split (% of the gain
over SST): distance 79 / 65 / 63 (first in 100 / 96 / 100% of draws × boots);
σk 11 / 34 / 5; salinity 0.2 / 0.8 / 21; discharge 9 / 0.5 / 12. Species: top
local variable distance 11/19, salinity 5 (*P. oceanica*, *P. australis*,
*L. hyperborea*, *E. radiata*, *A. marina*), σk 3 (*L. digitata*, *S.
latissima*, *R. mangle*); never discharge. Practically the logistic numbers
(§3q). City check: city 51 / 48 / 35%, distance 37 / 32 / 37%, distance first
among the four environmental variables 100 / 97 / 98%. The first R/16 rerun
printed garbage after writing the CSV because the script's header was edited
while it ran (Rscript reads the file lazily) — summaries re-run from the CSV;
do not edit a script while Rscript runs it. Reply part 2 (importance, two
pages): `doc/report_part2_importance_20261214.{html,docx}`, compact figure
`onestage_importance_small.png` from R/17.

Outputs: `output_maxent/onestage_*.csv` (logistic ones stay in
`output_bgseeds/`); figures in `output_onestage/` and `doc/reply_figs/` now
MaxEnt (logistic English figures copied to `output_onestage_logistic/`).
Part 1 of the reply rewritten with these numbers (model row: MaxEnt, one per
group, features limited to linear + quadratic SST; table 1 as above; §3 AUC
compared with the manuscript's lqph MaxEnt).

**Kelp decay length and top-1% (R/19).** Under MaxEnt the exp(−D/L) profile
is best for kelp at the edge of the grid (2–500 km; deviance above the best:
150 km +11, 200 km +2.7, 500 km 0; seagrass and mangrove 50 km in every
draw), so L = 150 km is no longer "kelp's best L". R/19 adds L = 500 km with
the R/10/R/18 RNG stream (its L = 150 km numbers reproduce R/18): kelp 50%
−7.0 [−11.8, −1.8], 70% −9.1 [−16.9, −0.8] (150 km: −5.5 / −7.2). The
sand/mud coasts without kelp records left the kelp top 1% but NOT the top
10–20%: median percentile Río de la Plata 83, southern Buenos Aires 89,
Jiangsu 86 (first pass checked only the top 1% in a narrow box and wrongly
called them "gone" in report v4 v5; corrected in the short report).
Species: discharge negative in 14/19, shrunk to 0 in 4, positive in 1
(*A. germinans*, n.s.); *E. cava* distance 0.59.

**Reports.** Part 3 (scenarios, two pages, `onestage_scenarios_small.png`
from R/11) and report v4 (`doc/report_onestage_20261208.*`, dated 12-14, 20
pages in Word) now carry these numbers. v4 §4 tells the co-author what moved
from the 12-08 logistic version (signs, ranks, shares unchanged; ratios
closer to 1 and smaller scenario declines because presences join the
background — without that, distance coefficients are 2–4× larger, logistic
size). The logistic v4 HTML is kept only in the session scratchpad and git
history.

---

### 3t. Salinity, distance and discharge in one model (new, 2026-12-22, `R/20`)

Co-author (after the short report got the OK): defend having salinity,
distance and discharge together; is discharge estimable at all (storage,
evaporation, withdrawals)? `R/20` reuses R/14's data and RNG stream (main /
no_dist / no_Q reproduce R/14: 10,080 coefficients, max |diff| 5e-15).

**Correlations** (background, median of ten draws; distance and discharge
log): S–D 0.12, S–Q −0.02, D–Q −0.06; σk–D −0.46; S–SST 0.46; Q–catchment
area 0.76. All coastal cells (≤ 275 km, draw 42): S–D 0.02, S–Q −0.04, D–Q
−0.06, σk–D −0.40. VIF 1.03–1.35. Distance profile (median by band 0–10 …
100–275 km): salinity 32.4 → 31.9 PSU (flat), discharge of the nearest mouth
25 → 19 m³/s (flat), σk +0.25 → −0.31 (falls): the river signal is in σk.

**Drop-one** (× per SD, sg / mg / kp; * = 95% excludes 1). Main: D
0.76*/0.80*/0.71*, S 1.01/1.00/1.29*, σk 1.04/1.13*/1.00, Q 0.91*/0.98/0.88*.
No S: others within 0.02. No Q: within 0.01. No D: σk 1.16*/1.26*/1.16*, S
and Q unchanged. Catchment area for Q: D, S, σk unchanged; area 0.99 / 1.03 /
0.78* (kelp only). Loss of the gain beyond SST (median of the ten per-draw
ratios): no D 66 / 45 / 60%, no Q 7 / 1 / 8%, no S 0 / 0 / 22%. (Until
2026-12-22 evening these read no D 70 / 42 / 60, no S 0 / 0 / 19: a ratio of
medians, unlike every other share; corrected here, in part 4 and in the
manuscript text.) Kelp fits better with area than with Q (+14%, R/22 below).

**Discharge data** (HydroRIVERS TechDoc v1.0 §2.2; HydroATLAS TechDoc v1.0
table: "Natural Discharge", WaterGAP v2.2): long-term 1971–2000 mean,
downscaled from 0.5°; GRDC validation at 3,003 gauges R² 0.99, sMAPE 35%
(13% for ≥ 100 m³/s); larger errors in snow/glacier, wetland and arid
regions. 1 SD of log Q ≈ ×3.3. Main scenarios hold Q fixed.

Rank correlations (Spearman, background, median of ten draws) say the same:
S–D 0.07, S–Q 0.07, D–Q −0.06; σk–D −0.45; S–SST 0.52.

Reply part 4: `doc/report_part4_threevars_20261222.{html,docx}`, artifact
https://claude.ai/artifact/8f1puseHswhmCpsVunBGFo. The page file is now a
full HTML document (publish_files); the docx build takes `<main>` only.

---

**Catchment area as the sensitivity analysis (`R/22`; user decision
2026-12-22: discharge stays in the main model).** Same rows, draws and
resamples for both models; the discharge side reproduces R/10 and R/16 (max
|diff| 5e-16), the area side R/20's swap_B. sg / mg / kp, discharge → area:

| | discharge (main) | catchment area |
|---|---|---|
| river size, × per SD | 0.91* / 0.98 / 0.88* | 0.99 / 1.03 / 0.78* |
| importance beyond SST, distance | 79 / 65 / 63% | 83 / 65 / 50% |
| importance beyond SST, river size | 9 / 0.5 / 12% | 2 / 2 / 30% |
| importance beyond SST, salinity | 0 / 1 / 21% | 0 / 1 / 17% |
| distance first among the four | 100 / 96 / 100% of fits | 100 / 97 / 90% |
| 50% regulation | −3.6 / −5.2 / −3.2 | −3.4 / −5.0 / −3.1 |
| 70% regulation | −5.0 / −7.7 / −4.3 | −4.8 / −7.2 / −4.2 |
| spatial-block CV AUC | 0.759 / 0.876 / 0.899 | 0.752 / 0.879 / 0.905 |

Unchanged: distance first, the other effects, the scenarios (all still exclude
0). Changed: the river-size effect. Kelp: stronger with area and second in
importance ahead of salinity (gain beyond SST +14% [5, 30], AUC +0.003 to
+0.010 in every draw). Seagrass: gone (AUC −0.009 to −0.002). So "fewer near
big rivers" is robust for kelp only; write the seagrass one as dependent on
the measure of river size, and the sediment reading for kelp first.

---

### 3u. Salinity from river size and distance together (new, `R/24`, 2026-12-23)

Co-author: the relation may be one-to-two, S = b0 + b1·B + b2·log D, or log S.
Coastal background, median over ten draws (n ≈ 1,190); SD of S = 5.70 PSU.

| model | R² | RMSE (PSU) |
|---|---|---|
| S ~ discharge + log D | 0.025 | 5.64 |
| S ~ catchment area + log D | 0.016 | 5.65 |
| log S ~ discharge + log D | 0.015 (log scale) | 5.81 (back-transformed) |
| log S ~ catchment area + log D | 0.013 (log scale) | 5.83 (back-transformed) |

Signs as expected: log D +1.3 PSU per tenfold distance (all draws p < 0.01),
discharge −0.7 PSU per 1,000 m³/s (negative in 10/10 draws, p < 0.05 in 9),
catchment area unclear (8/10 negative). p-values ignore spatial autocorrelation.
log B, B × log D, < 50 km from a mouth, S ≥ 20 only: R² ≤ 0.03 (medians).
Salinity follows the sea region instead: the mean of the other points in the
same 10° block predicts it with R² 0.85, RMSE 2.3 PSU; within blocks B and
log D explain 3% of what is left. Baltic: observed 6.5, fitted 31.7 PSU.
So the pair adds no hidden collinearity (VIF of S on the two ≈ 1.03).

**Other models (user, `R/25`).** Predicting S; R² in sample / in 10-fold CV
(medians of ten draws). CV leaves out whole 10° blocks, except * = random points.

| model | R² | R² (CV) | RMSE (CV) |
|---|---|---|---|
| Q + log D | 0.025 | 0.01 | 5.74 |
| Q + D (D itself) | 0.024 | 0.01 | 5.74 |
| A + D | 0.012 | 0.00 | 5.75 |
| Q + 1/(D+1); Q + exp(−D/50) | 0.016; 0.020 | 0.00; 0.01 | 5.76 |
| b0 − b1·Q^β·exp(−D/L), β and L searched | 0.019 | 0.00 | 5.73 |
| GAM te(log Q, log D) | 0.043 | 0.01 | 5.76 |
| random forest Q, A, D | 0.72 | 0.03 | 5.66 |
| all rivers, log Σ Q·exp(−d/L), L = 100–200 km | 0.061 | 0.05 | 5.59 |
| smooth surface of latitude and longitude* | 0.90 | 0.88 | 2.10 |
| surface + Q + D* (or log D) | 0.90 | 0.87 | 2.10 |

The random forest only memorises places (Q and A identify the nearest river):
nothing is left in a new region. Table and scatter plots of four of the models
(`doc/reply_figs/onestage_sal_models.png`) are section 8 of the reply. log S ~ B + D: R² 0.01 (log scale).

## 4. Departures from v5

| quantity | v5 (manuscript) | v5 code, this server | revision (cap 100) |
|---|---|---|---|
| records after depth filter (sg / mg / kp) | — | 666 / 706 / 404 | 593 / 706 / 504 |
| records in bc_analysis.rds (sg / mg / kp) | 777 / 808 / 455 | same | + 1,388 *E. cava* before cap |
| CV AUC seagrass | 0.611 ± 0.104 | 0.655 | 0.675 ± 0.082 |
| CV AUC mangrove | 0.687 ± 0.045 | 0.700 | 0.689 ± 0.050 |
| CV AUC kelp | 0.749 ± 0.014 | 0.719 | 0.697 ± 0.079 |
| Stage 1 AUC (sg / mg / kp) | 0.834 / 0.880 / 0.914 | 0.804 / 0.816 / 0.907 | 0.793 / 0.816 / 0.891 |
| mangrove distance importance* | 47.4% (30.0–78.2) | 52.3% (12.1–75.7) | 56.4% (11.5–75.4) |
| kelp salinity / distance* | 68.8 / 24.6% | 61.9 / 16.9% | 52.0 / 37.3% |
| seagrass sal / dist / turb* | 15.4 / 14.7 / 13.4% | 11.1 / 13.6 / 7.2% | 13.8 / 14.2 / 7.7% |
| river size* | area 0.3–3.3% | area 1.5–3.5% | discharge 1.6–2.5% |
| median distance mg / kp / sg (km) | 31.8 / 33.0 / 43.7 | 28.5 / 32.0 / 38.6 | 28.5 / 33.2 / 39.7 |
| occupancy at mouth mg / sg / kp | 0.98 / 0.81 / 0.48 | — | ≈ 0.99 / 0.80 / 0.56 |
| 0.50 crossing mg / sg | 21 km / 17 km | — | ≈ 25 km / 16 km |
| 70% regulation sg / mg / kp | −8.3 / −6.0 / −3.1% | −6.5 / −7.7 / −3.0% (bug) | −10.1 / −12.1 / −5.7% |
| kelp climate | 11.9 ± 4.2 °C, \|lat\| 49.7° | (as v5) | 13.3 ± 4.6 °C, \|lat\| 44.9° |

\* median (IQR) across thinned species models (FigSp1). Occupancy values are
read off FigD4.

What the revision itself changed (column 2 → 3): kelp, through *E. cava* (more
distance, less salinity); the regulation effects, through the bug fix; and the
river-size row, through area → discharge. Seagrass and mangrove otherwise
move within noise.

---

## 5. Open decisions

- [x] `DIST_VAR` — keep `log_dist` (§3b)
- [x] River-size claim stands, now on discharge (§3c)
- [x] Kelp group — per-species cap 100, caps 200 and none as sensitivity (§3f)
- [x] Scenario distance pathway — fixed (§3e)
- [ ] **One environment for all manuscript numbers** (§3g — cause now known:
      terra version changes the background draw). Recommend terra 1.9.50 here;
      or rerun the revision under terra 1.8.86 to keep v5's draw. Not a mix.
- [x] **σk definition**: ST (log Kd490 ~ S + SST) main; T as sensitivity;
      STx dropped (cannot represent decay; §3n). Regulation as the ST–T range.
- [x] **Stage-2 variable set**: struct (S, σk, D) adopted 2026-10-30 and made
      the default; current (S, Kd490, D, Q) kept as sensitivity (`BC_FEAT=current`).
      Main outputs in `output/` (seed 42); the previous current-set run is in
      `output_current_cap100/`. Figure comparison with v5 in the report.
- [x] **Report headline numbers over several background draws** — done for
      ten draws (§3m); quote medians and ranges.
- [x] **Main design: one-stage logistic** (2026-12-08, §3o). Two-stage MaxEnt
      kept as the comparison. Scenario numbers become ecosystem-level.
- [x] Species-level outputs rebuilt one-stage (§3p).
- [x] Report rewritten one-stage, effects first (§3p).
- [x] Discharge in the main model (user, 2026-12-08, §3q).
- [x] **Discharge pathway in the scenarios** (user, 2026-12-08): main = v5's two
      pathways, discharge held fixed; the discharge pathway (with and without
      decay) reported as sensitivity (§3q).
- [x] **River-size measure** (user, 2026-12-22): discharge in the main model,
      catchment area as the sensitivity analysis (§3t, `R/22`).
- [x] **Sampling-effort proxy** (distance to nearest populated place): sensitivity
      only, not in the main model (user, 2026-12-08, §3r).
- [ ] Optional, offered to the co-author: catchment land use from RiverATLAS;
      latitude-matched comparisons (seagrass vs mangrove 0–30°, seagrass vs kelp
      30–60°); *S. muticum*; a substrate layer for kelp.
- [ ] **Soften the one-stage claim** (§3h): "about twice", with both
      permutation and drop-variable intervals.
- [ ] Response letter: disclose the scenario bug and the corrected regulation
      effects (§3e)
- [x] Taxonomy table (Supplementary Table S1) — regenerated,
      `data/TableS1_taxa_revised.csv` (§3m)
- [ ] **RiverATLAS not implemented.** Unchanged judgement: discharge covers
      the substance. The one hint that composition might matter is the mangrove
      `both` row (§3c); revisit only if a reviewer presses it.
- [ ] *Sargassum* not added (decided 2026-10-28): too speciose and too tropical.
      *S. muticum* as a single widespread introduced species remains an option.

---

## 6. Manuscript sections to update once results are in

| section | what changes |
|---|---|
| Methods — predictors | catchment area → discharge, with the rationale; catchment area as sensitivity (§3t) |
| Results / Supplementary — river size | sensitivity table discharge vs catchment area (§3t); "fewer near big rivers" claimed for kelp only |
| Methods — distance | functional form selected rather than assumed; resolves the inconsistency with the scenario model |
| Methods — taxa | *Ecklonia cava* complex, Akita et al. (2020), the GBIF backbone limitation, and the per-species cap |
| Methods — scenarios | the distance pathway now actually enters the prediction |
| Results — importance | every number, from the FEAT change and the cap |
| Results — scenarios | regulation effects ~1.5–2× larger; FigSc3 no longer flat |
| Results — new paragraph | turbidity decomposition |
| Discussion — turbidity | replace "hard to interpret" hedging with the measured split |
| Methods — model | one-stage weighted logistic (SST + SST², S, σk, log D, log Q), standardised; bootstrap of 1° cells × ten background draws |
| Methods — importance | Shapley split of D² over all variable subsets; local split beyond SST (§3q) |
| Results — importance | Shapley shares (Fig. importance) replace the MaxEnt permutation importance (§3q) |
| Results — effects | odds ratios per coastal SD (§3o, §3q), effect figure + response curves |
| Results — scenarios (one-stage) | ecosystem-level % change with 95% intervals; v5 two-pathway split; discharge pathway as sensitivity (§3q) |
| Discussion — design | one-stage comparison as evidence, with intervals (§3h); "about twice", not "collapses" |
| Kelp characterisation | "cool-temperate to subpolar" → temperate to subpolar (13.3 ± 4.6 °C) |
| Supplementary | Table S1 regenerated; TabS_* and FigR1/FigR2 added; cap sensitivity table |
| References | Akita et al. 2020 *Phycologia* 59:330–339; Freckleton 2002 *J. Anim. Ecol.* 71:542–545 |

Citation numbering is first-appearance order (Nature style) — renumber after
the text settles, not before.
