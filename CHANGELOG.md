# Changelog

## v1.2.1 — 2026-12-16 (documentation added after the release)

- README and CITATION.cff: Zenodo DOI of v1.2.1 (10.5281/zenodo.25286536).

## v1.2.1 — 2026-12-16

Figures only: the code of the analysis, the results and the tables are those of v1.2.0.

- `src/s21_figures.py`: Fig. 1a frames only the window of the case site of Fig. 7 (Fig. 4 carries its own coordinates); Fig. 2
  is re-drawn with boxes of one size and short noun labels (the symbols in the boxes are defined in the figure legend of the
  paper). The other figures that the script writes are pixel-identical to v1.2.0.
- `figures/`: `Fig1_maps_area` and `Fig2_workflow_schematic` (PNG and PDF); `layout_check_main.json`.

## v1.2.0 — 2026-12-16 (documentation added after the release)

- README and CITATION.cff: Zenodo DOI of v1.2.0 (10.5281/zenodo.25273067).

## v1.2.0 — 2026-12-16

The annual ledger is unchanged from v1.1.0: `ledger_annual.csv`, `ledger_breakdown.csv`, `ledger_by_first_failure_year.csv`
and `map_loss_0p05deg.csv` are identical, as is the per-cell ledger that `s08_ledger.py` writes to the run folder
(`cells_ledger.parquet`); every entry that `ledger_summary.json`, `parameters.json` and `bootstrap.npz` held in v1.1.0 has the
same value, and the three files gain the entries listed below.

- `src/s08_ledger.py`
  - Seven further alternative settings on the composition of the samples behind the parameters (settings 13–19 of the paper):
    pre-failure relative biomass from cells first failing 2011–2023 or 2024–2025, and from canopy-height images taken up to or
    more than 5 yr before the pre-event image; recovery rate from cells failing in 2009 or in the other years; recovery rate
    estimated within each tree-cover class.
  - `ledger_summary.json`: for every setting the share of 2009 and of the four largest years; bootstrap intervals of these
    shares; the central loss and re-accumulation on cells with tree cover 2000 >= 30 % and below (`central_by_tc30`), for the
    comparison with the stand-average setting on the same cells; the loss of the cohort first failing in 2009 by year of loss;
    the loss by scar-size class when each event is classed by the largest polygon of its own catalogue year; intervals of the
    forward run after 2025 (`projection_deficit_ci`).
  - `bootstrap.npz`: unrecovered stock in 2040, 2050 and 2075 and the year of halving for every replicate.
  - `parameters.json`: `k_specs/*/TREE3`, the pooled recovery rate of the three tree groups for every regression setting
    (`ALL` pools the four groups, including bamboo on scars of every size).
- `src/s09_tables.py`
  - `support_stats.json`: the recovery statistics of the bamboo group are taken on the cells of the rate regression (scars
    < 30 ha), as in `recovery_bins.csv`; `rate_sample` describes the cells of the rate regression (154 607 cells; share that
    failed in 2009); the GEDI entry gains the number of scar footprints on slopes < 10° and the canopy height at scar footprints
    where the height image postdates the post-event image of the last failure.
  - `gedi_scar_agbd_by_age_slope.csv`: two columns added (`chm_post`, `n_chm_post`); the height in column `chm` of the classes
    up to 10 yr after failure is mostly from images taken before the failure and should not be read as post-failure height.
- `src/s14_nfi3_check.py`: `nfi3_check.csv` gains the groups first failing 2011–2023 and 2024–2025 (four rows; the ten rows of
  v1.1.0 are unchanged).
- `src/checks/supporting_checks.py`: event areas at the cut points of the tree-cover classes (the classes include their upper
  bound, so the closed-canopy classes are > 75 %), catalogue areas for 2010–2024 and 2009–2024, and the interval between the
  canopy-height image and the pre-event image of the first failure with the pre-failure relative biomass by interval class.
- `src/checks/inventory_methods.py`: removals under the 20-year linear recovery of the example for the amount above the
  background level and for the whole loss of the natural-disturbance years, the statistics for every bootstrap replicate, the
  2009 cohort by year of loss, and the stand-average comparison on the same cells.
- `src/s21_figures.py`, `src/s22_case_sites.py`: Fig. 8 with the nineteen settings, Fig. 2 with their number, Fig. 4f with the
  axis label "Living-biomass loss"; the other figures are unchanged.
- README: source of the CHMv2 product updated to the journal article (Brandt et al. 2026, Scientific Data 13:1613).

## v1.1.0 — 2026-12-16 (documentation added after the release)

- README and CITATION.cff: Zenodo DOI of v1.1.0 (10.5281/zenodo.25247550).

## v1.1.0 — 2026-12-16

The annual ledger is unchanged from v1.0.0: `ledger_annual.csv`, `ledger_breakdown.csv`, `ledger_summary.json`, `parameters.json`
and `bootstrap.npz` are identical, and so are all other files in `results/` except the five named below.

- `src/s09_tables.py`
  - Canopy height by the state of the official annual map (`chm_by_official_state.csv`): three classes of the map fraction of a
    cell (>= 0.5 mapped as landslide, 0.1–0.5, < 0.1 not mapped) for the image years 2017, 2018 and 2019, and pooled rows that are
    the pool of the three yearly rows.
  - Catalogue against the annual maps (`catalogue_vs_annual_map.csv`): "same or next year" is counted cell by cell (a cell counts
    when either map shows it as landslide), with the counts written beside the shares.
  - `support_stats.json`: `chm_by_state_pooled` holds the three classes above; `catalogue_vs_annual_map` replaces
    `agreement_weighted` and `mapped_before_weighted` (the weighted mean of the larger of the two yearly shares is no longer
    written); the binned regression `gedi/lin_binned_lt10deg` follows the closed lowest height class below.
  - GEDI biomass density by canopy height and slope (`gedi_agbd_by_height_slope_BL.csv`): the lowest height class is closed at
    zero, [0, 2] m, so footprints with a canopy height of exactly 0 m are included.
- `src/s21_figures.py`, `src/s22_case_sites.py`, new `src/figcheck.py`: the figures as they appear in the paper (full-width figures
  at 176 mm, all text at least 8 pt, panel titles above and legends below the panels, Fig. 7 with the four images in a 2 × 2 grid,
  Fig. 8 with short grouped setting names, Fig. S3 with the closed lowest height class), each passing the automated layout check;
  `results/case_stats.json` gains the number of cells in the light mask of Fig. 7 and is otherwise unchanged.
- New `src/checks/`: `subcell_overlap.py` and `subcell_ledger.py` (repeat failures tracked on the 6 m sub-grid and the ledger
  recomputed on the sub-cells), `supporting_checks.py` (supporting quantities quoted in the paper) and `inventory_methods.py`
  (annual losses against the natural-disturbance statistics of the example in the 2019 Refinement to the 2006 IPCC Guidelines);
  their output is in `results/checks/`.
- `figures/`: all figures replaced by the output of the scripts above, with `layout_check_main.json` and `layout_check_cases.json`.
- README: the pre-failure relative biomass and the recovery are described as estimates from image-dated canopy heights of the
  CHMv2 product; layout, pipeline and script tables extended with `src/checks/`; the DOI badge and the citation point to the
  concept DOI, which resolves to the latest version.

## v1.0.0 — 2026-11-19 (documentation added after the release)

- README and CITATION.cff: Zenodo DOI of v1.0.0 (10.5281/zenodo.24350620) and the concept DOI for all versions (10.5281/zenodo.24350619).

## v1.0.0 — 2026-11-19

- First release: data-preparation scripts, analysis pipeline (catalogue rasterisation, cell table, relative canopy height,
  pre-failure relative biomass, recovery rates, annual ledger 2004–2025 with block bootstrap and twelve alternative settings,
  independent checks with the third-inventory photo points, the official annual landslide maps and GEDI L4A), results tables and
  Figures 1–8 and S1–S4.
