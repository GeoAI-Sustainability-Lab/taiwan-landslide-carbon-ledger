# Changelog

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
