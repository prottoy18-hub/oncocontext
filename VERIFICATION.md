# Verification

The repository includes tests for Fisher and CMH association calculations, symmetric likelihood-ratio estimates, multiplicity correction, panel coverage, patient selection, gene aliases and classification thresholds. The synthetic fixture contains three simulated cohorts, 84 cohort-specific pairs and six estimators per pair. `verify_release.py` checks release file fingerprints, pair-table structure, the explorer payload, summary, required page structure and optional fresh-run results. It also supports external processed input and reference directories for historical reproduction.

## Scope

- CI targets Windows and Ubuntu with Python 3.12 and 3.13.
- A synthetic test run verifies software behavior; it is not biological validation.
- The renderer exports 600 DPI PNG, editable SVG, PDF and plot source tables. No confidence intervals are inferred from connected estimates.
- The explorer reads stored result tables without computing new statistical estimates. JavaScript provides cohort charts, layer and cohort effect plots, filtering and export. Exact cohort counts remain visible without JavaScript. The `--html` option verifies an independently rendered page against the selected result tables.
- External cohort reconstruction and source-data access are distinct from software reproducibility. See `data/DATA_NOTICE.md` and `data/provenance.json`.
