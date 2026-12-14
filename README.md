# OncoContext

**Context-sensitive auditing of somatic mutation associations**

OncoContext evaluates how mutation co-occurrence and mutual exclusivity change after accounting for repeated patient sampling, assay-panel coverage, mutation burden and tumour subtype. It provides pair-level statistics, cohort comparisons and an offline interactive explorer. It is a research method, not a diagnostic or causal synthetic-lethality inference system.

[Interactive methods example](docs/index.html) · [Data sources and terms](data/DATA_NOTICE.md)

## Worked example

The example uses simulated inputs and fictional gene identifiers. It illustrates the calculation and comparison of association estimates; it does not present breast cancer findings.

![Worked example of mutation association analysis](figures/overview.png)

*Figure 1. Simulated sample composition, significant-pair counts by estimator, pair effect estimates and shared significant pairs. Open markers in panel c indicate nonsignificant estimates; connecting lines compare point estimates, not confidence intervals.*

[Example cross-cohort association profiles](figures/replicated_pairs.png)

## Installation and example

Python 3.12 or 3.13 is required.

```sh
python -m pip install .
oncocontext demo --out my-demo
```

The worked example contains 84 pair records across three independently simulated cohorts. All identifiers and mutations are fictional and no biological findings may be inferred from this example. The output directory must be new or empty.

## Analyse external cohorts

```sh
oncocontext run --data /path/to/processed-input --out my-audit
```

The input directory requires:

| File | Required fields |
|---|---|
| `panel_definitions.json` | Panel IDs mapped to lists of `entrez_id`, `hugo_symbol` objects |
| `pairs.csv` | `study_id`, `g1`, `g2` |
| `cohorts/<study_id>_samples.csv` | `SAMPLE_ID`, `PATIENT_ID`, `PANEL_ID`, `SUBTYPE_HARM`, `is_primary_rank`, `TOTAL_MUT_GENES` |
| `cohorts/<study_id>_driver_mutations.csv` | `SAMPLE_ID`, `CANON_SYMBOL`, `CANON_ENTREZ` |

The samples table represents sequenced samples, including mutation-negative samples. `is_primary_rank` determines deduplication priority; sample ID is the deterministic tie-breaker. Sample IDs must be unique and mutation rows must refer to known samples. `WXS` denotes coverage of the entire declared panel-union universe. Mutation inputs must contain qualifying somatic variants; OncoContext does not perform variant calling or raw-data harmonization. The synthetic files in `src/oncocontext/data/` illustrate the schema. `python scripts/generate_synthetic.py --out new-fixture` regenerates the independent simulation with its fixed seed.

## Analytical audit

All tests are cohort-local. The pair set is defined by the input pair list; this is not a genome-wide discovery scan. BH correction is performed separately for each cohort and layer over estimable p-values. Significance is q ≤ 0.05. Missing values are not significant evidence; non-estimable pairs are marked explicitly.

| Layer | Estimator and population |
|---|---|
| Naive | Two-sided Fisher exact test across sequenced samples, uncovered genes treated as absent (deliberately naive baseline). |
| Deduplicated | Same test after selecting one sample per patient. |
| Panel masked | Fisher test restricted to patients whose selected sample covers both genes. |
| Burden | Symmetric logistic likelihood-ratio test conditional on log(1 + number of other mutated genes in the measured panel union). |
| Subtype / joint | CMH common-odds-ratio test and symmetric logistic likelihood-ratio test conditional on burden and subtype indicators, both restricted to known subtype. |

The logistic model is fitted in both orientations (A as outcome and B as predictor, and conversely). Each orientation compares a covariate-only null against the model including the partner mutation. The mean of the two likelihood-ratio statistics is evaluated against chi-square with one degree of freedom; this is a **working asymptotic approximation**, not a newly calibrated test. The two directional p-values are retained. The mean directional log2 odds ratio summarizes effect direction/magnitude and is not a causal effect. Numerical coefficients are constrained to [-40, 40] on the natural-log scale for likelihood evaluation, and reported log2 ORs are capped at ±8 (OR 1/256 to 256); boundary or separation-related estimates are flagged rather than reported as extreme finite biological effects. Fisher effects use a 0.5 correction if any cell is zero; CMH uses the uncorrected Mantel–Haenszel common OR, bounded for display. CMH uses the uncorrected score statistic without continuity correction. All logistic fits use compressed identical observations and a projected-gradient stationarity check. No confidence intervals are implied by the connected marks in the figures.

Subtype fields are user-defined harmonized categories, not a single uniform subtype measurement across cohorts. Unknown/NC/Unk/ND values are excluded from the two subtype-adjusted layers. Matched-subset Fisher and burden-only models are retained to help distinguish restriction to known subtype from covariate adjustment. The burden covariate excludes the two tested genes, but is a count of mutated genes, **not** a normalized mutations/Mb TMB estimate; panel size and gene length remain limitations.

### Operational classification

`audit_category` is an ordered descriptive decision rule, not a ground-truth label. Non-estimable layers take priority. Among estimable pairs, loss of significance or direction reversal from naive to deduplicated is classified as Multi-Sample Inflated; a change at masking (including rescue) is Panel-Coverage Sensitive; otherwise masked-significant pairs losing significance or changing direction under burden and/or CMH are labelled Burden-Driven, Subtype-Confounded, or Burden & Subtype Sensitive. If only the joint estimate changes, the label is Jointly Attenuated. Robust means significant and direction-consistent in all six estimates. Other trajectories and masked-nonsignificant pairs are explicitly separate. These labels can reflect sample restriction, power, multiple testing or correlated predictors rather than mechanism. Matched-subset significance-change flags provide supplementary diagnostics, not causal attribution.

Cross-cohort replication counts the intersection of estimable pairs significant in both cohorts with the same sign, and separately reports opposite signs and the significant union. It is a descriptive comparison of within-cohort tests, not meta-analysis or independent prospective validation.


## Outputs

- `pairs.csv`: pair-level effect estimates, p/q values, denominators, flags and audit categories.
- `replication.csv`: cross-cohort comparisons and shared significant pairs by layer.
- `summary.json`: input integrity, significance and category summaries.
- `figures/`: 600 DPI PNG, editable SVG, PDF and corresponding source tables.
- `docs/index.html`: self-contained methods explorer with cohort composition and significance-count charts, labelled layer and cohort effect plots, exact estimates, filters, pagination, dual themes and CSV export.

The included figures and explorer use only simulated data. The figure renderer accepts three-cohort result sets; the analysis command accepts external processed cohorts independently of rendering. Open the HTML locally or serve `docs/` through a static web server.

## Verification

```sh
python -m pip install ".[test]"
python -m pytest -q
oncocontext demo --out verification-demo
python verify_release.py --results verification-demo
python render.py --results verification-demo --figures verification-figures --html verification-docs/index.html
python verify_release.py --results verification-demo --html verification-docs/index.html
```

Real-cohort reproduction requires the external processed snapshot. `data/provenance.json` records its SHA-256 input fingerprints and upstream source identifiers. The original raw-to-processed notebook is not part of this distribution; downloading upstream studies alone does not recreate the exact inputs. See [data sources and terms](data/DATA_NOTICE.md).

## Citation and licence

See [CITATION.cff](CITATION.cff). OncoContext uses established Fisher, Benjamini–Hochberg, Cochran–Mantel–Haenszel and logistic-regression methods. DISCOVER (Canisius, Martens & Wessels, *Genome Biology* 2016, [doi:10.1186/s13059-016-1114-x](https://doi.org/10.1186/s13059-016-1114-x)) is an antecedent for accounting for heterogeneous alteration rates. OncoContext does not reimplement DISCOVER or claim superiority over it.

The original software and independent synthetic demonstration are distributed under the [MIT licence](LICENSE). Third-party study data and derived research databases are not included or licensed by this repository.
