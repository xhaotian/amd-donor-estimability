# Donor structure and model estimability in age-related macular degeneration

This analysis compares the donor populations available for each contrast and the statistical support for expression differences. It starts with deposited counts, fixed retinal cluster assignments and the deposited choroidal cell annotations. It does not reconstruct the historical clustering graph. Retinal cluster 7 was selected after inspection of the disease distributions. The group coefficient for that cluster cannot separate disease from reported sex.

## Inputs

Extract `Analysis_Code.zip` and the companion `Reference_Data.zip` into the same empty directory. The latter supplies a `reference/` directory alongside `run.sh`:

- `nuclei.tsv.gz`: nucleus identifier, donor, disease group and fixed Leiden assignment (leiden_r05). Repeated barcodes are distinguished by occurrence.
- `retina.tsv`: reported sex and age by donor.
- `source_link.tsv`: crosswalk to the numbered retinas in Supplementary Table 3 of Kuchroo et al. (doi:10.1038/s41467-023-37025-7). The distinct counts used to link donors are the deposited totals before additional filtering.

Place the six public inputs in a separate directory. `inputs.sha256` lists their exact local filenames and the checksums for these inputs and the three reference files. The retinal counts, genes and sample annotations come from GEO GSE221042. The choroidal metadata, normalized expression matrix and raw counts archive come from GSE183320. Use the complete RAW tar archive containing the per-donor counts, named `GSE183320_RAW_https8.tar` locally; do not repack it. Filenames are local basenames, not URLs.

## Running the analysis

Tested on Linux with Python 3.13, pandas 2.3.3, NumPy 2.4.2 and SciPy 1.17.1. The donor models used Python 3.13, pandas 2.3.3, NumPy 2.4.4 and PyDESeq2 0.5.4. Set absolute paths to the two interpreters; they can be the same if dependencies are compatible.

```sh
GEO_DIR=/path/to/public/files PYTHON=/path/to/python MODEL_PYTHON=/path/to/model/python bash run.sh
```

Use a fresh directory for each run. The command stops if `rebuild/` exists. Input checksums are checked as the corresponding files are used. The full expression matrices are processed in blocks.

## Scientific outputs

Scripts are in `scripts/`. All tabular outputs are tab-separated; `.gz` denotes gzip compression. The two output directories are `rebuild/` and `tables/`.

1. `rebuild.py` applies retinal quality filters, checks nucleus and cell identities, aggregates counts, and produces donor support, the nucleus-level diagnostic and paired contrasts for all four exploratory modules. These raw-count scores may reflect differences in library size or RNA content.
2. `choroid_diagnostics.py` matches features between the count and normalized matrices and computes the cell-level comparisons. The additional choriocapillaris comparison uses the eligible donors only.
3. `omission.py` writes `rebuild/omission_all_features.tsv.gz` (51 donor sets × 38,120 features), `omission_families.tsv` and the 26-row `omission_targets.tsv`. Differences are case minus control means of log2(CPM + 1). They are not fitted model coefficients. Inference is omitted when only one case remains.
4. `models.py` fits one model per distinct eligible donor set. The selection plans and results are under `rebuild/fits/`. A small-sample dispersion warning may occur in the five-donor analysis. Neither a skipped fit nor a missing statistic is a negative test.
5. `results.py` joins diagnostic and model statistics by feature and summarizes donor eligibility, model denominators, primary coefficients and sensitivity to individual donors in `tables/`. The definitions of the joined feature tables and model fields are in the statistical results archive. Adjustments apply within each analysis and donor set, not across cell types or thresholds.
