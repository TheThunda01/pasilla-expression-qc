# Pasilla expression QC

**Which library changes the sample plot most when left out?** In these seven fruit-fly RNA sequencing libraries, both normalization methods point to `treated1`. Its [omission residual](results/leave_one_out_stability.csv) was 0.233 with total-count normalization and 0.219 with median-ratio normalization. Larger residuals mean the six remaining samples moved more after alignment.

**Why the label matters.** The article and the package disagree about the numbers of treated and untreated samples. The [archive comparison](data/README.md#what-the-archive-totals-establish) found an exact total for each of the three single-read libraries, including `treated1`. None of the four paired totals matched exactly. The analysis keeps the supplied labels.

![Ranked comparison of omission residuals. Removing treated1 gives 0.233 for total-count normalization and 0.219 for median-ratio normalization.](docs/figures/omission-comparison.svg)

Each row compares the two normalization methods after the same library is omitted. Points farther right mark a larger change in the positions of the six remaining samples. [Inspect the values](results/leave_one_out_stability.csv)

[Run the analysis](#quick-start) · [Explore individual samples](docs/sample-explorer.md) · [Read the methods](docs/methods.md) · [Portfolio guide](https://github.com/TheThunda01/TheThunda01/blob/main/PROJECT_GUIDE.md)

## Why this project

The Bioconductor [`pasilla` package](https://bioconductor.org/packages/release/data/experiment/html/pasilla.html) supplies gene counts for three treated and four untreated samples, with single-read and paired-end libraries. Each count records assignments to a gene. The repository includes the published count matrix, annotation, and upstream package description. Both the analysis and the result audit require a single manifest entry for each analysis input and verify the listed file sizes and SHA-256 hashes. [Data provenance and licenses](data/README.md)

## What it does

- Validate the count matrix and align the sample annotation by identifier rather than row order.
- Compare count-table totals, zero fractions, and numbers of detected genes across samples.
- Inspect counts for each condition/read-type combination and the rank (number of independent columns) of an additive design matrix that encodes the annotations.
- View sample principal component analysis (PCA), a summary of major directions of variation, on $`\log_2(\mathrm{CPM}+1)`$. CPM means counts per million supplied assignments; color marks condition and shape marks read type.
- Compare that view with PCA on $`\log_2(\text{count}+1)`$, using the same genes in both analyses.
- Compare total-count and median-ratio normalization with the same reference depth and logarithm offset, then inspect the resulting sample distances and correlations.
- Refit both normalized PCA views after leaving out each sample, and quantify how much the remaining sample geometry changes.
- Inspect numeric outputs, input fingerprints, and the exact analysis settings.

The Python scripts independently implement normalization formulas and matrix transformations, compute PCA using singular value decomposition (SVD), and plot changes in sample geometry. Input checks and tests help readers reproduce the calculations and trace failures. The analysis does not run DESeq2, estimate gene-level differential expression, or test alternative splicing. [Methods and limitations](docs/methods.md) give the formulas; [source notes](docs/source-notes.md) distinguish the original literature, current software documentation, and this implementation.

The separate `audit_results.py` command checks completeness, source fingerprints, sample labels, and byte-level consistency of a result package. It does not rerun the statistics or resolve source-label uncertainty.

## Quick start

Use Python 3.12. From this repository's root:

```sh
python -m venv .venv
# macOS/Linux:
source .venv/bin/activate
# Windows PowerShell instead: .venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python analysis.py --out my-results
```

The last command writes `my-results/`, preserving the included example outputs in `results/`. Keep output folders separate from the input folder. The GitHub Actions workflow defines continuous integration (CI) checks; consult a hosted run to see whether those checks passed.

Check the committed result package with:

```sh
python audit_results.py verify --manifest audits/example-artifacts.json
```

### Compare a numerical rerun

For a numerical rerun comparison, keep the original directory intact:

```sh
python analysis.py --out my-results
python compare_results.py results my-results --report my-comparison.json
```

The comparator reports exact schema/identity mismatches and finite numeric differences beyond the declared tolerance. Exit status 0 means agreement, 1 means differences, and 2 means an invalid invocation or report-writing error.

## Example results

[Read the example report](results/report.md), or open the [sample QC table](results/sample_qc.csv) and [machine-readable summary](results/summary.json).

![Normalization comparison with common reference scale](results/normalization_comparison.png)

The analysis begins with 14,599 genes and seven samples. It retains 8,148 genes with at least 10 counts in at least three samples for every PCA view. Count-table totals and zero fractions use all genes. These are declared exploratory settings, not universal thresholds for accepting an experiment.

The normalization comparison estimates relative scale in two ways: from each sample's total counts, and from median log ratios across the 9,063 genes positive in every sample. Both use a reference depth of about 12.46 million counts before applying $`\log_2(\text{normalized count}+1)`$. That common scale matters: changing the overall count scale while keeping a $`+1`$ offset can itself change low-count relationships.

In the included run, median-ratio/total-count size-factor ratios range from **0.947 to 1.086**. The two-dimensional PCA configurations have a normalized Procrustes residual of **0.0548**: the remaining shape difference after aligning position, scale, rotation, and reflection. These numbers describe sensitivity; they do not identify a winning normalization method.

Omitting `treated1` produces the largest change in the two-dimensional configuration under both normalizations (residuals **0.2330** and **0.2187**, respectively). That is a reason to understand its influence, not a reason to discard it. With only seven samples, this exercise cannot distinguish experimental heterogeneity from a sample-quality problem. See the [full report](results/report.md) for every omission and the [methods](docs/methods.md) for what is held fixed.

PCA summarizes the chosen transformed matrices. Clusters and separation do not establish statistical significance or identify whether condition, library preparation, or another factor caused a pattern. The plots label read type because it differs among samples. The analysis retains every sample regardless of its position on a plot.

### Follow a sample across the summaries

![Sample coordinates, normalization factors and omission sensitivity](docs/figures/sample-explorer/sample-explorer.png)

The [sample explorer](docs/sample-explorer.md) shows both residuals and the factor ratio for each library in a table, with the full plots below. Under the package labels, `treated1` is the only treated single-read library. Its omission also changes the mix of read types and conditions. The result alone cannot justify dropping it or resolve the [source-label discrepancy](docs/review-2026-10-21.md#source-reconciliation).

## Practical use and limitations

Use the [practical-use guide](docs/practical-use.md) to create and verify a snapshot for a new result directory. Matching bytes alone does not establish numerical reproducibility or biological validity.

The [October review](docs/review-2026-10-21.md#source-reconciliation) compared group sizes. The [December check](data/README.md#what-the-archive-totals-establish) also compared archived totals. The sample identifiers behind every derived column have yet to be independently established. The plots describe the supplied data and cannot establish differential expression or splicing.

### Numerical comparison

The separate [numerical comparator](docs/practical-use.md) checks reruns without requiring identical PNG bytes. Its [example report](examples/numerical-comparison.json) records one local reproduction. Agreement with a reference does not establish biological correctness or resolve the annotation discrepancy.

## Documentation

| Guide | Purpose |
| --- | --- |
| [Project context](docs/project-context.md) | Background, rationale, and key themes |
| [Biology and concepts](docs/biology-and-concepts.md) | Counts, normalization, PCA, and interpretation |
| [Methods](docs/methods.md) | Exact calculations and design checks |
| [References](docs/references.md) / [source notes](docs/source-notes.md) | Complete bibliography and implementation attribution |
| [Glossary](docs/glossary.md) | Biological, statistical, and computing vocabulary |
| [Assumptions](docs/assumptions.md) | Rationale, checks, and consequences of material assumptions |
| [Reference audit](docs/reference-audit.json) | Source-by-source verification and access limits |
| [Scientific and editorial review](docs/review-2026-10-20.md) | Corrections, coverage, and verification results |
| [Maintenance and source review](docs/review-2026-10-21.md) | October source checks and their limits |
| [Data provenance](data/README.md) | Pinned files, licenses, and unresolved labels |
| [Practical use](docs/practical-use.md) | Contracts, worked audit, and next improvements |
| [Literature review](docs/literature-review.md) | Bounded evidence review and implementation rationale |
| [Search log](docs/search-log.json) | Exact queries, counts, identifiers, and decisions |
| [Evidence update 02](docs/search-update-02.json) | Targeted same-day follow-up search and decisions |

## Development and reuse

Run `python -m unittest discover -s tests -v`. The scientific example remains version 0.3.0; the independent audit has schema version 1.0. Existing numeric and plot outputs are retained. See [contribution notes](CONTRIBUTING.md).

Complete scientific and software citations are in [References](docs/references.md). Original analysis code and documentation are MIT-licensed. The upstream data retain their original terms; see [data provenance](data/README.md).
