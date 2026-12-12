# Data provenance and terms

These are public, derived Drosophila gene-count data, not patient records or synthetic fixtures.

The bundled `pasilla_gene_counts.tsv`, `pasilla_sample_annotation.csv`, and `UPSTREAM_DESCRIPTION` were retrieved unchanged on 2026-10-20 from the Bioconductor source mirror at commit `3c91e8df8add3549129e46b7a7a078fda4e2755a`. The preserved description identifies that development snapshot as package version 1.41.0. The release-page version may differ; the snapshot and hashes, rather than a moving release page, define these inputs.

See [the pinned source](https://github.com/bioconductor-source/pasilla/tree/3c91e8df8add3549129e46b7a7a078fda4e2755a), the [official package page](https://bioconductor.org/packages/release/data/experiment/html/pasilla.html), and `manifest.json` for the exact per-file URLs, byte counts, and SHA-256 values. The counts have 14,599 gene rows and seven sample columns. The annotation is left in its original row order and spelling; only the in-memory analysis maps its `fb` suffix to count-column names.

The data originate from [Brooks et al. (2011)](../docs/references.md#brooks-2011), *Conservation of an RNA regulatory map between Drosophila and mammals*, *Genome Research*, 21(2), 193–202. DOI: [10.1101/gr.108662.110](https://doi.org/10.1101/gr.108662.110). PMID: [20921232](https://pubmed.ncbi.nlm.nih.gov/20921232/). Wolfgang Huber and Alejandro Reyes provide the derived `pasilla` package, DOI: [10.18129/B9.bioc.pasilla](https://doi.org/10.18129/B9.bioc.pasilla). The [complete bibliography](../docs/references.md) and [source audit](../docs/reference-audit.json) include source versions and current access limits.

The preserved upstream metadata declares `License: LGPL` without a version qualifier. These files retain those upstream terms and attribution; this repository's MIT code license does not relicense them. Copies of LGPL version 3 and its incorporated GPL version 3 are provided as license reference texts. Their presence does not assert an additional version restriction absent from the upstream declaration. Consult the upstream package for authoritative licensing and any later changes.

The analysis output reports transformations of these inputs, not an independent reproduction of read alignment, gene annotation, or the original experiment.

One published-text discrepancy remains: the original article's Results and Table 1 describe four treated and three untreated cultures, while the bundled package annotation labels three treated and four untreated libraries. A 21 October 2026 check of the original GEO series found three early `CG8144_RNAi` samples and four early untreated samples; NCBI Gene identifies `CG8144` as a synonym of `ps`. These archive records support the package's allocation. The series also contains other knockdowns and later untreated samples, so it must not be treated as a seven-sample dataset in its entirety.

The exact correspondence between those accession records and the renamed columns in this derived count table has not been independently reconstructed. This workflow therefore retains the package labels and keeps the paper/archive disagreement visible. See the [source-reconciliation record](../docs/review-2026-10-21.md#source-reconciliation) for accessions and limits. The QC results do not establish a treatment effect or resolve every part of the original sample history.

## What the archive totals establish

The [article’s Table 1, footnote a](https://pmc.ncbi.nlm.nih.gov/articles/PMC3032923/) reports three untreated and four depleted replicates. The [package annotation](pasilla_sample_annotation.csv) has four untreated and three treated libraries. A second Bioconductor resource, [Nowicka and Robinson’s sample table](https://bioconductor.org/packages/release/data/experiment/vignettes/PasillaTranscriptExpr/inst/doc/PasillaTranscriptExpr.pdf#page=6), lists the same group sizes and read types as the package. That resource describes a separate transcript-count dataset. Only its sample metadata enter this comparison.

On 12 December 2026 UTC, the [NCBI RunInfo table for SRP001537](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRP001537) contained 22 distinct runs for the seven sample accessions below. The [source audit](../docs/reference-audit.json) preserves the selected fields and counts. This comparison sums `spots` by `SampleName`, keeping the two layouts separate.

| Sample | Group | Layout | Run IDs (inclusive) | Total spots | Exact match to a package total |
| --- | --- | --- | --- | ---: | --- |
| GSM461176 | Untreated | Single | SRR031708–SRR031713 | 34,284,521 | `untreated2fb` |
| GSM461177 | Untreated | Paired | SRR031714–SRR031715 | 10,575,821 | None |
| GSM461178 | Untreated | Paired | SRR031716–SRR031717 | 12,230,102 | None |
| GSM461179 | Treated | Single | SRR031718–SRR031723 | 35,158,667 | `treated1fb` |
| GSM461180 | Treated | Paired | SRR031724–SRR031725 | 12,263,470 | None |
| GSM461181 | Treated | Paired | SRR031726–SRR031727 | 12,467,158 | None |
| GSM461182 | Untreated | Single | SRR031728–SRR031729 | 17,812,866 | `untreated1fb` |

For every paired run in this subset, `spots_with_mates` equals `spots`. Compare that total to the number **before** `(x2)` in the [package’s read-count column](https://bioconductor.org/packages/release/data/experiment/vignettes/pasilla/inst/doc/create_objects.html). The four package pair counts are 10,542,625, 12,214,974, 12,242,535 and 12,443,664. None equals any of the four paired archive totals. The source records do not explain why they differ. A nearby value would be insufficient to assign a column.

For the single-read libraries, each match is unique. The 35,158,667 total supports the label used for [the library with the largest omission residual](../results/leave_one_out_stability.csv). An equal total cannot establish that every record is identical or prove how the [derived columns](pasilla_gene_counts.tsv) were assembled. The analysis retains the package labels and makes no treatment-effect claim.
