# Per-community quality-control metrics

Metrics for the 19 Leiden communities of the GSE164690 CD45-negative fraction, on which two
communities were judged low quality and excluded (Supplementary Methods). Totals reconcile with
the manuscript: 41,510 cells over 19 communities, of which 39,067 in the 17 retained communities.
The two excluded communities are 9 and 12 (2,443 cells in total).

| column | Supplementary Methods wording |
|---|---|
| `pct_mitochondrial` | mitochondrial fraction |
| `median_genes` | median gene count |
| `MALAT1_NEAT1_signal` | MALAT1/NEAT1 signal |
| `ribosomal_signal` | ribosomal signal |
| `T_and_B_coexpressing_fraction` | co-expression of T- and B-cell markers |
| `top_donor_fraction` | donor composition |

The descriptive column names above are those of `qc_metrics_by_community_annotated.csv`.
`FigS2_cluster_QC.csv` is the file as produced by the analysis, with the same values under short names
(`mt`, `med_genes`, `MALAT1_NEAT1`, `ribo`, `TB_co`, `top_donor`); the annotated version adds the
exclusion flag and the lineage assigned to each retained community.
