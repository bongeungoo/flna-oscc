# Filamin A marks a migration–invasion program and promotes tumor cell motility in OSCC

Data and code deposit for the manuscript submitted to *Archives of Oral Biology*.

Authors: Bon-Geun Goo, Seong-Doo Hong, Sung-Dae Cho (corresponding).
Department of Oral Pathology, School of Dentistry and Dental Research Institute,
Seoul National University, Seoul 03080, Republic of Korea.

## Scope

This deposit contains the analysis scripts, the intermediate tables returned by each analysis and the
source data underlying the figures of the manuscript and the Supplementary Material, except panels drawn
directly from public data and the single-cell embeddings, which are reproduced from the sources below.
Primary data that are already public are not re-deposited; they are identified below so that the pipeline can be run from
the original sources.

| Source | Accession | Used for |
|---|---|---|
| Gene Expression Omnibus | GSE164690 | single-cell analysis (CD45-negative fraction, 15 donors) |
| Gene Expression Omnibus | GSE30784, GSE37991, GSE31056 | oral-cavity bulk series |
| UCSC Xena GDC hub | TCGA-HNSCC | bulk expression, survival and covariates |
| UALCAN | CPTAC head and neck | protein abundance |
| Kürten et al. 2021 Nat Commun, Supplementary Table 1 | — | donor primary site |

## Layout

| Directory | Contents |
|---|---|
| `scripts/reanalysis/` | the code of the notebook run for the re-analyses added during revision (cell outputs not retained), with a cell-to-analysis map at the top, and two scripts (`cellA8_figS2B.py`, `cellA8_rebuild.py`) that produced the Fig. S2B dot plot with the revised plasmacytoid dendritic panel and its source data |
| `scripts/figures/` | scripts that draw the main and supplementary figures |
| `scripts/tables/` | scripts that compute Tables S2 and S3 and reproduce the depth-matched cell list |
| `single_cell/lineage_and_subgroups/` | lineage annotation, depth-matched cells, cell-level differential expression |
| `single_cell/donor_level/` | paired pseudobulk and within-donor matching |
| `single_cell/copy_number/` | copy-number inference used to verify malignant identity |
| `single_cell/cutoff_sensitivity/` | continuous FLNA and alternative cutoffs |
| `single_cell/doublet_and_stromal/` | doublet scoring and stromal-signature exclusion |
| `single_cell/pdc_panel/` | plasmacytoid dendritic marker panel; the column `pDC_revised` of `pdc_panel_scores_by_community.csv` was computed with TCF4 included (LILRA4, IRF7, TCF4, CLEC4C), whereas the panel used for assignment is LILRA4, IRF7 and CLEC4C; computed from `pdc_marker_pct_by_community.csv`, that panel also ranks community 16 first (42.5% versus 14.0% for the next community) |
| `single_cell/primary_site/` | oral-cavity and non-oral donor subsets |
| `single_cell/quality_control/` | per-community metrics on which two communities were excluded |
| `enrichment/` | tables returned by Enrichr: KEGG 2026 and GO Biological Process 2026 for the original analysis (`Fig2D_KEGG.csv`, `Fig2E_GOBP.csv`), and KEGG 2021 Human and GO Biological Process / Cellular Component / Molecular Function 2023 for the re-analyses added during revision; the two `enrichr_pseudobulk_up_*` tables belong to the comparison pseudobulk analysis described below |
| `gene_sets/` | membership of the panels defined in this study |
| `bulk_tcga/` | survival models, cutoff scan and ssGSEA signature scores |
| `immunoblots/` | original films, lane densitometry and the film crops read by the figure scripts |
| `functional_assays/` | wound healing, transwell migration and invasion, and growth measurements |
| `figure_source_data/` | values plotted in individual panels |

`MANIFEST.tsv` lists every other file with its size and a truncated SHA-256 digest.

The four pre-specified gene sets are public library terms and are not re-deposited: the MSigDB Hallmark
epithelial–mesenchymal transition set, extracellular matrix organization (GO:0030198) and regulation of
cell migration (GO:0030334) from GO Biological Process, and focal adhesion from KEGG. The Supplementary
Methods name the library and the version used for each, for the original analysis and for the
re-analyses added during revision, so that the membership can be retrieved as it was used.
`gene_sets/` holds the panels defined in this study.

## Which file backs each reported value

| Value as reported | File |
|---|---|
| 39,067 cells; 13,897 tumor cells; 6,093 FLNA-high and 7,804 FLNA-low (43.8%); per-donor proportions 16.5%–77.9% | `single_cell/copy_number/cnv_scores_all_cells.csv` |
| 19 communities and 41,510 cells before exclusion; the two excluded communities | `single_cell/quality_control/FigS2_cluster_QC.csv`, with the exclusion marked in `qc_metrics_by_community_annotated.csv` |
| 4,423 depth-matched cells per subgroup | `single_cell/lineage_and_subgroups/Fig2C_matched_cells.csv` |
| 2,267 upregulated and 1,158 downregulated genes at the cell level (adjusted *P* < 0.05, abs(log2 fold change) > 0.25); the 10,448-gene detection background; median log2 fold change of all genes +0.113 | `single_cell/lineage_and_subgroups/Fig2C_deg.csv` |
| 431 upregulated and 484 downregulated genes at the donor level; Spearman rho = 0.82 across the 3,424 cell-level genes; 737 significant at the donor level, four of them in the opposite direction | `single_cell/donor_level/pseudobulk_all_deg.csv`, with `Fig2C_deg.csv` for the cell-level values |
| upward shift of the four pre-specified sets at the donor level (+0.333, +0.378, +0.115, +0.076) | `single_cell/donor_level/gene_set_shift_pseudobulk.csv` |
| 16 clusters of inferred copy-number profiles, nine of them at least 97% tumor cells and holding 13,760 of the 13,897 annotated tumor cells (99.0%) | `single_cell/copy_number/cnv_clusters.csv` |
| stromal signature in 15.2% of tumor cells (28.1% versus 5.2%); 61 Scrublet doublets (0.4%) | `single_cell/doublet_and_stromal/tumor_cells_doublet_flags.csv` |
| sensitivity analysis within the 1,772 copy-number–positive cells: 262 upregulated and 158 downregulated | `single_cell/copy_number/cnvpos_matched_cell_level_deg.csv`, `key_genes_cnvpos.csv` |
| median split, hazard ratio 1.38 (1.06–1.81), log-rank *P* = 0.0179; top versus bottom quartile 1.40 (0.96–2.04); 423 patients with complete covariates, 1.31 before and 1.29 after adjustment; the 238 oral-cavity cases, 1.19 (0.80–1.78) | `bulk_tcga/Fig1D_cox_covariates.csv` (`oral_cavity` marks the subset) |
| highest hazard ratio across cutoffs, 1.52 (1.16–1.98); log-rank *P* below 0.05 at 78% of cutoffs | `bulk_tcga/Fig1D_cutoff_scan.csv` |
| every value in Tables S2 and S3 | `bulk_tcga/tables_S2_S3_values.csv`, written by `scripts/tables/tables_S2_S3_tcga.py` from the files above and `bulk_tcga/tcga_ssgsea_scores.csv`; in the deposited `tcga_ssgsea_cox.csv`, the `all_adjusted` rows written by notebook cells 24–26, which adjusted for T and N stage rather than for the covariates of Table S2, were overwritten with these models when the deposit was assembled (the other rows are as the notebook wrote them, and re-running the notebook restores the T- and N-adjusted rows); in the row "All 259 cutoffs", `estimate` is the hazard ratio at the median cutoff and `lower` and `upper` hold the percentages of cutoffs with a hazard ratio above 1 and with P < 0.05 |
| the 4,423 + 4,423 depth-matched cells | reproduced exactly by `scripts/tables/depth_matching_seed0.py` from `copy_number/cnv_scores_all_cells.csv` |

Two donor-level files share a design and differ in the cells they use. `donor_level/pseudobulk_all_deg.csv`
is the paired pseudobulk of the depth-matched cells and is the analysis reported in the manuscript.
`donor_level/pseudobulk_deg.csv` applies the same design to all tumor cells without depth matching and is
kept for comparison; its counts therefore differ from the reported ones. `key_genes_pseudobulk.csv`,
`pseudobulk_vs_cell_level.csv`, `key_genes_per_donor_direction.csv`, `pseudobulk_up_genes.txt` and the two
`enrichr_pseudobulk_up_*` tables in the same folder were produced by this comparison analysis (notebook cell 17)
and are not the values of Table S5. The deposited count matrix
(`pseudobulk_counts.csv`, `pseudobulk_metadata.csv`) belongs to this comparison analysis; the counts of the
reported analysis are summed from the matched cells listed in `Fig2C_matched_cells.csv` by notebook cell 24.

Two further pseudobulk files exclude stromal-signature cells. `doublet_and_stromal/clean_pseudobulk_deg.csv`
uses all tumor cells, also excludes Scrublet doublets and is the analysis from which the 12-gene core adhesion set was defined
(`gene_sets/core_adhesion_set.txt`); `donor_level/pseudobulk_clean_deg.csv` uses the depth-matched cells and
supplies the cleaned donor-level columns of Table S5 and Fig. S5B.

## Which script draws each figure

The supplementary figures were renumbered during revision. The scripts are named for the final numbering.

| Figure | Script | Source data |
|---|---|---|
| Fig. 1A | — | `bulk_tcga/Fig1A_TCGA_source.csv` |
| Fig. 1B, 1C | — | public (GSE30784; CPTAC through UALCAN) |
| Fig. 1D | — | `bulk_tcga/Fig1D_survival_source.csv`, `Fig1D_cutoff_scan.csv` |
| Fig. 2A | — | `single_cell/lineage_and_subgroups/Fig2A_lineage.csv` |
| Fig. 2B | — | `single_cell/cutoff_sensitivity/tumor_cells_flna_continuous.csv` |
| Fig. 2C | `scripts/figures/fig2C_volcano.py` | `Fig2C_deg.csv` (group sizes in `Fig2C_matched_cells.csv`) |
| Fig. 2D, 2E | — | `enrichment/Fig2D_KEGG.csv`, `enrichment/Fig2E_GOBP.csv` |
| Fig. 3A, 3B | — | `Fig2C_deg.csv` with the library terms and `gene_sets/panel_18_matrix_remodeling_EMT.txt` |
| Fig. 4A | `scripts/figures/fig4_rebuild.py` | `immunoblots/densitometry/fig4A_flna_densitometry.csv`, `immunoblots/original_films/` |
| Fig. 4B | `scripts/figures/fig4_rebuild.py` | `functional_assays/wound_healing_gap_measurements.csv`, `wound_healing_closure.csv` |
| Fig. 4C, 4D | `scripts/figures/fig4_rebuild.py` | `functional_assays/transwell_stained_area_by_field.csv` |
| Fig. S1 | — | public (GSE37991, GSE31056) |
| Fig. S2A | — | per-community metrics of all 19 communities, including the share of the largest donor, in `single_cell/quality_control/FigS2_cluster_QC.csv`; the embedding coordinates and the cells of the two excluded communities are not deposited, and the notebook does not regenerate them |
| Fig. S2B | `scripts/figures/figS2B_local.py` (draws panel B alone; it was placed on the submitted Fig. S2, whose panel A is unchanged) | `figure_source_data/FigS2B_dotplot_source.csv` |
| Fig. S3 | — | `single_cell/cutoff_sensitivity/tumor_cells_flna_continuous.csv` (FLNA expression), `single_cell/copy_number/cnv_scores_all_cells.csv` (subgroups and total counts) |
| Fig. S4 | `scripts/figures/figS4_copy_number_and_sensitivity.py` | `copy_number/cnv_clusters.csv`, `cnv_scores_all_cells.csv`, `cutoff_sensitivity/key_genes_alternative_cutoffs.csv`, `per_donor_rho_adhesion_score.csv` |
| Fig. S5 | `scripts/figures/figS5_donor_level.py` | `lineage_and_subgroups/Fig2C_deg.csv`, `donor_level/pseudobulk_all_deg.csv`, `donor_level/pseudobulk_clean_deg.csv`, `doublet_and_stromal/clean_matched_cell_level_deg.csv`, `tumor_cells_doublet_flags.csv`, `primary_site/donor_site_SuppTable1_Kurten2021.csv`, `matched_cells_by_donor_site.csv`, `oral_all_matched_core_score_by_donor.csv`, `nonoral_all_matched_core_score_by_donor.csv` |
| Fig. S6 | `scripts/figures/figS6_growth.py` | `functional_assays/1792480180523_CCK8.xlsx` (the same readings in long format: `cck8_long.csv`) |
| Fig. S7 | `scripts/figures/figS7_blots.py` | `immunoblots/original_films/`, `film_crops/`, `densitometry/fak_densitometry_rev.csv` (the script computes and writes `densitometry/figS7C_actin_densitometry.csv`) |
| Fig. S8 | `scripts/figures/figS8_actin_rerun.py` | `immunoblots/film_crops/actin_rerun1-3.png` (the script computes and writes `densitometry/figS8_actin_rerun_densitometry.csv`) |

The figure scripts were run from the authors' working directory and read their inputs by the paths used
there. These map to this deposit as follows: `A1/` and `A7/` to `single_cell/donor_level/` (Enrichr tables to
`enrichment/`, TCGA files to `bulk_tcga/`), `A2/` to `single_cell/copy_number/`, `A3/` to
`single_cell/cutoff_sensitivity/`, `A4/` to `single_cell/doublet_and_stromal/`, `A6/` to
`single_cell/primary_site/`, `A8/` to `figure_source_data/`, `calc/` to `immunoblots/densitometry/` or
`functional_assays/`, `blots/png/` to `immunoblots/film_crops/`, and `src/` to the folder named in the tables
above. File names in the working directory carried an eight-character upload prefix (for example
f878ed82- before cnv_scores_all_cells.csv); the deposited files have the same names without it. `style.py` holds the
colors shared by the scripts.

Immunoblots. `immunoblots/original_films/filamin_A_and_beta_actin_films.pdf` is the scan of the films of Figs. 4A and S7A–D;
as displayed in a PDF viewer, page 1 shows the three filamin A films (with molecular weight ladders) in the
left-hand column, and the horizontal strip of 12 bands, third from the top in the right-hand column, is the
β-actin film of Fig. S7D (lanes 1–6 belong to this study); the other films on the sheet are not part of this study, and
pages 2 and 3 are further scans of the same sheet. `film_crops/` holds the rotated crops of these
films that the scripts read. `fig4A_flna_densitometry.csv` gives each lane relative to the strongest lane of its film;
the scripts rescale each film to the mean of its six lanes, as stated in the Methods, and the knockout-to-vector
ratios are unaffected by either scaling. In `fak_densitometry_rev.csv`, no phospho-FAK band was visible in the HSC2 lanes
(Fig. S7E); the values recorded for those lanes were not used in any analysis, and the ratio reported in the
manuscript is for Ca9.22. The same lysates were also probed for Mcl-1 (column `MCL1`, bands visible in
`FAK_Mcl-1.pdf`); that measurement belongs to a separate question and is not reported in the manuscript.
`FAK_Mcl-1.pdf` (one page, displayed rotated in a PDF viewer) holds the films of the three experiments, each with
rows for phosphorylated FAK (top), total FAK (middle) and Mcl-1 (bottom); Fig. S7E is taken from the top-left film
(`film_crops/fak_rep1.png`), and the smaller film at the lower right is a β-actin film of the same lysates that was
not used, because phosphorylated FAK is expressed relative to total FAK.
`beta_actin_rerun_films.pdf` holds the three β-actin films of Fig. S8, each the complete film. These were obtained
after the original experiments, by re-analysing the stored lysates of the three experiments on three separate 10%
gels and membranes, and they do not replace the β-actin panel of Fig. 4A. `film_crops/actin_rerun1-3.png` are the
same three films as read by `figS8_actin_rerun.py`, which measures them with the boxes used for Fig. S7C, scaled by
the ratio of lane pitch between the two scans.
`fig4_rebuild.py` holds the per-experiment values of Figs. 4B–4D, computed from `functional_assays/`: the wound
closure percentages as stored, and for the transwell assays the per-insert means expressed as a percentage of
the vector mean, rounded to one decimal.
In `1792480180523_CCK8.xlsx`, rows 2–4 are the absorbance readings, rows 6–8 the formulas for their ratios to the
blank of the same reading and rows 10–12 the ratio values; a hand-copied summary block below them, which contained a transcription error in the HSC2
vector 24 h row and gave the 3.38 ± 0.74 of the submitted manuscript, has been removed.
`cck8_doubling_time.csv` also lists doubling times estimated from 0 to 72 h; the manuscript reports the
24–72 h estimates because the 0 h reading of freshly seeded cells was close to the blank. In the transwell table, `experiment` is the insert of each independent experiment
and `field_image` the field number; fields were averaged within an insert before analysis.

In `cutoff_sensitivity/`, the column and log entry labelled `detected_vs_undetected (original)` are the
detection-based split re-run with the matching rule of Fig. S4D (lowest total counts retained in each bin);
the reported cell-level analysis is `lineage_and_subgroups/Fig2C_deg.csv`. Notebook cell 24 also defines a
variable `panel` that differs from the pre-specified 18-gene panel; its output is not deposited and no
reported value uses it (`gene_sets/panel_18_matrix_remodeling_EMT.txt` is the panel). In Table S2, the
submitted P value of the adjusted nodal-stage model (0.780) differs from the recomputed value (0.781) in
the third decimal.

The UMAP coordinates of Figs. 2A and 2B are not deposited, and the notebook in `scripts/reanalysis/` does not
regenerate them: it reads the donor, community and lineage of each retained cell from `Fig2A_lineage.csv`. The
values plotted on the embeddings are in the files above.
`fig2C_volcano.py` and `fig4_rebuild.py` place the redrawn charts on the submitted figures, which hold the
unchanged panels and are not part of this deposit; the panel coordinates that `fig4_rebuild.py` reads as `figs/_f4boxes.json` are deposited as
`scripts/figures/_f4boxes.json` (panels B–D; the panel A box is set in the script). The figure scripts
write to a folder named figs (`figS2B_local.py` to A8), which must exist before they are run, and `figS7_blots.py` rewrites
`immunoblots/densitometry/figS7C_actin_densitometry.csv` with the same values. The run logs (`A2_summary.txt` to `A6_summary.txt`) are records of the notebook
cells; where a log and a table differ in completeness, the table is the reference.
`fig4_rebuild.py` redraws the charts of Fig. 4 and places them on the submitted figure that holds the blot and micrograph panels.

## Software

Python 3 with scanpy, anndata, harmonypy, Scrublet (as implemented in scanpy), infercnvpy, pyDESeq2, gseapy,
Matplotlib and SciPy. Enrichr libraries were queried through gseapy. The notebook installs its packages without
fixed versions except numpy (2.2.6); its Python version (3.13) is recorded in the notebook metadata. Parameters are given in the
Supplementary Methods of the manuscript.

## Licence

Code is released under the MIT Licence (`LICENSE`). Data files generated in this study are released under the
Creative Commons Attribution 4.0 licence, the licence of the Zenodo record. Data files derived from public
repositories remain subject to the terms of their original sources.
