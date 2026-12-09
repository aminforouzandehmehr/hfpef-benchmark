# HFpEF transcriptomics benchmark

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24827157.svg)](https://doi.org/10.5281/zenodo.24827157)

This repository accompanies *Cross-laboratory reproducibility and human-reference dependence in murine HFpEF transcriptomics*. It compares cardiac gene expression across mouse laboratories and asks how the results change when human heart tissue is measured by bulk RNA, nuclear RNA or proteomics.

The [Zenodo archive](https://doi.org/10.5281/zenodo.24827157) preserves release v1.0.0, the version used for the manuscript. Later edits to this README do not change the code or the results.

## Results and supplements

- [Result tables](results/) contain the 46 CSV files reproduced in a clean run. The scripts also write the larger simulation and resampling files.
- [Supplementary tables](supplementary/Supplementary_Tables.docx) and [supplementary figures](supplementary/Supplementary_Figures.docx) are the finished Word files. The main figures accompany the article. Supplementary Figure S8 uses an additional dataset, GSE275031, and is supplied as a finished figure only.
- [GSE194151 sequencing audit](audit/README.md) explains how individual runs were checked for liver and cardiac RNA markers (Table S12).
- [Input provenance](data/processed/PROVENANCE.csv) and [gene set definitions](doc/geneset_provenance.md) describe the files used in the analyses.

## Get the data

Download these two public workbooks and save them under the paths shown. Create the folders if needed.

| Source | Save as |
| --- | --- |
| [Hahn et al. (2026), Data Set Tables](https://doi.org/10.1161/CIRCRESAHA.125.327433) | `data/external/hahn2026/circres-2025-327433-s02.xlsx` |
| [Jani et al. (2025), workbook containing Data Set S14](https://doi.org/10.1161/JAHA.124.038945) | `data/external/jani2025/JAH3-14-e038945-s001.xlsx` |

The scripts download the remaining public data from GEO and the [Hahn et al. bulk RNA dataset](https://doi.org/10.5281/zenodo.4287234). The mouse gene mapping used in the study is included in `data/external/` so that later changes to gene symbols do not affect the results.

## Run the analyses

Run the following commands in order from the repository folder. The analyses were tested with R 4.6.1 on a Mac with 16 GB of memory. Key package versions were GSVA 2.6.6, msigdbr 26.1.0, matrixStats 1.5.0, dplyr 1.2.1, readxl 1.5.0 and ggplot2 4.0.3. Run one script at a time. The simulation took about 100 minutes on five cores.

```sh
Rscript R/setup_packages.R
Rscript R/99_validate_labels.R
Rscript R/25_tissue_identity_audit.R
Rscript R/18_primary_benchmark.R
Rscript R/19a_prepare_jani2025_proteomics.R
Rscript R/19_crossspecies_resampled.R
Rscript R/19b_degrees_of_freedom.R
Rscript R/26a_prepare_hahn2026.R
Rscript R/26_program_map.R
CORES=5 Rscript R/24_interval_calibration_real_designs.R
Rscript R/24b_interval_calibration_summary.R
Rscript R/18b_intervals.R
Rscript R/26b_reference_sensitivities.R
Rscript R/28a_gse194151_sensitivity_concordance.R
Rscript R/28b_gse194151_sensitivity_programs.R
Rscript R/28c_gse194151_sensitivity_summary.R
Rscript R/28d_hub_genes_check.R
Rscript R/12_pathway_collection_robustness.R
Rscript R/17_sensitivity_detection_filter.R
Rscript R/20_supplementary_inputs.R
Rscript R/29_human_clinical_characteristics.R
```

Scripts 18 and 18b produce the cross-laboratory comparisons (Table 2). Scripts 19 and 26 and their companion scripts compare human references and gene sets (Table 3). Scripts 24 and 24b calibrate the intervals. Scripts 28a through 28d examine sample selection, sex weighting and the three hub genes (Tables S11 and S13). Script 12 shows how the pathway estimate depends on the number of pathways (Figure 2B), script 17 tests the gene detection filter (Table S1), and script 20 checks that the cohorts are independent and summarizes selected stress markers (Table S10 and the values behind Figures S1 and S9). Script 29 summarizes the characteristics of the human participants (Table S14). Scripts 11 through 13 also supply data-loading functions to the other scripts. In code comments, “submitted” refers to the October 2026 journal submission.

## Changes

- 2026-12-04: first release of v1.0.0.
- 2026-12-08: added the scripts and result tables for Figure 2B, Table S1, Table S10 and Figures S1 and S9, which had been left out, and corrected figures and wording in code comments.
- 2026-12-08: for the journal's format at revision, renamed the supplements to "Supplemental", removed table shading, added the number and sex of animals to the figure legends, and corrected the folder named under Table S12. Added Table S14 (characteristics of the human participants) with script 29 and its result table. No other code or results changed.

## License

The [MIT license](LICENSE) covers the study code. Third-party data and gene sets retain their original terms.
