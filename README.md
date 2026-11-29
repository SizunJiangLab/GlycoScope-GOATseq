# Single-Cell and Spatial Methods for Multimodal Functional Glycan Profiling in Tissues
<img width="2125" height="1550" alt="Overview_GOATseq_GlycoScope" src="https://github.com/user-attachments/assets/8f6fddc1-e59a-4b8d-aebe-bcc0f85639e7"/>

## Abstract
Glycans regulate multiple physiological processes, including immune recognition and cancer progression. In disease, altered glycan landscapes are interpreted by human lectins, but functional glycan-lectin interactions are poorly captured by existing multimodal methods. Here, we generate a panel of recombinant human lectins and develop single-cell glycan outlining and transcriptome sequencing (scGOAT-seq) to quantify lectin-accessible glycan states and gene expression in single cells simultaneously.  We next extend the method to a multimodal spatial technology and develop GlycoScope, which enables multiplexed in situ co-detection of glycans, proteins,  RNA, and morphological staining in a single tissue section. Applying scGOAT-seq to immune cells, we identify stimulus-specific glycan remodeling and distinct Siglec-ligand-defined states that mark separable transcriptional programs during immune activation. In follicular lymphoma, GlycoScope resolves spatial glycan programs associated with malignant B cells and localized immune microenvironments. The presented methods provide a general framework for integrating functional glycan accessibility into multi-modal single-cell and spatial-omics.



## Copyright & License
The accompanying publication is distributed under the [Creative Commons Attribution-NonCommercial-NoDerivatives 4.0 International (CC BY-NC-ND 4.0)](https://creativecommons.org/licenses/by-nc-nd/4.0/) license.

The software code in this repository is provided for **non-commercial academic research purposes only**. Any commercial use, including but not limited to incorporation into commercial products, services, or clinical diagnostic tools, requires prior written approval from the corresponding authors. See the [LICENSE](https://github.com/Stephanieyiu/GlycoScope-GOATseq/blob/main/LICENSE) file for full terms.

The processed data deposited on Zenodo are shared under the [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by-nc-nd/4.0/) license.



## Analysis
### Codes per figure
The table below lists the code used to reproduce the analysis for each figure in the manuscript.

| Figure | Description & Dataset <br> (in Broad Institute Single Cell Portal & Zenodo) | Script <br> (in this repository) |
|---|---|---|
| **Figure 1** | - Benchmarking lectins using LiGA arrays and benchmarking GOAT-seq in cell line mixture and gene perturbation CD8 T cell models| `Fig1/updated_Fig1_code.Rmd` |
| **Figure 2** | - GOAT-seq profiling of PBMCs under different immune activations - LPS and TCR stimulation| `Fig2/updated_Fig2_compiled.Rmd` |
| **Figure 3** | - Blocking endogenous Siglec-7 and Siglec-9 receptors in PBMC activation | `Fig3/updated_Fig3_compiled.Rmd` |
| **Figure 4** | - Benchmarking of GlycoScope in FFPE tonsil tissues (4A-C) <br>&emsp; - Antibody-only control: `clean_T2_Ab_dataScaleSize.csv` <br>&emsp; - GlycoScope: `clean_T2_both_dataScaleSize.csv` <br>&emsp; - Lectin-only control: `clean_T2_lectin_dataScaleSize.csv` <br> - Application of GlycoScope to FFPE follicular lymphoma TMA (4D-K) <br>&emsp; - 4E: `gly_TMA_df_finalann2.csv` <br>&emsp; - 4H-J: `Fig4_df.csv` <br>&emsp; - 4K: `final_exomics_df.csv`| `Fig4/Final_CV_test.R` <br> `Fig4/Final_test_helper.R` <br><br><br> `Fig4/Fig4_python.ipynb` (4E,K) <br><br><br>`Fig4/Fig4_R.Rmd` (4H-J)| `FL_script_sc.Rmd`
| **Figure 5** | Galectin-8L functional readout (protein) <br>&emsp; - 5A-D: `Fig5_df.csv` <br>&emsp; - 5H-I: `df_with_zone2.csv` | `Fig5/Fig5_R.Rmd` (5A-D, I) <br><br><br> `Fig5/Fig5_python.ipynb` (5H) |
| **Figure 6** | Galectin-8L functional readout (RNA) <br>&emsp; - 6C-D, I-L: `final_exomics_df_withfollicle_20260802.csv` <br>&emsp; - 6E-H: `exomics_batchcorrected-FULL.csv`, `exomicc_metadata_20260709.csv` | `Fig6/Fig6.Rmd` (6C-D, I-L) <br> `Fig6/Fig6_RNA.Rmd` (6E-H)<br> `Fig6/cNMF.ipynb` (for cNMF factorization) |



### Data Availability 
The code in this repository is designed to analyze the scGOAT-seq data (Figures 1–3) and the GlycoScope data (Figures 4–6). <br><br>Summarized and deidentified scGOAT-seq PBMC, PDAC and FL data are available through the Broad Institute’s Single Cell Portal: <br>&emsp; - PBMC: [SPC3865](https://singlecell.broadinstitute.org/single_cell/study/SCP3865/single-cell-and-spatial-methods-for-multimodal-functional-glycan-profiling-in-tissues-pbmc-data) <br>&emsp; - FL: [SPC3866](https://singlecell.broadinstitute.org/single_cell/study/SCP3866/single-cell-and-spatial-methods-for-multimodal-functional-glycan-profiling-in-tissues-fl-fh-nos-goatseq-data) <br>&emsp; - PDAC: [SPC3867](https://singlecell.broadinstitute.org/single_cell/study/SCP3867/single-cell-and-spatial-methods-for-multimodal-functional-glycan-profiling-in-tissues-pdac-cell-lines) <br><br>The GlycoScope raw images and the single-cell pixel intensities extracted from them (CSV files) are both available in Zenodo under Creative Commons Attribution 4.0 International license (https://doi.org/10.5281/zenodo.22937552).



## Contributors
- Stephanie Pei Tung Yiu
- Ankit Basak
- Carolina Ortiz-Cordero
- Sizun Jiang



## Citation
Please cite:
<br>[2026-02] Preprint available on [bioRxiv](https://www.biorxiv.org/content/10.64898/2026.02.23.707224v1).<br> Basak, A., Ortiz-Cordero, C., Yiu, S. P. T., Allison, S., Sweeting, S., Shan, F., ... & Kiessling, L. (2026). Single-Cell and Spatial Methods for Multimodal Functional Glycan Profiling in Tissues. bioRxiv, 2026-02.



## Contact
If you have questions, comments, or concerns, feel free to email Sizun Jiang (sjiang3@bidmc.harvard.edu) or Stephanie Yiu (syiu@bidmc.harvard.edu). All requests and questions will be answered in a timely manner. Immediate responses may not be available.
