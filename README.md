# Single-Cell and Spatial Methods for Multimodal Functional Glycan Profiling in Tissues
## Abstract
Glycans regulate multiple physiological processes, including immune recognition and cancer progression. In disease, altered glycan landscapes are interpreted by human lectins, but. fFunctional glycan-lectin interactions are poorly captured by existing multimodal methods. Here, we generate a panel of recombinant human lectins and develop single-cell glycan outlining and transcriptome sequencing (scGOAT-seq) to quantify lectin-accessible glycan states and gene expression in single cells simultaneously.  We next extend the method to a multimodal spatial technology and develop GlycoScope, which enables multiplexed in situ co-detection of glycans, proteins,  RNA, and morphological staining in a single tissue section. Applying scGOAT-seq to immune cells, we identify stimulus-specific glycan remodeling and distinct Siglec-ligand-defined states that mark separable transcriptional programs during immune activation. In follicular lymphoma, GlycoScope resolves spatial glycan programs associated with malignant B cells and localized immune microenvironments. The presented methods provide a general framework for integrating functional glycan accessibility into multi-modal single-cell and spatial-omics.
## Copyright & License
The codes and data in this repository are released to the academic community for non-commercial academic research only. Any commercial research use, integration into commercial products or services requires prior approvals.
## Analysis
### Codes per figure
The table below lists the code used to reproduce the analysis for each figure in the manuscript.

| Figure | Description & Dataset | Script |
|---|---|---|
| Fig. 1 | [what it shows] | `scripts/fig1.R` |
| Fig. 2 | [what it shows] | `scripts/fig2.R` |
| Fig. 3 | [what it shows] | `scripts/fig3.R` |
| **Fig. 4** | - Benchmarking of GlycoScope in FFPE tonsil tissues (4A-C) <br>&emsp; -xxxxxx <br> - Application of GlycoScope to FFPE follicular lymphoma TMA (4D-K)| `scripts/fig4.R` |
| Fig. 5 | [what it shows] | `scripts/fig5.R` |
| Fig. 6 | [what it shows] | `scripts/fig6.R` |
### Data Availability 
The code in this repository is designed to analyze the GOAT-seq data (Figures 1–3) and the GlycoScope data (Figures 4–6). All GOAT-seq sequencing data are available in the Gene Expression Omnibus under accession GSE[xxxxxx]. The GlycoScope raw imaging data are available in Zenodo (https://doi.org/10.5281/zenodo.22937552). The extracted single-cell pixel intensities generated from these images are provided as CSV files in this repository, as described in the table above.
## Contributors
- Stephanie Pei Tung Yiu
- Ankit Basak
- Carolina Ortiz-Cordero
- Sizun Jiang
## Contact
For inquiries regarding this repository, please contact Sizun Jiang (sjiang3@bidmc.harvard.edu) and Stephanie Yiu (syiu@bidmc.harvard.edu).
## Citation
