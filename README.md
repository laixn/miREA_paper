# miREA: a network-based tool for edge-based microRNA-oriented enrichment analysis
[![Static Badge](https://img.shields.io/badge/Preprint-bioRxiv-darkred)](https://doi.org/10.64898/2026.02.27.708509)
[![Static Badge](https://img.shields.io/badge/ZENODO-10.5281/zenodo.18803208-red)](https://zenodo.org/records/18803209)

We present miRNA-oriented Enrichment Analysis (**miREA**) framework, which integrates miRNA–gene interaction (**MGI**) networks with miRNA and gene transcriptomic data to improve functional interpretation of miRNAs.

miREA is designed to address the intrinsic many-to-many regulatory interactions of MGIs and reduce biases introduced by conventional node-centric enrichment aprroaches, by explicitly modeling **miRNA-gene regulatory networks**, **pathway topology**, and **expression-informed MGI edge scores**.

![Workflow](Figure1.png)
---

## Key Features

* miREA leverages **MGI** for network-based pathway enrichment analysis.
* miREA designs **MGI scores** to characterize regulatory strengths of MGIs.
* miREA implements **five edge-based methods** spanning over-representation, scoring-based, topology-aware, and network propagation approaches.
* The edge-based methods **outperform** node-based methods in sensitivity and biological interpretability.
* miREA elucidates **miRNA-gene-pathway regulatory mechanisms** in bladder cancer.

---

## Usage
miREA is implemented in R.

To simplify installation and dependency management, we are preparing a Bioconductor package. The latest development version is available at [miREA](https://github.com/laixn/miREA). For installation and current usage, please refer to that repository.

This repository (`miREA_paper`) contains the code used for the manuscript analyses. Some function names and interfaces differ from those in the latest package but the underlying algorithms remain unchanged.

For a complete workflow covering all supported enrichment methods, see [`analysis/4_case_study/example.R`](analysis/4_case_study/example.R). This script uses BLCA data and cancer hallmark gene sets to demonstrate data loading, input data preparation, enrichment analysis, result export, and visualization.

For detailed examples of individual methods, see [`tutorial/`](tutorial/).

Before running the script:
- Update `setwd()` to your local `miREA_paper` directory.
- Ensure that the required data and R packages are available. The required R packages are listed and can be loaded by `source("R/lib.R")`.
- Correlation computation in `get_input_data.R` also requires a Python environment with `numpy` and `scipy`. These dependencies are declared via `reticulate::py_require()` and can be provisioned automatically by reticulate (>= 1.40.0) when using its managed Python environment.

Please adjust the analysis parameters as needed. For example, `example.R` includes `Edge_Topology`, which can be computationally intensive. To exclude it, replace the `methods` in the script with `methods <- setdiff(default.method_list, "Edge_Topology")`.

---

## Output

The workflow generates:

- `input_data`: prepared inputs for enrichment analysis.
- `result`: enrichment results for all selected methods, together with parameters and running times. 
- PDF plots for methods comparison, and heatmap-sankey plot for each approach to discovery miRNA-gene-pathway regulatory mechanisms.

All raw data, processed data, and original results for the various cancer types and pathway sets have been deposited at [![Static Badge](https://img.shields.io/badge/ZENODO-grey)](https://zenodo.org/records/18803209).

---

## Repository Structure

```
miREA/
├── mapping.docx       # For easy reference, it includes the correspondence between sections, plots, tables in the article and the current repository.
├── Figure1.png        # Illustration of five edge-based methods

├── function.RData     # all functions for miREA, integrating functions in R/
├── R/                 # all R functions
├── Javascript/        # Javascript codes for estimating p-values for permutation test

├── data/ 
  ├── raw_data/
    ├── background/    # global miRNA-gene interaction and gene-gene interaction background
    ├── cancer_data/   # raw data needed for enrichment (only include BLCA for example)
      ├── DEG/         # gene differential expression analysis result
      ├── DEmiR/       # miRNA differential expression analysis result
      └── paired/      # gene and miRNA expression profiles and paired information
    └── pathway/       # three predefined pathway sets: Reactome, cancer hallmark, and cancer-specific pathways
  ├── input_data/      # input data generated from get_all_input_data() function
  └── cancer_list/     # cancer-related genes and miRNAs

├── results/           # enrichment results (only include BLCA for example)

├── analysis/          # codes, results, and plots generated for analysis in the manuscript
  ├── 2.1_positive_benchmark 
  ├── 2.2_negative_benchmark 
  ├── 2.3_distinguish_ability
  ├── 2.4_cancer_identify_ability
  ├── 2.5_robustness 
  ├── 2.6_data_source 
  ├── 2.7_time_test
  ├── 3_methods_performance_summary
  ├── 4_case_study
  ├── NoteS4_empirical_sampling_ORA
  └── NoteS5_miRTarBase_analysis

├── tutorial/           # per-method enrichment analysis tutorials

└── README.md
```

---

## Citation
If you find our work useful, please consider citing it:

Zhesi Zhang, Xin Lai. a network-based tool for microRNA-oriented enrichment analysis. 
Submitted (2026).

```bash
@article{Zhang_miREA_2026,
  title={miREA: a network-based tool for microRNA-oriented enrichment analysis},
  author={Zhesi Zhang, Xin Lai},
  journal={PLoS Computational Biology, Accepted},
  Preprint={bioRxiv: 10.64898/2026.02.27.708509},
  year={2026}
}
```
---
©[Lai Lab](https://sites.google.com/view/lai-lab) - This code is available under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0) license.
