# treg_aging

Analysis code for *Spatial Distribution and Contribution of TIGIT+ T regulatory cells towards Tumor Immunity at Single-Cell Resolution in an Aging Immune System*.

The repository contains the spatial transcriptomics (CosMx), spatial proteomics (MACSima) and single-cell RNA-seq analyses. Each folder covers one dataset, and scripts are named after the figure panels they produce. Where a script says a test was run in GraphPad Prism, the script exports the table that was analysed in Prism.

---

## Repository structure

| Folder | Data | Language | Figures |
|---|---|---|---|
| `6k_CosMx/` | CosMx 6K spatial transcriptomics, melanoma | R | Fig 1–3, Supplementary Fig 1–3 |
| `MACSima/` | MACSima spatial proteomics, melanoma | Python | Fig 4, Supplementary Fig 4 |
| `scRNAseq_HCC/` | In-house BD Rhapsody scRNA-seq, PBMCs from healthy controls and HCC | R | Fig 5c–e, Supplementary Fig 5c–d |
| `publiclymined/MelanomaTIL/` | Public scRNA-seq of metastatic melanoma (GSE72056) | R | Fig 5a–b, Supplementary Fig 5a–b |
| `publiclymined/MASSPilotPBMC/` | Published ageing PBMC scRNA-seq cohort (MASS Pilot) | R | Fig 5j |
| `publiclymined/LifespanPBMC/` | Multi-cohort ageing PBMC atlas (eight cohorts) | Python | Fig 5k–m, Supplementary Fig 5e–g |

---

## System requirements

### Hardware and operating system

| Component | Specification |
|---|---|
| Operating system | macOS 27.2.1 |
| Processor | Apple M3 Ultra |
| Memory | 256 GB Unified Memory |

### Software

**R 4.5.2**

| Package | Version |
|---|---|
| Seurat | 5.3.1 |
| sctransform | 0.4.3 |
| harmony | 2.0.5 |
| clusrank | 1.0-4 |
| CellChat | 2.2 |
| Rphenograph | 0.99.1 |
| clustree | 0.5.1 |
| slingshot | 2.18 |
| tradeSeq | 1.24 |
| mgcv | 1.9-4 |
| SingleCellExperiment | 1.32.0 |
| lme4 | 2.0.6 |
| dbscan | 1.2.6 |
| RANN | 2.6.3 |
| Rtsne | 0.17 |
| ComplexHeatmap | 2.26.1 |
| circlize | 0.4.18 |
| pheatmap | 1.0.13 |
| scCustomize | 3.3.0 |
| ggpubr | 1.0.0 |
| ggplot2 | 4.0.3 |
| patchwork | 1.3.2 |
| dplyr | 1.2.1 |
| tidyr | 1.3.2 |
| data.table | 1.18.6 |
| openxlsx | 4.2.9 |

**Python 3.9**

| Package | Version |
|---|---|
| anndata | 0.10 |
| h5py | 3.14 |
| NumPy | 1.26 |
| pandas | 2.3 |
| SciPy | 1.13 |
| statsmodels | 0.14 |
| Matplotlib | 3.9 |
| scikit-image | 0.24 |
| tifffile | 2024.8.30 |
| cellpose | 4.2.1 |

**Imaging**

| Tool | Version |
|---|---|
| napari | 0.4.19 |
| napari-cosmx | 0.4.17.4 |
| affinder | 0.5.0 |
| napari_alignment_tools | 0.0.1 |

---

## Installation

Clone the repository:

```bash
git clone https://github.com/[user]/[repo].git
cd [repo]
```

Install the R packages:

```r
install.packages(c("Seurat", "sctransform", "harmony", "clusrank", "clustree", "mgcv", "lme4",
                   "dbscan", "RANN", "Rtsne", "circlize", "pheatmap", "scCustomize", "ggpubr",
                   "ggplot2", "patchwork", "dplyr", "tidyr", "data.table", "openxlsx",
                   "remotes", "BiocManager"))
BiocManager::install(c("slingshot", "tradeSeq", "SingleCellExperiment", "ComplexHeatmap"))
remotes::install_github("jinworks/CellChat")
remotes::install_github("JinmiaoChenLab/Rphenograph")
```

Install the Python packages:

```bash
python3.9 -m venv .venv
source .venv/bin/activate
pip install anndata==0.10.* h5py==3.14.* numpy==1.26.* pandas==2.3.* \
            scipy==1.13.* statsmodels==0.14.* matplotlib==3.9.* \
            scikit-image==0.24.* tifffile==2024.8.30 cellpose==4.2.1
```

Install napari and the alignment plugins:

```bash
pip install "napari[all]==0.4.19" napari-cosmx affinder napari_alignment_tools
```
