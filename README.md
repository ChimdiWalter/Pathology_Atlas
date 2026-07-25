# Geometric Decoding of Pathology Foundation Models Reveals Morphology-Encoded Gene Programmes in Breast Cancer

**Chimdi Walter Ndubuisi**  
Department of Electrical Engineering and Computer Science, University of Missouri-Columbia

## Overview

A foundation-model-agnostic geometric decoding framework that constructs a multi-resolution Riemannian image-genomic atlas linking whole-slide histopathology to gene expression in breast cancer. Given frozen tile embeddings from any vision backbone, overlapping coordinate charts are built on the patient-level embedding manifold, extracting paths whose ordering correlates with gene expression programmes, with optional local Riemannian metric tensors and scalar curvature for geometric interpretability.

Applied to 285 paired TCGA-BRCA whole-slide images and RNA-seq profiles across nine backbones (DINOv2, Phikon, UNI, CONCH) and four spatial resolutions (cellular, mesoscale, tissue, fused), the atlas organises gene-expression variation into chart-to-chart transitions and pathway-level enrichments, recovering canonical breast-cancer driver genes (ESR1, FOXA1, GATA3, CDH1, MKI67, ERBB2) among the FDR-significant genes.

## Repository Structure

```
Pathology_Atlas/
├── README.md
├── LICENSE
├── environment.yml              # Conda environment specification
├── requirements.txt             # pip requirements
├── configs/
│   └── default_config.yaml      # Default atlas construction parameters
├── src/
│   ├── atlas/                   # Atlas construction pipeline
│   │   ├── __init__.py
│   │   ├── chart_construction.py
│   │   ├── metric_tensor.py
│   │   ├── curvature.py
│   │   └── geodesic_paths.py
│   ├── discovery/               # Gene-programme discovery
│   │   ├── __init__.py
│   │   ├── transition_genes.py
│   │   ├── monotonic_genes.py
│   │   ├── correlation_ranked.py
│   │   └── chart_de.py
│   ├── aggregation/             # Spatially-aware tile aggregation
│   │   ├── __init__.py
│   │   ├── mean_pooling.py
│   │   ├── gated_attention.py
│   │   ├── graph_attention.py
│   │   └── topk_pooling.py
│   ├── validation/              # Statistical validation
│   │   ├── __init__.py
│   │   ├── null_models.py
│   │   ├── bootstrap_survival.py
│   │   ├── split_validation.py
│   │   └── cptac_replication.py
│   ├── grounding/               # Visual and biological grounding
│   │   ├── __init__.py
│   │   ├── prototype_retrieval.py
│   │   ├── attention_rollout.py
│   │   └── opentme_grounding.py
│   └── figures/                 # Figure generation scripts
│       ├── __init__.py
│       └── generate_all_figures.py
├── data/
│   ├── raw/                     # Placeholder for TCGA/CPTAC data (not tracked)
│   ├── processed/               # Processed gene lists, atlas coordinates
│   └── embeddings/              # Pre-computed embeddings (see Data Availability)
├── results/
│   ├── tables/                  # Output tables
│   ├── figures/                 # Output figures
│   └── supplementary/           # Supplementary materials
├── notebooks/                   # Analysis notebooks
├── docs/                        # Additional documentation
└── PREPRINT_READINESS_AUDIT.md  # Preprint readiness audit
```

## Installation

```bash
# Clone the repository
git clone https://github.com/ChimdiWalter/Pathology_Atlas.git
cd Pathology_Atlas

# Create conda environment
conda env create -f environment.yml
conda activate pathology-atlas

# Or using pip
pip install -r requirements.txt
```

## Data Access

| Dataset | Source | Access |
|---------|--------|--------|
| TCGA-BRCA WSIs + RNA-seq | [GDC Portal](https://portal.gdc.cancer.gov/) | Public (dbGaP for controlled) |
| TCGA-LUAD WSIs + RNA-seq | [GDC Portal](https://portal.gdc.cancer.gov/) | Public (dbGaP for controlled) |
| CPTAC-BRCA RNA-seq | [PDC Portal](https://pdc.cancer.gov/) | Public |
| OpenTME features | [HuggingFace](https://huggingface.co/datasets/Aignostics/OpenTME) | Public |
| Pre-computed embeddings | Zenodo (see below) | Public |

Pre-computed patient-level embeddings and atlas results will be deposited on Zenodo. See the manuscript Data Availability section for the DOI link.

## Usage

```bash
# 1. Extract tile embeddings (requires WSI files)
python src/atlas/chart_construction.py --config configs/default_config.yaml

# 2. Run gene discovery
python src/discovery/monotonic_genes.py --atlas-dir results/ --output results/tables/

# 3. Run null-model validation
python src/validation/null_models.py --n-permutations 100 --output results/tables/

# 4. Generate figures
python src/figures/generate_all_figures.py --results-dir results/ --output results/figures/
```

## Foundation Model Backbones

Nine frozen pretrained backbones are evaluated:

| Backbone | Dim | Type |
|----------|-----|------|
| DINOv2 ViT-S/14 | 384 | General-purpose self-supervised |
| DINOv2 ViT-B/14 | 768 | General-purpose self-supervised |
| DINOv2 ViT-L/14 | 1024 | General-purpose self-supervised |
| Phikon | 768 | Histopathology foundation model |
| Phikon-v2 | 1024 | Histopathology foundation model |
| UNI | 1024 | Histopathology foundation model |
| CONCH | 512 | Histopathology foundation model |
| DINOv2+HES random | 32 | Learned low-dimensional projection |
| DINOv2+HES trained | 32 | Learned low-dimensional projection |

## Citation

If you use this code or the atlas framework in your research, please cite:

```bibtex
@article{ndubuisi2026geometric,
  title={Geometric Decoding of Pathology Foundation Models Reveals
         Morphology-Encoded Gene Programmes in Breast Cancer},
  author={Ndubuisi, Chimdi Walter},
  journal={bioRxiv},
  year={2026},
  note={Preprint}
}
```

## License

This project is licensed under the MIT License. See [LICENSE](LICENSE) for details.

## Contact

Chimdi Walter Ndubuisi — cnptp@missouri.edu
