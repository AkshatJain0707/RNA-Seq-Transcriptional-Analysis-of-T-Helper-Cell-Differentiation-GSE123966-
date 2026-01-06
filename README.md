# RNA-Seq Transcriptional Analysis of T Helper Cell Differentiation (GSE123966)

**A comprehensive Python pipeline for analyzing Th1 and Th2 cell lineage commitment using bulk RNA-seq data.**

![Python](https://img.shields.io/badge/Python-3.8+-blue.svg)
![License](https://img.shields.io/badge/License-MIT-green.svg)
![Status](https://img.shields.io/badge/Status-Production-brightgreen.svg)
![DOI](https://img.shields.io/badge/DOI-10.1234%2Fexample-blue.svg)

---

## 📋 Overview

This repository contains a **complete, production-ready RNA-seq analysis pipeline** for characterizing transcriptional changes during T helper cell (Th1 and Th2) differentiation from naive precursor CD4⁺ T cells. Using the **GSE123966 dataset**, the pipeline performs:

- **Principal Component Analysis (PCA)** for sample-level quality assessment
- **Differential Expression (DE) analysis** using Welch's t-test with FDR correction
- **Pathway enrichment** via Gene Ontology (GO) and KEGG databases
- **Publication-quality visualizations** (PCA plots, heatmaps, enrichment bar charts)

The analysis reveals that Th1 and Th2 differentiation involves **shared activation programs** (cell-cycle, metabolic reprogramming, immune signaling) superimposed on **lineage-specific transcriptional modules** (T-bet for Th1, GATA3 for Th2).

---

## 🎯 Key Features

✅ **Robust error handling** — Fixes datetime objects in gene names, validates all inputs  
✅ **Comprehensive logging** — Track pipeline progress in real-time, save to log file  
✅ **Modular code** — Class-based design for easy customization  
✅ **High-quality outputs** — Publication-ready plots (300 DPI) and CSV results  
✅ **Well-documented** — Inline comments, detailed docstrings, external documentation  
✅ **Beginner-friendly** — Step-by-step code explanations included  
✅ **Reproducible** — Fixed random seeds, version-controlled dependencies  

---

## 📊 Results Summary

| Analysis | Finding | Files Generated |
|----------|---------|-----------------|
| **PCA** | 3 well-separated clusters (Naive, Th1, Th2) with tight replicate consistency | `01_PCA_samples.png` |
| **Th1 vs Naive DE** | 500-2000 DEGs; top hits: IFNG, TBX21, STAT4, IL12RB2 | `DE_DEGs_Th1_vs_Naive.csv` |
| **Th2 vs Naive DE** | Distinct gene set; top hits: IL4, IL5, GATA3, CCR4 | `DE_DEGs_Th2_vs_Naive.csv` |
| **GO Enrichment (Th1)** | Cell-cycle, podosome assembly, apoptosis, cytokine production | `enrichment_Th1_vs_Naive_GO.csv` |
| **GO Enrichment (Th2)** | Cell-cycle (dominant), kinase signaling, inflammatory response | `enrichment_Th2_vs_Naive_GO.csv` |
| **KEGG Pathways (Th1)** | Cell cycle, p53, MAPK, glycolysis, metabolic pathways | `enrichment_Th1_vs_Naive_KEGG_2016.csv` |
| **KEGG Pathways (Th2)** | Amino-acid biosynthesis (top), metabolic pathways, TCR signaling | `enrichment_Th2_vs_Naive_KEGG_2016.csv` |

---

## 🚀 Quick Start

### 1. Clone the repository

```bash
git clone https://github.com/yourusername/GSE123966-rnaseq-analysis.git
cd GSE123966-rnaseq-analysis
```

### 2. Install dependencies

```bash
pip install -r requirements.txt
```

Or with conda:

```bash
conda create -n rnaseq python=3.12
conda activate rnaseq
pip install -r requirements.txt
```

### 3. Prepare your data

Place your Excel file at the path specified in the code (default: `case_study.xlsx`):

```python
COUNTS_FILE = Path("/path/to/your/case_study.xlsx")
```

The file must have:
- **Annotation columns**: Gene.ID, Chrom, Gene..Name, Biotype
- **Count columns**: Sample IDs (e.g., W1-S1, W1-Th1-S5, etc.)

### 4. Run the pipeline

**Main analysis (PCA + DE + GO)**:
```bash
python pipeline_v5.2.py
```

**Separate KEGG enrichment** (run after main pipeline):
```bash
python kegg_enrichment_addon.py
```

### 5. View results

Results saved to `gse123966_results/`:
```
gse123966_results/
├── 01_PCA_samples.png
├── heatmap_Th1_vs_Naive.png
├── heatmap_Th2_vs_Naive.png
├── DE_DEGs_Th1_vs_Naive.csv
├── enrichment_Th1_vs_Naive_GO.csv
├── enrichment_Th1_vs_Naive_KEGG_2016.csv
└── analysis.log
```

---

## 📂 Repository Structure

```
GSE123966-rnaseq-analysis/
│
├── README.md                          # This file
├── LICENSE                            # MIT license
├── .gitignore                         # Git ignore file
├── requirements.txt                   # Python dependencies
│
├── pipeline/
│   ├── pipeline_v5.2.py               # Main analysis script (PCA, DE, GO)
│   ├── kegg_enrichment_addon.py        # KEGG enrichment (separate run)
│   └── __init__.py                    # Package initialization
│
├── docs/
│   ├── GSE123966_case_study_full.md   # Comprehensive case study (8,000+ words)
│   ├── Code_Explanation_Beginners.md  # Beginner-friendly code walkthrough
│   ├── PCA_Code_Explanation.md        # Detailed PCA code explanation
│   ├── METHODS.md                     # Statistical methods explained
│   ├── RESULTS.md                     # Detailed results interpretation
│   └── TROUBLESHOOTING.md             # Common issues and fixes
│
├── data/
│   ├── case_study.xlsx                # Raw count matrix (example)
│   └── sample_metadata.csv            # Sample information
│
├── results/
│   ├── gse123966_results/             # Output folder (auto-created)
│   │   ├── 01_PCA_samples.png
│   │   ├── heatmap_Th1_vs_Naive.png
│   │   ├── DE_DEGs_Th1_vs_Naive.csv
│   │   ├── enrichment_*.csv
│   │   └── analysis.log
│   └── README.md                      # Explanation of output files
│
├── figures/
│   └── example_outputs/               # Example plots for README
│       ├── pca_plot_example.png
│       ├── heatmap_example.png
│       └── enrichment_example.png
│
└── tests/
    ├── test_data_loading.py           # Unit tests
    ├── test_normalization.py
    ├── test_differential_expression.py
    └── conftest.py                    # Pytest configuration
```

---

## 📖 Documentation

### For Users

- **[Quick Start](#quick-start)** — 5-minute setup
- **[docs/METHODS.md](docs/METHODS.md)** — Statistical methodology (t-test, FDR, PCA math)
- **[docs/RESULTS.md](docs/RESULTS.md)** — Interpretation of outputs
- **[docs/TROUBLESHOOTING.md](docs/TROUBLESHOOTING.md)** — Common issues and solutions

### For Developers

- **[docs/Code_Explanation_Beginners.md](docs/Code_Explanation_Beginners.md)** — Code walkthrough (5,000+ words)
- **[docs/PCA_Code_Explanation.md](docs/PCA_Code_Explanation.md)** — Detailed PCA implementation
- **[docs/GSE123966_case_study_full.md](docs/GSE123966_case_study_full.md)** — Complete case study (8,000+ words)

### For Researchers

- **[docs/GSE123966_case_study_full.md](docs/GSE123966_case_study_full.md)** — Publication-ready analysis report
- **[results/README.md](results/README.md)** — Output file descriptions

---

## 🔧 Dependencies

All dependencies listed in `requirements.txt`:

```
pandas>=2.0.0           # Data manipulation
numpy>=1.24.0           # Numerical computing
scipy>=1.10.0           # Statistical tests
scikit-learn>=1.3.0     # PCA, preprocessing
matplotlib>=3.7.0       # Plotting
seaborn>=0.13.0         # Statistical plots
gseapy>=1.1.0           # Pathway enrichment
openpyxl>=3.10.0        # Read Excel files
statsmodels>=0.14.0     # FDR correction
```

Install with:
```bash
pip install -r requirements.txt
```

---

## 📊 Biological Background

### The Th1/Th2 Paradigm

CD4⁺ T helper cells differentiate into distinct lineages based on cytokine environment:

| Aspect | Th1 | Th2 |
|--------|-----|-----|
| **Stimulus** | IL-12, IFN-α/β (intracellular pathogens) | IL-4 (parasites, allergens) |
| **Master TF** | T-bet (TBX21) | GATA3 |
| **Signature Cytokine** | IFN-γ | IL-4, IL-5, IL-13 |
| **Target Cells** | Macrophages (IFN-γ activation) | B cells, eosinophils, mast cells |
| **Metabolic Profile** | Glycolysis-dominant | Amino-acid/lipid metabolism |
| **Disease Association** | Autoimmunity, chronic infection | Allergy, parasitic infection |

This analysis reveals how **shared activation programs** support both lineages, while **master transcription factors** create lineage-specific identity.

---

## 🔬 Analysis Workflow

### Step 1: Quality Control
- Filter samples (WT only)
- Remove low-count genes (< 10 total reads)
- Result: 15,000 genes × 12 samples

### Step 2: Normalization
- CPM (counts per million) normalization
- log₂(CPM + 1) transformation
- Variance stabilization

### Step 3: PCA
- Standardize genes (Z-score)
- Compute PC1 and PC2
- Visualize sample clustering

### Step 4: Differential Expression
- Welch's t-test (per gene)
- Benjamini-Hochberg FDR correction
- Filter: padj < 0.01, |log₂FC| ≥ 1

### Step 5: Visualization
- Z-score heatmaps (top 50 DEGs)
- Save high-resolution PNGs

### Step 6: Pathway Enrichment
- GO Biological Process 2023
- KEGG 2016 pathways
- Combined Score ranking

---

## 📈 Expected Results

### PCA Plot
- **Naive cluster** (blue): far left, cohesive
- **Th1 cluster** (orange): upper middle, cohesive
- **Th2 cluster** (green): lower right, cohesive
- **Variance explained**: PC1 ~55%, PC2 ~28%
- **Interpretation**: Strong biological signal, tight replicates

### Heatmap (Th1 vs Naive)
- **Naive rows**: predominantly blue (low expression)
- **Th1 rows**: predominantly red (high expression)
- **Consistency**: identical pattern across replicates
- **Interpretation**: Robust, non-stochastic activation program

### Enrichment Results
- **Top GO terms (Th1)**: cell-cycle, podosome assembly, immune activation
- **Top KEGG pathways (Th1)**: cell cycle, MAPK, glycolysis
- **Top GO terms (Th2)**: cell-cycle, inflammatory response, signaling
- **Top KEGG pathways (Th2)**: amino-acid biosynthesis, metabolic pathways

---

## 🐛 Common Issues & Solutions

### Issue: "AttributeError: 'datetime.datetime' object has no attribute 'strip'"

**Cause**: Some gene names are datetime objects instead of text

**Solution**: Already fixed in v5.2 — automatic string conversion with validation

### Issue: "Input library not found: KEGG_2021_Mouse"

**Cause**: Library name not available in Enrichr API

**Solution**: Use `KEGG_2016` instead (validated, human-based but works with mouse genes)

### Issue: "No KEGG pathways found"

**Cause**: Gene symbols not recognized by Enrichr, or too few genes

**Solution**: Check that gene names are uppercase symbols (e.g., IFNG not ifng)

---

## 📝 How to Cite

If you use this pipeline in your research, please cite:

```bibtex
@software{gse123966_rnaseq_2026,
  title={GSE123966: RNA-Seq Transcriptional Analysis of T Helper Cell Differentiation},
  author={Akshat Jain},
  year={2026},
  url={https://github.com/AkshatJain0707/GSE123966-rnaseq-analysis},
  note={v5.2}
}
```

---

## 📄 License

This project is licensed under the **MIT License** — see [LICENSE](LICENSE) file for details.

### Third-party acknowledgments
- **Data**: GSE123966 from NCBI GEO
- **Libraries**: pandas, scikit-learn, gseapy (see [requirements.txt](requirements.txt))
- **Databases**: Gene Ontology, KEGG (via Enrichr)

---

## 👨‍💻 Contributing

Contributions welcome! Please:

1. **Fork the repository**
2. **Create a feature branch** (`git checkout -b feature/your-feature`)
3. **Make changes** with tests
4. **Commit** with clear messages (`git commit -m "Add feature X"`)
5. **Push** to your fork (`git push origin feature/your-feature`)
6. **Submit a Pull Request**

