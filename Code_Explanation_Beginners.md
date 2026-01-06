# RNA-Seq Analysis Pipeline: Code Explanation for Beginners
## GSE123966 Th Cell Differentiation Project

---

## PART 1: WHAT IS THIS CODE DOING? (Big Picture)

Imagine you have a spreadsheet with:
- **Rows** = genes (ENSMUG00000034088, ENSMUG00000023456, etc.)
- **Columns** = samples (W1-Naive, W1-Th1, W2-Th1, etc.)
- **Values** = how much each gene is expressed in each sample

### The code does this:

1. **Load the spreadsheet** from Excel
2. **Clean the data** (remove junk, fix broken columns)
3. **Normalize** (make samples comparable)
4. **Visualize** with a PCA plot (are samples clustered correctly?)
5. **Find differences** (which genes are turned ON in Th1 but OFF in Naive?)
6. **Understand what those genes do** (enrichment = "what pathways are active?")
7. **Save all pictures and tables** to a folder

**Think of it like a detective story:**
- Data = crime scene evidence
- PCA = initial scene overview ("samples separate into 3 groups")
- DE analysis = finding the key clues ("these genes change")
- Enrichment = understanding the motive ("these genes are involved in immune signaling")

---

## PART 2: KEY CONCEPTS FOR BEGINNERS

### 2.1 What is RNA-Seq Data?

**mRNA** = messenger RNA copied from DNA, tells the cell to make proteins.

**High mRNA level** = gene is "turned ON" = lots of protein being made

**Low mRNA level** = gene is "turned OFF" = little protein

**RNA-Seq** = machine reads all mRNA in a cell, counts how many copies of each gene are present

**Result**: a table where each number = count of reads

---

### 2.2 What is Log2 CPM?

**Raw counts** = huge numbers, hard to compare (sample A has 10,000 reads total, sample B has 20,000)

**CPM = Counts Per Million**

```
CPM = (count / total_reads) × 1,000,000
```

**Why?** Makes samples comparable (100 reads in a 20M-read sample = less than 100 reads in a 10M sample)

**Log2(CPM + 1)**:
- `+1` = avoid log(0), which is undefined
- `log2` = compress large numbers, makes data more "normal" (bell-shaped)
- Math: log2(100) = 6.6, log2(1000) = 10. Huge differences become smaller differences.

**Result**: a table where each value = normalized gene expression (ready for statistical tests)

---

### 2.3 What is PCA?

**PCA = Principal Component Analysis**

Think of a classroom with 30 students:
- You measure: height, weight, age, IQ, math score, music score, sports score
- That's 7 measurements per student = 7 dimensions

**PCA asks**: "Can I draw a picture in 2D (just x and y axis) that shows which students are similar?"

**How?** Find the directions where students vary the most:
- **PC1** (x-axis) = biggest source of variation
- **PC2** (y-axis) = second-biggest source of variation

**In RNA-seq:**
- You have ~15,000 genes = 15,000 measurements per sample
- PCA collapses this to 2D: PC1 and PC2
- Plot shows: which samples are close together? (should be replicates) which are far apart? (should be different conditions)

**What you see:**
- Blue points (Naive) = clustered together = similar to each other
- Orange points (Th1) = clustered together = similar to each other
- Green points (Th2) = clustered together = similar to each other
- **Conclusion**: Good! The differentiation worked; replicates are consistent.

---

### 2.4 What is Z-Score?

**Example:**
- Gene A values in samples: 10, 20, 15, 25, 30 (messy)
- Mean = 20, Std Dev = 8

For sample with value 30:
```
Z-score = (30 - 20) / 8 = 1.25
```

**What it means**: This sample's expression is 1.25 standard deviations **above** the gene's average.

**In heatmaps:**
- Z-score of +2 (red) = very high expression
- Z-score of 0 (white) = average expression
- Z-score of -2 (blue) = very low expression

**Why use it?** Different genes have different baselines (gene A expressed 1000x, gene B expressed 10x). Z-score puts them on the same scale.

---

### 2.5 What is Welch's t-test?

**Question**: "Are the expression levels of gene X truly different between Naive and Th1, or just random noise?"

**Data**:
- Naive samples: gene X has values [5, 6, 7]
- Th1 samples: gene X has values [100, 110, 95]

**t-test does this:**
```
t = (mean_Th1 - mean_Naive) / (noise estimate)
t = (101.7 - 6) / small_number = large number
```

**Large t → small p-value → "probably not random noise, likely real difference"**

**Welch's version**: doesn't assume both groups have equal variance (realistic; Naive and Th1 may be noisier in different ways)

---

### 2.6 What is FDR Correction?

**Problem**: You test 15,000 genes. Even if genes are unchanged, ~5% will have p < 0.05 just by random chance.

**FDR = False Discovery Rate**

Example: test 15,000 genes, 1,500 genes have p < 0.05
- Expected false positives = 0.05 × 1,500 = 75
- If FDR = 0.01 (1%), you tolerate max 1% false positives
- So you keep: ~1,500 - 15 = ~1,485 genes

**adjusted p-value** = p-value corrected for multiple testing

**Simpler rule**: use padj < 0.01 instead of p < 0.05

---

### 2.7 What is Log2 Fold-Change?

**Fold-change** = ratio of high to low

**Example**:
- Naive: gene expressed at level 10
- Th1: gene expressed at level 40
- Fold-change = 40 / 10 = 4-fold up

**Log2 fold-change**:
```
log2(4) = 2
```

**Why log2?**
- 2-fold up = log2(2) = +1
- 2-fold down = log2(0.5) = -1
- **Symmetric!** Down and up on opposite sides of 0

**Threshold** |log2FC| ≥ 1:
- Means at least 2-fold change (biologically meaningful)
- Filters out genes that are statistically significant but tiny changes

---

## PART 3: CODE WALKTHROUGH (Line by Line)

### 3.1 Imports (top of file)

```python
import pandas as pd
import numpy as np
from scipy import stats
import matplotlib.pyplot as plt
import seaborn as sns
import gseapy as gp
```

**Translation**:
- `pandas (pd)`: read Excel, organize data in tables
- `numpy (np)`: math on big arrays
- `scipy.stats`: statistical tests (t-test, etc.)
- `matplotlib, seaborn`: draw pictures
- `gseapy (gp)`: pathway enrichment (GO, KEGG)

---

### 3.2 Configuration Class

```python
class PipelineConfig:
    COUNTS_FILE = Path("/content/drive/MyDrive/.../case study.xlsx")
    OUTPUT_DIR = Path("gse123966_results")
    USE_WT_ONLY = True
    MIN_COUNTS_PER_GENE = 10
    ALPHA_FDR = 0.01
    LFC_THRESHOLD = 1.0
```

**What is this?** A box labeled "SETTINGS" containing all the important numbers.

| Setting | Meaning | Why? |
|---------|---------|------|
| `COUNTS_FILE` | Path to your data | Tell Python where the file is |
| `OUTPUT_DIR` | Folder for results | Keep results organized |
| `USE_WT_ONLY` | Keep only WT samples | Ignore KO samples (if present) |
| `MIN_COUNTS_PER_GENE` | Drop genes < 10 total reads | Remove noise |
| `ALPHA_FDR` | Significance threshold | 1% false discovery rate |
| `LFC_THRESHOLD` | Min |fold-change| | Must be ≥2-fold change |

**Why use a class?** Easy to change one number instead of searching the whole code.

---

### 3.3 Setup Logging

```python
def setup_logging(output_dir: Path):
    log_file = output_dir / 'analysis.log'
    logger = logging.getLogger('GSE123966')
    logger.setLevel(logging.DEBUG)
    
    # Create file handler
    fh = logging.FileHandler(log_file)
    fh.setLevel(logging.DEBUG)
    
    # Create console handler
    ch = logging.StreamHandler()
    ch.setLevel(logging.INFO)
    
    logger.addHandler(ch)
    logger.addHandler(fh)
    return logger
```

**What is this?** Creates a **logger** that prints progress messages.

**Where does it print?**
1. **Console** (screen) — shows progress while code runs
2. **Log file** — saves a record for later

**Example output**:
```
2026-01-03 09:23:42 | GSE123966 | INFO | ✓ Loaded 20000 genes × 12 samples
2026-01-03 09:24:01 | GSE123966 | INFO | ✓ Normalized to CPM and log2-transformed
```

---

### 3.4 Load Data

```python
def load_counts_and_annotation(path: Path, logger):
    df = pd.read_excel(path)  # Read Excel file
    df.columns = [c.strip().replace(' ', '.') for c in df.columns]
    # Clean column names (remove spaces)
    
    annot_cols = ['Gene.ID', 'Chrom', 'Gene..Name', 'Biotype']
    
    # Extract annotation (metadata about genes)
    annot = df[annot_cols].copy().rename(columns={
        'Gene.ID': 'gene_id', 
        'Chrom': 'chrom', 
        'Gene..Name': 'gene_name', 
        'Biotype': 'biotype'
    })
    
    # Extract counts (expression numbers)
    counts = df.drop(columns=annot_cols).copy()
```

**Step by step**:

1. `pd.read_excel(path)` = Open Excel file, read into table
2. Clean column names (spaces → periods)
3. Split table into two:
   - **annot** = gene metadata (ID, name, chromosome, type)
   - **counts** = expression numbers

**Critical fix**:
```python
annot['gene_name'] = annot['gene_name'].astype(str).str.strip()
```

This line fixes the datetime error you had:
- `.astype(str)` = force everything to text
- `.str.strip()` = remove extra spaces
- Some cells contained datetime objects instead of text; this converts them

---

### 3.5 Extract Sample Metadata

```python
def extract_metadata_from_sample_ids(sample_ids: List[str], logger):
    metadata_list = []
    
    for sample_id in sample_ids:
        # Figure out condition (Naive/Th1/Th2) from the name
        condition = 'Th1' if 'Th1' in sample_id else \
                   'Th2' if 'Th2' in sample_id else \
                   'Naive' if re.search(r'-S\d+$', sample_id) else None
        
        # Figure out genotype (WT/KO) from first letter
        genotype = 'WT' if sample_id.startswith('W') else \
                   'KO' if sample_id.startswith('K') else None
        
        if not condition or not genotype:
            raise ValueError(f"Cannot parse: {sample_id}")
        
        metadata_list.append({
            'sample_id': sample_id, 
            'condition': condition, 
            'genotype': genotype
        })
    
    meta = pd.DataFrame(metadata_list)
    return meta
```

**What is this?** Reads sample names and figures out what they are.

**Example**:
- Sample name: `W1-Th1-S5`
- `W` at start → genotype = WT
- `Th1` in name → condition = Th1

**Result**: A small table like:

| sample_id | condition | genotype |
|-----------|-----------|----------|
| W1-S1 | Naive | WT |
| W1-Th1-S5 | Th1 | WT |
| W2-Th2-S9 | Th2 | WT |

This is used later to group samples for analysis.

---

### 3.6 Quality Control: Filter Data

```python
def filter_samples_and_genes(counts, annot, meta, logger):
    # Keep only WT samples
    if PipelineConfig.USE_WT_ONLY:
        wt_samples = meta[meta['genotype'] == 'WT'].index.tolist()
        counts = counts[wt_samples]
        meta = meta.loc[wt_samples]
    
    # Remove genes with very low counts
    keep_genes = counts.sum(axis=1) >= PipelineConfig.MIN_COUNTS_PER_GENE
    # (sum across all samples, must be ≥10)
    
    counts = counts[keep_genes]
    annot = annot[keep_genes]
    
    return counts, annot, meta
```

**What happens**:

1. **Filter samples**: Keep only WT (drop KO if present)
   - Before: 12 samples (6 WT, 6 KO)
   - After: 6 samples (6 WT)

2. **Filter genes**: Remove genes with < 10 total reads across all samples
   - Why? Low-count genes = mostly noise, waste computational power
   - Before: 20,000 genes
   - After: ~15,000 genes (realistic drop for mammalian data)

---

### 3.7 Normalization: CPM

```python
def normalize_to_log_cpm(counts, logger):
    lib_size = counts.sum(axis=0)  # Total reads per sample
    # axis=0 means sum down columns (samples)
    
    cpm = counts.div(lib_size, axis=1) * 1e6
    # Divide each count by library size, multiply by million
    # Example: count=500, lib_size=10M → CPM = (500/10M)*1M = 50
    
    log_cpm = np.log2(cpm + 1)
    # log2 transform. +1 to avoid log(0)
    
    return log_cpm
```

**Visual example**:

| Gene | Sample A (10M reads) | Sample B (20M reads) |
|------|----------------------|----------------------|
| Gene X raw count | 500 | 500 |
| Gene X CPM | (500/10M)×1M = 50 | (500/20M)×1M = 25 |
| **Why?** | 500 in a small library = relatively abundant | 500 in a large library = relatively rare |

**Log2 transformation**:
```
log2(50 + 1) = log2(51) ≈ 5.67
log2(25 + 1) = log2(26) ≈ 4.70
```

Result: stabilized variance, more normal distribution, ready for t-tests.

---

### 3.8 PCA: Standardization and Fitting

```python
def run_pca_and_plot(expr_log, meta, output_path, logger):
    # Standardize (Z-score each gene across samples)
    scaler = StandardScaler()
    expr_scaled = scaler.fit_transform(expr_log.T)
    # .T = transpose (genes→columns, samples→rows for sklearn)
    
    # Run PCA
    pca = PCA(n_components=2)
    pcs = pca.fit_transform(expr_scaled)
    var_exp = pca.explained_variance_ratio_ * 100
    # How much variance each PC explains (%)
    
    # Create dataframe of PC1, PC2 with metadata
    pca_df = pd.DataFrame(pcs, columns=['PC1', 'PC2'], 
                          index=expr_log.columns).join(meta)
```

**What happens**:

1. `StandardScaler().fit_transform()` = Z-score transformation
   - Each gene: subtract mean, divide by std dev
   - Result: each gene has mean=0, std=1

2. `PCA(n_components=2)` = compute first 2 principal components
   - Finds the "directions" of maximum variance in 15,000D space

3. `pca.fit_transform()` = project samples onto these 2 directions
   - Result: each sample now has 2 coordinates (PC1, PC2)

4. `pca.explained_variance_ratio_` = how much variance explained
   - Example: PC1=55%, PC2=30%
   - Together: 85% of variance in 2D!

---

### 3.9 Plotting PCA

```python
fig, ax = plt.subplots(figsize=(7, 6), dpi=72)
colors = {'Naive': '#1f77b4', 'Th1': '#ff7f0e', 'Th2': '#2ca02c'}

for condition in ['Naive', 'Th1', 'Th2']:
    mask = pca_df['condition'] == condition
    ax.scatter(pca_df.loc[mask, 'PC1'], 
               pca_df.loc[mask, 'PC2'], 
               label=condition, 
               s=150, 
               alpha=0.8, 
               color=colors[condition], 
               edgecolors='black')

ax.set_xlabel(f"PC1 ({var_exp[0]:.1f}%)", fontsize=12, fontweight='bold')
ax.set_ylabel(f"PC2 ({var_exp[1]:.1f}%)", fontsize=12, fontweight='bold')
ax.set_title('PCA: Naive vs Th1 vs Th2', fontsize=13, fontweight='bold')
ax.legend(frameon=True)
ax.grid(True, alpha=0.3)

fig.tight_layout()
fig.savefig(output_path, dpi=300, bbox_inches='tight')
plt.close()
```

**Simple explanation**:
1. Create a figure (blank canvas)
2. For each condition (Naive, Th1, Th2):
   - Find samples matching that condition
   - Plot as scatter points with color-coding
3. Add labels, title, grid
4. Save as PNG file

**Result**: The PCA plot you saw with 3 colored clusters!

---

### 3.10 Differential Expression (t-test)

```python
def compute_de_contrast(expr_log, meta, annot, contrast_level, 
                        control_level, label, logger):
    # Get indices for each group
    idx_contrast = meta['condition'] == contrast_level  # Th1
    idx_control = meta['condition'] == control_level    # Naive
    
    # Get expression matrices for each group
    expr_contrast = expr_log.loc[:, idx_contrast]
    expr_control = expr_log.loc[:, idx_control]
    # .loc[:, idx] = "all rows, columns matching idx"
    
    # For each gene, run t-test
    results = []
    for gene_id in expr_log.index:
        x1 = expr_contrast.loc[gene_id].values  # Th1 values
        x2 = expr_control.loc[gene_id].values   # Naive values
        
        # Welch's t-test
        t_stat, p_val = stats.ttest_ind(x1, x2, equal_var=False, 
                                        nan_policy='omit')
        if np.isnan(p_val):
            p_val = 1.0
        
        # Log2 fold-change
        log2fc = x1.mean() - x2.mean()
        
        results.append({
            'gene_id': gene_id, 
            'log2FC': log2fc, 
            'pvalue': p_val
        })
    
    res_df = pd.DataFrame(results)
    
    # FDR correction
    res_df['padj'] = multipletests(res_df['pvalue'], 
                                   method='fdr_bh')[1]
```

**Step by step**:

1. **Filter by condition**:
   - Th1 columns: W1-Th1-S5, W1-Th1-S6, W2-Th1-S9, ...
   - Naive columns: W1-S1, W1-S2, W2-S3, ...

2. **For each of 15,000 genes**:
   - Get log-CPM values for Th1 samples: [6.2, 6.5, 6.3, ...]
   - Get log-CPM values for Naive samples: [2.1, 1.9, 2.4, ...]
   - Run t-test: "Are these different?"
   - Compute fold-change: 6.3 - 2.1 = 4.2 (Th1 is 2^4.2 ≈ 18× higher)

3. **FDR correction**: Adjust p-values for multiple testing
   - 15,000 tests → expects ~750 false positives at p=0.05
   - FDR=0.01 → expects ~150 false positives at padj=0.01
   - More conservative, more trustworthy

4. **Save results**: CSV files with all genes + stats

---

### 3.11 Find DEGs

```python
# All genes with statistics
all_genes = res_df.merge(annot.reset_index(), on='gene_id', how='left')
all_genes.to_csv(PipelineConfig.OUTPUT_DIR / 
                 f'DE_all_genes_{label}.csv', index=False)

# Only significant DEGs
degs = all_genes[
    (all_genes['padj'] < 0.01) & 
    (all_genes['log2FC'].abs() >= 1.0)
].copy()
degs.to_csv(PipelineConfig.OUTPUT_DIR / 
            f'DE_DEGs_{label}.csv', index=False)
```

**Filtering**:
- `padj < 0.01`: statistically significant (FDR 1%)
- `|log2FC| >= 1.0`: at least 2-fold change (biologically significant)

**Result**: 
- Before filtering: 15,000 genes
- After filtering: maybe 500-2000 DEGs (depends on condition)

---

### 3.12 Heatmap: Z-Score Normalization

```python
def plot_heatmap_degs(expr_log, degs, meta, label, logger):
    top_genes = degs.nsmallest(50, 'padj')['gene_id'].tolist()
    # Get top 50 DEGs (sorted by p-value, most significant first)
    
    mat = expr_log.loc[top_genes]
    # Expression matrix: 50 genes × 12 samples
    
    # Z-score normalization (row-wise)
    mat_z = mat.sub(mat.mean(axis=1), axis=0) \
               .div(mat.std(axis=1) + 1e-8, axis=0)
    # For each gene:
    #   - Subtract mean expression
    #   - Divide by std dev
    # Result: each gene has mean=0, std=1
```

**Example (one gene)**:

| Sample | Raw log-CPM | Z-score |
|--------|-----------|---------|
| W1-S1 (Naive) | 2.0 | -2.0 |
| W1-S2 (Naive) | 2.1 | -1.9 |
| W1-Th1-S5 | 6.0 | +1.5 |
| W1-Th1-S6 | 6.2 | +1.7 |

**Why Z-score?** 
- Gene A baseline = 10 (big numbers)
- Gene B baseline = 1 (small numbers)
- Z-score puts them on same scale (both -2 to +2)

---

### 3.13 Draw Heatmap

```python
fig, ax = plt.subplots(figsize=(10, max(8, 0.15 * len(top_genes))), dpi=72)
sns.heatmap(mat_z, cmap='RdBu_r', center=0, vmin=-2, vmax=2, 
            cbar_kws={'label': 'Z-score'}, ax=ax)
ax.set_title(f'Top {len(top_genes)} DE Genes: {label}', fontweight='bold')

fig.tight_layout()
fig.savefig(PipelineConfig.OUTPUT_DIR / f'heatmap_{label}.png', 
            dpi=300, bbox_inches='tight')
plt.close()
```

**Parameters**:
- `cmap='RdBu_r'`: Red (high) to Blue (low) colormap
- `center=0`: White = 0, blue = negative, red = positive
- `vmin=-2, vmax=2`: Scale from -2 to +2 Z-score
- `figsize`: height scales with number of genes (more genes = taller plot)

**Result**: The heatmap PNGs you downloaded!

---

### 3.14 Pathway Enrichment: Extract Gene Names

```python
def run_enrichment(degs, label, logger):
    # Extract gene names and clean them
    genes_raw = degs['gene_name'].dropna().tolist()
    genes = []
    
    for g in genes_raw:
        try:
            g_str = str(g).strip()
            if g_str and g_str.lower() != 'nan' and len(g_str) > 0:
                genes.append(g_str)
        except:
            continue
    
    genes = list(set(genes))  # Remove duplicates
```

**Critical fix**:
- Some cells have datetime objects instead of text
- `str(g)` forces conversion to text
- `.strip()` removes spaces
- Check for "nan" string
- `try/except` catches any remaining errors

**Result**: Clean list of gene symbols like: ['IFNG', 'STAT4', 'TBX21', 'IL2', ...]

---

### 3.15 Enrichment Analysis: Enrichr

```python
    enr = gp.enrichr(
        gene_list=genes,
        gene_sets=['GO_Biological_Process_2023'],
        organism='Mouse',
        outdir=None,
        cutoff=0.05
    )
```

**What is Enrichr?**
- Database of gene sets (GO terms, KEGG pathways, etc.)
- You give it: a list of your genes
- It returns: "Which GO terms appear in your list more than random?"

**Parameters**:
- `gene_list`: Your DEGs
- `gene_sets`: Which database to use (GO BP, KEGG, etc.)
- `organism`: Mouse (not human)
- `cutoff=0.05`: Only report pathways with p < 0.05

**Output**: Table with columns:
- **Term**: "Positive Regulation Of Cytokine Production"
- **Overlap**: "45/789" (45 of your genes in this pathway)
- **Adjusted P-value**: statistical significance
- **Combined Score**: integration of p-value and overlap size

---

### 3.16 Save Enrichment Results

```python
    if enr is not None and hasattr(enr, 'results') and \
       enr.results is not None and len(enr.results) > 0:
        res = enr.results.copy()
        csv_path = PipelineConfig.OUTPUT_DIR / \
                   f'enrichment_{label}_GO.csv'
        res.to_csv(csv_path, index=False)
        logger.info(f"✓ {len(res)} GO terms saved")
```

**Safety checks**:
- `enr is not None`: API didn't crash
- `hasattr(enr, 'results')`: Results table exists
- `enr.results is not None`: Results are not empty
- `len(enr.results) > 0`: At least 1 result

If any check fails, skip (don't crash).

---

## PART 4: THE MAIN FUNCTION (Orchestration)

```python
def main():
    print("\n" + "╔" + "="*78 + "╗")
    print("║" + "GSE123966 PIPELINE v5.2 (COMPLETELY FIXED)".center(78) + "║")
    print("╚" + "="*78 + "╝\n")
    
    PipelineConfig.OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    logger = setup_logging(PipelineConfig.OUTPUT_DIR)
    
    try:
        PipelineConfig.validate_and_prepare(logger)
        counts, annot = DataLoader.load_counts_and_annotation(
            PipelineConfig.COUNTS_FILE, logger)
        meta = DataLoader.extract_metadata_from_sample_ids(
            counts.columns.tolist(), logger)
        counts, annot, meta = QualityControl.filter_samples_and_genes(
            counts, annot, meta, logger)
        expr_log = Normalization.normalize_to_log_cpm(counts, logger)
        PCAAnalysis.run_pca_and_plot(
            expr_log, meta, PipelineConfig.OUTPUT_DIR / '01_PCA.png', logger)
        
        # Differential expression
        all_th1, degs_th1 = DifferentialExpression.compute_de_contrast(
            expr_log, meta, annot, 'Th1', 'Naive', 'Th1_vs_Naive', logger)
        all_th2, degs_th2 = DifferentialExpression.compute_de_contrast(
            expr_log, meta, annot, 'Th2', 'Naive', 'Th2_vs_Naive', logger)
        
        # Heatmaps
        Visualization.plot_heatmap_degs(
            expr_log, degs_th1, meta, 'Th1_vs_Naive', logger)
        Visualization.plot_heatmap_degs(
            expr_log, degs_th2, meta, 'Th2_vs_Naive', logger)
        
        # Enrichment
        PathwayEnrichment.run_enrichment(degs_th1, 'Th1_vs_Naive', logger)
        PathwayEnrichment.run_enrichment(degs_th2, 'Th2_vs_Naive', logger)
        
        logger.info("✓ PIPELINE COMPLETED SUCCESSFULLY")
```

**What is main() doing?**

It's like a recipe with steps:

1. ✅ Create output folder
2. ✅ Setup logging
3. ✅ Validate settings
4. ✅ Load data from Excel
5. ✅ Extract metadata (Naive/Th1/Th2)
6. ✅ Filter low-count samples/genes
7. ✅ Normalize to log-CPM
8. ✅ Run PCA, save plot
9. ✅ Find DEGs for Th1 vs Naive
10. ✅ Find DEGs for Th2 vs Naive
11. ✅ Draw heatmaps
12. ✅ Run pathway enrichment
13. ✅ Print "DONE!"

**Error handling**:
```python
try:
    # all the steps above
except Exception as e:
    logger.error(f"FATAL: {e}", exc_info=True)
    print(f"\n✗ FAILED: {e}\n")
    sys.exit(1)
```

If anything goes wrong, log the error and exit gracefully (don't crash mysteriously).

---

## PART 5: KEY MOMENTS THAT FIXED YOUR ERROR

### The Datetime Problem

**Original error**:
```
AttributeError: 'datetime.datetime' object has no attribute 'strip'
```

**Root cause**: Some cells in the `gene_name` column had datetime objects instead of text.

**The fix**:
```python
annot['gene_name'] = annot['gene_name'].astype(str).str.strip()
```

**Breaking it down**:
- `annot['gene_name']` = column with gene names
- `.astype(str)` = convert EVERYTHING to text (even datetime → string)
- `.str.strip()` = remove spaces from both ends (now safe because all are strings)

**Later in enrichment**:
```python
for g in genes_raw:
    g_str = str(g).strip()  # Safe now!
    if g_str and g_str.lower() != 'nan':
        genes.append(g_str)
```

This is defensive coding: try-except + multiple checks ensure no datetime sneaks through.

---

### The Gene Extraction Robustness

**Why test `g_str.lower() != 'nan'`?**

- Some gene names might literally be the string "NAN" (from Excel showing NaN)
- `.lower()` converts to lowercase ("NAN" → "nan")
- Check against "nan" catches it

**Why `list(set(genes))`?**

- `set()` removes duplicates
- If same gene appears twice in DEG list, use it only once for enrichment

---

## PART 6: SUMMARY

### What the Code Does (1 sentence each)

1. **Load**: Read Excel file, extract counts and metadata
2. **Clean**: Remove low-count genes, keep only WT samples
3. **Normalize**: Convert to CPM, log-transform
4. **Explore**: Run PCA to check sample clustering
5. **Compare**: t-test each gene (Th1 vs Naive, Th2 vs Naive)
6. **Filter**: Keep genes with padj<0.01 and |log2FC|≥1
7. **Visualize**: Z-score heatmaps of top 50 DEGs
8. **Interpret**: Enrichment analysis (GO, KEGG pathways)
9. **Save**: All plots and tables to folder

### Key Concepts for Beginners

| Concept | Meaning | Example |
|---------|---------|---------|
| **Normalization** | Make samples comparable | CPM (reads per million) |
| **Log-transform** | Compress large numbers, stabilize variance | log2(CPM+1) |
| **PCA** | Collapse 15,000D data to 2D visualization | See if conditions cluster |
| **Z-score** | Standardize (mean=0, std=1) | In heatmaps: red=high, blue=low |
| **t-test** | Compare two groups statistically | "Is gene X different in Th1 vs Naive?" |
| **FDR** | Adjust p-values for multiple testing | Stricter threshold (padj<0.01 not p<0.05) |
| **Fold-change** | Ratio of high to low | 2-fold = gene is 2× higher |
| **Enrichment** | Overrepresentation of pathway genes | "These DEGs are involved in immune signaling" |

### Where Results Are Saved

```
gse123966_results/
├── analysis.log                           # Progress messages
├── 01_PCA_samples.png                     # PCA plot
├── heatmap_Th1_vs_Naive.png               # Gene expression heatmap
├── heatmap_Th2_vs_Naive.png               # Gene expression heatmap
├── DE_all_genes_Th1_vs_Naive.csv          # All genes with stats
├── DE_DEGs_Th1_vs_Naive.csv               # Top DEGs only
├── DE_all_genes_Th2_vs_Naive.csv          # All genes with stats
├── DE_DEGs_Th2_vs_Naive.csv               # Top DEGs only
├── enrichment_Th1_vs_Naive_GO.csv         # GO pathway terms
├── enrichment_Th1_vs_Naive_GO.png         # GO plot (if generated)
├── enrichment_Th2_vs_Naive_GO.csv         # GO pathway terms
├── enrichment_Th2_vs_Naive_GO.png         # GO plot (if generated)
├── enrichment_Th1_vs_Naive_KEGG_2016.csv  # KEGG pathways (if addon run)
├── enrichment_Th1_vs_Naive_KEGG_2016.png  # KEGG plot (if addon run)
├── enrichment_Th2_vs_Naive_KEGG_2016.csv  # KEGG pathways (if addon run)
└── enrichment_Th2_vs_Naive_KEGG_2016.png  # KEGG plot (if addon run)
```

---

**Congratulations!** You now understand the RNA-seq pipeline. The code is a practical example of how to turn raw data into biological insights. 🎉
