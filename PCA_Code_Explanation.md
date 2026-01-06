# PCA Analysis Code Explanation (Beginner-Friendly)
## From GSE123966 Pipeline

---

## 1. WHAT IS PCA? (Simple Version)

**Imagine**: You're in a classroom with 30 students. You measure 7 things about each student:
- Height
- Weight
- Age
- IQ
- Math score
- Music score
- Sports score

**Problem**: Hard to visualize 7 dimensions. Can't draw a 7D graph!

**PCA solution**: Find the 2 directions where students differ the most, then draw a 2D picture.

**In RNA-seq context**:
- Instead of 7 measurements per student, you have ~15,000 genes per sample
- PCA finds the 2 directions (PC1 and PC2) where samples differ the most
- Plot PC1 vs PC2, see which samples cluster together

---

## 2. THE PCA CODE: Step by Step

### 2.1 Import statements (at top of file)

```python
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
```

**What these do**:
- `PCA`: does the math
- `StandardScaler`: normalizes data before PCA
- `pandas`: manipulates data tables
- `matplotlib, seaborn`: drawing plots

---

### 2.2 The full function

```python
class PCAAnalysis:
    @staticmethod
    def run_pca_and_plot(expr_log, meta, output_path, logger):
        logger.info("STEP 4: PRINCIPAL COMPONENT ANALYSIS")
        logger.info("-"*80)
```

**What this does**:
- Defines a static method (can be called without creating an object)
- Takes 4 inputs:
  - `expr_log`: log-CPM expression matrix (genes × samples)
  - `meta`: metadata (sample names, conditions)
  - `output_path`: where to save the plot PNG
  - `logger`: for printing progress

---

## 3. THE PCA MATH: Step by Step

### 3.1 Transpose the matrix

```python
scaler = StandardScaler()
expr_scaled = scaler.fit_transform(expr_log.T)
```

**What is `.T`?**

`.T` = **transpose** = flip rows and columns

**Before transpose**:
```
         W1-S1  W1-Th1  W2-Th1
Gene1     2.5    6.1     6.3
Gene2     1.2    5.9     5.8
Gene3     3.0    7.2     6.9
(15,000 genes × 12 samples)
```

**After transpose** (`expr_log.T`):
```
        Gene1  Gene2  Gene3  ...  Gene15000
W1-S1    2.5    1.2    3.0   ...    4.1
W1-Th1   6.1    5.9    7.2   ...    6.5
W2-Th1   6.3    5.8    6.9   ...    6.4
(12 samples × 15,000 genes)
```

**Why?** Scikit-learn's PCA expects **samples as rows, features (genes) as columns**.[web:81]

---

### 3.2 Standardization (Z-score)

```python
scaler = StandardScaler()
expr_scaled = scaler.fit_transform(expr_log.T)
```

**What does `StandardScaler()` do?**

For each gene (column), it does:

```
z_score = (value - mean) / std_dev
```

**Example for Gene1**:
- Values across samples: [2.5, 6.1, 6.3, 2.2, 5.9, 6.8, 1.9, 7.1, 5.5, 2.3, 6.4, 6.2]
- Mean = 5.0
- Std Dev = 2.0

For W1-S1 (value 2.5):
```
z_score = (2.5 - 5.0) / 2.0 = -1.25
```

**After scaling, all genes**:
- Mean = 0
- Std Dev = 1
- Range typically -3 to +3

**Why?** PCA is sensitive to scale. If gene A ranges 0-1,000 and gene B ranges 0-10, gene A will dominate. Standardization makes all genes equally important.[web:81]

**Result**: `expr_scaled` is a 12×15,000 matrix of Z-scores

---

## 4. RUNNING PCA

### 4.1 Create PCA object and fit

```python
pca = PCA(n_components=2)
pcs = pca.fit_transform(expr_scaled)
```

**Line 1: `PCA(n_components=2)`**

Creates a PCA object configured to:
- Find the 2 most important directions (PC1 and PC2)
- Ignore PC3, PC4, ... (higher dimensions)

**Line 2: `pca.fit_transform(expr_scaled)`**

Does the actual math:
1. `fit()`: analyzes the data, finds PC1 and PC2 directions
2. `transform()`: projects each sample onto PC1 and PC2

**Result**: `pcs` is a 12×2 matrix:
```
         PC1     PC2
W1-S1   -95.2   -60.1
W1-Th1   +40.3   +45.2
W2-Th1   +38.5   +48.7
...
```

**Interpretation**:
- Each row = one sample
- Column 1 = that sample's PC1 coordinate
- Column 2 = that sample's PC2 coordinate

---

### 4.2 Get variance explained

```python
var_exp = pca.explained_variance_ratio_ * 100
```

**What is `explained_variance_ratio_`?**

It's a list: `[0.55, 0.28]` (example)

Meaning:
- PC1 explains **55%** of total variance
- PC2 explains **28%** of total variance
- Together: **83%** of variance in 2D!

**Multiply by 100** to get percentages for the plot labels.

---

## 5. CREATING THE DATAFRAME

```python
pca_df = pd.DataFrame(pcs, columns=['PC1', 'PC2'],
                      index=expr_log.columns).join(meta)
```

**Breaking this down**:

```python
pd.DataFrame(pcs, columns=['PC1', 'PC2'], index=expr_log.columns)
```

Creates a dataframe from `pcs`:

| Sample | PC1 | PC2 |
|--------|-----|-----|
| W1-S1 | -95.2 | -60.1 |
| W1-Th1 | +40.3 | +45.2 |
| W2-Th1 | +38.5 | +48.7 |

`.join(meta)`:

Adds metadata columns (condition, genotype):

| Sample | PC1 | PC2 | condition | genotype |
|--------|-----|-----|-----------|----------|
| W1-S1 | -95.2 | -60.1 | Naive | WT |
| W1-Th1 | +40.3 | +45.2 | Th1 | WT |
| W2-Th1 | +38.5 | +48.7 | Th2 | WT |

**Why?** Need the condition info to color-code the plot.

---

## 6. MAKING THE PLOT

### 6.1 Create figure and axes

```python
fig, ax = plt.subplots(figsize=(7, 6), dpi=72)
```

**What it does**:
- `fig` = the overall image/canvas
- `ax` = the actual plot area where you draw
- `figsize=(7, 6)` = 7 inches wide × 6 inches tall
- `dpi=72` = 72 dots per inch (screen resolution)

---

### 6.2 Define colors

```python
colors = {'Naive': '#1f77b4', 'Th1': '#ff7f0e', 'Th2': '#2ca02c'}
```

Maps each condition to a color:
- Naive = `#1f77b4` (blue)
- Th1 = `#ff7f0e` (orange)
- Th2 = `#2ca02c` (green)

---

### 6.3 Plot each condition

```python
for condition in ['Naive', 'Th1', 'Th2']:
    mask = pca_df['condition'] == condition
    ax.scatter(pca_df.loc[mask, 'PC1'], 
               pca_df.loc[mask, 'PC2'], 
               label=condition, 
               s=150, 
               alpha=0.8, 
               color=colors[condition], 
               edgecolors='black')
```

**Loop explanation**:

For each condition (Naive, Th1, Th2):

1. **`mask = pca_df['condition'] == condition`**

Creates a boolean mask:
```
[True, False, False, True, False, ...]  # Which rows match condition?
```

2. **`pca_df.loc[mask, 'PC1']`**

Selects only the PC1 values where mask is True (samples matching this condition)

3. **`ax.scatter(...)`**

Plots scatter points with:
- **x-axis**: PC1 values
- **y-axis**: PC2 values
- **label**: condition name (for legend)
- **s=150**: size of points (150 pixels)
- **alpha=0.8**: transparency (0=invisible, 1=opaque)
- **color**: from colors dict
- **edgecolors='black'**: black outline around each point

**What this produces**:
- All Naive samples as blue dots (clustered together)
- All Th1 samples as orange dots (clustered together)
- All Th2 samples as green dots (clustered together)

---

### 6.4 Add labels and title

```python
ax.set_xlabel(f"PC1 ({var_exp[0]:.1f}%)", fontsize=12, fontweight='bold')
ax.set_ylabel(f"PC2 ({var_exp[1]:.1f}%)", fontsize=12, fontweight='bold')
ax.set_title('PCA: Naive vs Th1 vs Th2', fontsize=13, fontweight='bold')
```

**Breaking this down**:

`f"PC1 ({var_exp[0]:.1f}%)"`

This is an **f-string** (formatted string):
- `var_exp[0]` = PC1 variance (e.g., 0.55)
- `:.1f` = format as decimal with 1 decimal place
- Result: "PC1 (55.0%)"

Same for PC2.

`ax.set_xlabel()`: sets x-axis label
`ax.set_ylabel()`: sets y-axis label
`ax.set_title()`: sets plot title

---

### 6.5 Add legend and grid

```python
ax.legend(frameon=True)
ax.grid(True, alpha=0.3)
```

**`ax.legend()`**:
- Shows a legend box with color codes (Naive=blue, Th1=orange, Th2=green)
- `frameon=True` = draw a border around the legend

**`ax.grid()`**:
- Add faint grid lines in background
- `alpha=0.3` = 30% opacity (faint)
- Helps read coordinates

---

### 6.6 Save the plot

```python
fig.tight_layout()
fig.savefig(output_path, dpi=300, bbox_inches='tight')
plt.close()
```

**`fig.tight_layout()`**:
- Auto-adjusts spacing so nothing overlaps
- Prevents labels from being cut off

**`fig.savefig(output_path, dpi=300, bbox_inches='tight')`**:
- Save the figure to a file
- `output_path` = path to save (e.g., "gse123966_results/01_PCA_samples.png")
- `dpi=300` = high resolution (300 dots per inch) for publication quality
- `bbox_inches='tight'` = crop white space around the plot

**`plt.close()`**:
- Close the figure to free memory
- Important when making many plots in a loop

---

## 7. WHAT THE PLOT SHOWS

### Good PCA plot (what you see):

```
PC2
 |    ●●●  Th1 (orange cluster, top-right)
 |   ●●●●●
 | ●●●●●●●●
 |
 |●  Naive (blue, left)     Th2 (green, bottom-right)
 |●●●●●                       ●●●●
 |●●●●●                      ●●●●●
 |___________________________ PC1
```

**Interpretation**:
- **Tight clusters within conditions** = good replicate consistency
- **Separation between conditions** = strong biological signal
- **Naive far left** = very different from both Th1 and Th2
- **Th1 vs Th2 separation on PC2** = lineage-specific differences

---

## 8. COMPLETE EXAMPLE (All Together)

```python
# Input: log-CPM expression matrix (15,000 genes × 12 samples)
expr_log = pd.read_csv('normalized_data.csv', index_col=0)

# Input: metadata (sample names, conditions)
meta = pd.DataFrame({
    'condition': ['Naive', 'Naive', 'Naive', 'Th1', 'Th1', 'Th1', 
                  'Th2', 'Th2', 'Th2', 'Naive', 'Th1', 'Th2'],
    'genotype': ['WT']*12
}, index=['W1-S1', 'W1-S2', 'W1-S3', 'W1-Th1-S5', ...])

# Step 1: Transpose and standardize
scaler = StandardScaler()
expr_scaled = scaler.fit_transform(expr_log.T)
# Now: 12 samples × 15,000 genes (standardized)

# Step 2: Run PCA
pca = PCA(n_components=2)
pcs = pca.fit_transform(expr_scaled)
# Now: 12 samples × 2 PCs
var_exp = pca.explained_variance_ratio_ * 100
# var_exp = [55.0, 28.0]  (55% + 28% = 83% of variance)

# Step 3: Make dataframe
pca_df = pd.DataFrame(pcs, columns=['PC1', 'PC2'],
                      index=expr_log.columns).join(meta)

# Step 4: Plot
fig, ax = plt.subplots(figsize=(7, 6))
colors = {'Naive': '#1f77b4', 'Th1': '#ff7f0e', 'Th2': '#2ca02c'}

for condition in ['Naive', 'Th1', 'Th2']:
    mask = pca_df['condition'] == condition
    ax.scatter(pca_df.loc[mask, 'PC1'], 
               pca_df.loc[mask, 'PC2'], 
               label=condition, s=150, alpha=0.8,
               color=colors[condition], edgecolors='black')

ax.set_xlabel(f"PC1 ({var_exp[0]:.1f}%)", fontsize=12, fontweight='bold')
ax.set_ylabel(f"PC2 ({var_exp[1]:.1f}%)", fontsize=12, fontweight='bold')
ax.set_title('PCA: Naive vs Th1 vs Th2', fontsize=13, fontweight='bold')
ax.legend()
ax.grid(True, alpha=0.3)

fig.tight_layout()
fig.savefig('pca_plot.png', dpi=300, bbox_inches='tight')
plt.close()
```

---

## 9. KEY TAKEAWAYS

| Concept | Meaning |
|---------|---------|
| **Transpose** | Flip matrix so samples are rows, genes are columns |
| **StandardScaler** | Z-score each gene (mean=0, std=1) |
| **PCA** | Find 2 directions where samples vary the most |
| **PC1** | Direction 1 (usually captures condition/activation) |
| **PC2** | Direction 2 (usually captures lineage differences) |
| **Variance explained** | How much of total variation each PC captures |
| **Scatter plot** | Visualize samples as points, colored by condition |
| **Good clustering** | Replicates cluster together; conditions separate |

---

## 10. COMMON QUESTIONS

**Q: Why transpose?**
A: Scikit-learn expects samples as rows, features as columns.[web:81] Genes are features; samples are observations.

**Q: Why standardize?**
A: PCA is scale-sensitive. Standardization ensures all genes contribute equally.[web:81]

**Q: Why only 2 components?**
A: Can't visualize >3D easily. 2D is a good compromise between simplicity and information retention.

**Q: What if my clusters are messy?**
A: May indicate technical issues (batch effects), biological heterogeneity, or weak signal.

**Q: Can I use PC1 and PC3 instead?**
A: Yes! Just change `n_components=3` and plot PC1 vs PC3. But PC1 and PC2 together capture the most variance.

---

## END

This is the **complete PCA section** of the pipeline, explained line by line. 📊
