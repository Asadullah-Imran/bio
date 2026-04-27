# SpatialGlue Preprocessing Guide

This guide explains the standard multi-omics preprocessing pipeline used in `SpatialGlue`. It covers the transformation of raw RNA and Protein (ADT) counts into the low-dimensional embeddings required for spatial domain identification.

---

## 🛠 Prerequisites

Ensure you have the necessary libraries and helper functions for inspection.

```python
import scanpy as sc
import numpy as np
from scipy.sparse import issparse
from SpatialGlue.preprocess import clr_normalize_each_cell, pca

def show_info(adata, label):
    """Helper to inspect the data matrix at various steps."""
    print(f"\n--- {label} ---")
    print(adata)
    data = adata.X[:5, :5]
    if issparse(data):
        data = data.toarray()
    print("Matrix Snippet (5x5 top-left core):")
    print(np.round(data, 4))
```

---

## 🧬 RNA Preprocessing

RNA-seq data is high-dimensional (30k+ genes) and sparse. We focus on noise reduction and variance stabilization.

### 1. Gene Filtering
We remove genes that are expressed in fewer than 10 spots to eliminate background noise.
```python
sc.pp.filter_genes(adata_omics1, min_cells=10)
```
> [!NOTE]
> **What is `n_cells`?**
> After filtering, a new column `adata.var['n_cells']` is added. This stores the exact number of spots where each gene was detected. Higher numbers mean the gene is more widespread across the tissue.

### 2. Highly Variable Gene (HVG) Selection
We select the top 3,000 genes that show the most biological variation. Using `flavor="seurat_v3"` is recommended for raw count data.
```python
sc.pp.highly_variable_genes(adata_omics1, flavor="seurat_v3", n_top_genes=3000)
```

#### Understanding the HVG Output Columns
After this step, `adata.var` will include several new metrics:
*   **`highly_variable`**: A boolean flag. `True` means this gene is among the top 3,000 selected for training.
*   **`highly_variable_rank`**: The rank of the gene (0.0 is the most variable).
*   **`means` & `variances`**: The raw average expression and variance calculated *before* normalization.
*   **`variances_norm`**: The most important metric. It calculates variance scaled by the mean. High normalized variance indicates a gene is a "marker" that changes significantly between different tissue regions.

#### What is `adata.uns['hvg']`?
The `uns['hvg']` entry is a dictionary that stores the **parameters** used for the selection (e.g., `flavor='seurat_v3'`). This ensures reproducibility if the data is shared or re-analyzed later.

> [!NOTE]
> **Why top 3000?** Housekeeping genes expressed at the same level everywhere don't help in identifying clusters. Focusing on HVGs reduces noise and focuses the model on the most informative biological signals.

### 3. Normalization and Log-Transformation
We scale every spot to 10,000 counts to account for sequencing depth differences, followed by a $\log(x+1)$ transform to stabilize variance.
```python
sc.pp.normalize_total(adata_omics1, target_sum=1e4)
sc.pp.log1p(adata_omics1)
```

#### Why Normalize? (The Library Size Problem)
Different spots capture different total amounts of RNA due to technical factors. Normalization ensures that if Spot A has 1,000 total counts and Spot B has 10,000, we treat them as having equal "weight" by scaling them both to a target sum (e.g., 10,000). This allows us to compare **proportions** rather than raw counts.

#### Why `log1p`? (Variance Stabilization)
Biological data is "skewed"—a few genes have huge counts, while most have very low counts.
*   **The `+1` Rule**: You cannot take the log of zero. Adding 1 ensures that `0` stays `0` ($\log(1)=0$), and all other numbers are smoothly transformed.
*   **Stabilization**: It shrinks the gap between high and low expressors, preventing "super-genes" from overwhelming the model's signal.

### 4. Scaling (Z-score)
We center the data (mean=0) and scale to unit variance (std=1).
```python
sc.pp.scale(adata_omics1)
```

#### What does scaling accomplish?
Scaling transforms every gene into a **Z-score**: $z = (x - \text{mean}) / \text{std}$.
1.  **Equal Importance**: Without scaling, a gene with counts ranging from 0-100 would be seen as "more important" than a gene ranging from 0-1. Scaling ensures both are treated equally by the model.
2.  **Negative Values**: After scaling, values are typically between -3 and +3. 
    *   `0.0` means the gene is expressed at the **Average** level for that gene.
    *   **Negative** means **Below Average**.
    *   **Positive** means **Above Average**.

### 5. PCA Dimensionality Reduction
We reduce the 3,000 HVGs into a small set of Principal Components (PCs) that capture the most variation.
```python
adata_omics1_high = adata_omics1[:, adata_omics1.var['highly_variable']]
adata_omics1.obsm['feat'] = pca(adata_omics1_high, n_comps=adata_omics2.n_vars-1)
```

#### The Logic of `n_vars - 1`
*   **Modality Balancing**: RNA has 30,000+ genes, but Protein data often only has ~20-50 proteins. By reducing RNA to 20 components, we make the modalities "equal in size" so the model doesn't ignore the protein signal.
*   **Linear Dependency (Why -1?)**: Because the data was Centered (Mean=0) during scaling/CLR, the last protein is mathematically redundant (it can be calculated from the others). Using $N-1$ ensures we only extract **pure signal** and avoid empty, redundant dimensions.

---

## 🧪 Protein (ADT) Preprocessing

Protein counts are low-dimensional but require specific normalization due to antibody binding characteristics.

### 1. CLR Normalization
Unlike RNA, proteins use **Centered Log-Ratio (CLR)** normalization. This compares each protein to the geometric mean of all proteins in that spot.
```python
adata_omics2 = clr_normalize_each_cell(adata_omics2)
```
#### Why CLR? (Compositional Data)
Protein data (ADT) is **compositional**, meaning the total count is limited by surface area and antibody competition. 
*   **How it works**: CLR calculates the **Geometric Mean** of all proteins in a spot and divides each individual protein by that mean, then takes the log. 
*   **Result**: It removes technical noise like "sticky" antibodies or spot-size differences. A value > 0 means the protein is more abundant than the "average background" for that spot.

### 2. Scaling (Protein)
Just like RNA, we scale the protein data to give every antibody an equal "voice" in the model.
```python
sc.pp.scale(adata_omics2)
```
#### The Antibody Affinity Problem
Different antibodies bind with different strengths (affinities) due to how they were manufactured. Without scaling, a "stronger" antibody would dominate the model's signal. Scaling ensures that every antibody—whether it marks a rare stem cell or a common surface protein—has a mean of 0 and std of 1.

### 3. PCA
Even with only ~20-50 proteins, we run PCA to denoise and decorrelate the features.
```python
adata_omics2.obsm['feat'] = pca(adata_omics2, n_comps=adata_omics2.n_vars-1)
```
> [!NOTE]
> For 21 proteins, we use 20 components. The 21st dimension is redundant because CLR/Centering forces the sum of values to be fixed (zero).

---

## 🔍 Full Pipeline Example (with Inspection)

```python
# --- RNA Pipeline ---
print("RNA processing started...")
sc.pp.filter_genes(adata_omics1, min_cells=10)
sc.pp.highly_variable_genes(adata_omics1, flavor="seurat_v3", n_top_genes=3000)

sc.pp.normalize_total(adata_omics1, target_sum=1e4)
show_info(adata_omics1, "After Normalization (RNA)")

sc.pp.log1p(adata_omics1)
show_info(adata_omics1, "After Log1p (RNA)")

sc.pp.scale(adata_omics1)
show_info(adata_omics1, "After Scaling (RNA)")

adata_omics1_high = adata_omics1[:, adata_omics1.var['highly_variable']]
adata_omics1.obsm['feat'] = pca(adata_omics1_high, n_comps=adata_omics2.n_vars-1)
print(f"RNA PCA Shape: {adata_omics1.obsm['feat'].shape}")

# --- Protein Pipeline ---
print("\nProtein processing started...")
adata_omics2 = clr_normalize_each_cell(adata_omics2)
show_info(adata_omics2, "After CLR (Protein)")

sc.pp.scale(adata_omics2)
show_info(adata_omics2, "After Scaling (Protein)")

adata_omics2.obsm['feat'] = pca(adata_omics2, n_comps=adata_omics2.n_vars-1)
print(f"Protein PCA Shape: {adata_omics2.obsm['feat'].shape}")
```

---

## 🕸️ Graph Construction

After preprocessing each modality into low-dimensional PCA features, `SpatialGlue` connects spots into two distinct neighbor graphs. Think of this as creating two different "networks" for the tissue.

---

### 1. Spatial Graph (The "Physical Map")
This graph connects spots that are **physically touching** on the glass slide. 

*   **Logic**: It uses the GPS coordinates $(x, y)$ from `adata.obsm['spatial']`.
*   **Neighbors ($k=3$ or $6$)**: Because of geometry (like a hexagonal grid in Visium), a spot can only have a few immediate neighbors. We limit $k$ to keep the graph "local."
*   **Format (`uns['adj_spatial']`)**: 
    *   Stored as a **DataFrame (Edge List)**.
    *   It lists pairs of indices: `(Source, Target, Value)`.
    *   Example: `(0, 5, 1.0)` means Spot 0 is physically next to Spot 5.

---

### 2. Feature Graph (The "Biological Map")
This graph connects spots that **look biologically identical**, even if they are on opposite sides of the tissue.

*   **Logic**: It compares the **PCA features** using a correlation metric. It finds spots with similar gene/protein profiles.
*   **Neighbors ($k=20$)**: We use a larger number here to capture the "family" of similar cells across the whole slide. This helps smooth out noise.
*   **Format (`obsm['adj_feature']`)**: 
    *   Stored as a **Sparse CSR Matrix**.
    *   Shape is `(2653, 2653)`.
    *   This matrix is used by the **Graph Convolutional Network (GNN)** because neural networks are very fast at multiplying matrices.

---

### 3. Comparison Summary

| Feature | Spatial Graph | Feature Graph |
| :--- | :--- | :--- |
| **Purpose** | Connect neighbors in space. | Connect neighbors in biology. |
| **Criteria** | Euclidean Distance $(x, y)$. | Correlation of PCA features. |
| **Analogy** | Like residents in the same building. | Like people with the same hobbies. |
| **K-Value** | Low (3 - 6). | High (20). |
| **Storage** | `adata.uns` (Edge List). | `adata.obsm` (Sparse Matrix). |

---

### 4. Why use both? (The "Secret" of SpatialGlue)
The power of this model comes from **Dual Attention**. 
*   If a spot is connected to its physical neighbors AND its biological neighbors, the model can be extremely confident about its cluster.
*   It ensures that the final tissue domains are **spatially continuous** (no random speckles) and **molecularly distinct** (correct cell types).
