# Execution Flow Analysis of `run_model2.py`

## Overview

The `run_model2.py` script orchestrates the SpatialGlue pipeline for processing multi-omics spatial data. It performs data preprocessing, graph construction, model training, and embedding generation. Below is a step-by-step breakdown of the execution flow, including function and file jumps.

---

## Step-by-Step Breakdown

### 1. **Data Loading**

- **Files Involved**: `run_model2.py`
- **Functions**: None (direct file loading)
- **Inputs**:
  - RNA data: `adata_RNA.h5ad`
  - Protein data: `adata_Pro.h5ad`
- **Outputs**:
  - `adata_rna`: AnnData object for RNA data.
  - `adata_pro`: AnnData object for protein data.
- **Purpose**: Load spatial omics data into memory for further processing.
- **Next Jump**: Proceeds to RNA and protein preprocessing functions in `preprocess.py`.

---

### 2. **RNA Data Preprocessing**

- **Files Involved**: `run_model2.py`, `preprocess.py`
- **Functions**: `clr_normalize_each_cell`, `pca`
- **Steps**:
  - Normalize total counts to 10,000.
  - Log-transform the data.
  - Select the top 3,000 highly variable genes (HVGs).
- **Outputs**:
  - `adata_rna_filtered`: Filtered RNA data with HVGs.
- **Purpose**: Prepare RNA data for dimensionality reduction and graph construction.
- **Next Jump**: Calls `clr_normalize_each_cell` for protein preprocessing.

---

### 3. **Protein Data Preprocessing**

- **Files Involved**: `run_model2.py`, `preprocess.py`
- **Functions**: `clr_normalize_each_cell`
- **Inputs**: `adata_pro`
- **Outputs**:
  - Normalized protein data.
- **Purpose**: Normalize protein data using CLR (Centered Log-Ratio) normalization.
- **Next Jump**: Calls `pca` for dimensionality reduction.

---

### 4. **Dimensionality Reduction**

- **Files Involved**: `run_model2.py`, `preprocess.py`
- **Functions**: `pca`
- **Inputs**:
  - `adata_rna_filtered` (RNA data)
  - `adata_pro` (Protein data)
- **Outputs**:
  - `adata_rna_filtered.obsm['feat']`: PCA-reduced RNA features (50 components).
  - `adata_pro.obsm['feat']`: PCA-reduced protein features (21 components).
- **Purpose**: Reduce the dimensionality of the data for efficient graph construction and model training.
- **Next Jump**: Calls `construct_neighbor_graph` for graph construction.

---

### 5. **Graph Construction**

- **Files Involved**: `run_model2.py`, `preprocess.py`
- **Functions**: `construct_neighbor_graph`
- **Inputs**:
  - `adata_rna_filtered`
  - `adata_pro`
- **Outputs**:
  - Spatial graphs (`adj_spatial`) for RNA and protein data.
  - Feature graphs (`adj_feature`) for RNA and protein data.
- **Purpose**: Build spatial and feature-based neighbor graphs for multi-omics data integration.
- **Next Jump**: Calls `Train_SpatialGlue` in `SpatialGlue_pyG.py` for model training.

---

### 6. **Model Training**

- **Files Involved**: `run_model2.py`, `SpatialGlue_pyG.py`, `model.py`
- **Functions**: `Train_SpatialGlue`, `Encoder_overall`
- **Inputs**:
  - Graph data (spatial and feature graphs).
  - Device (CPU/GPU).
- **Outputs**:
  - `adata_rna.obsm['SpatialGlue']`: Learned embeddings for RNA data.
- **Purpose**: Train the SpatialGlue model to generate embeddings that integrate spatial and feature information.
- **Next Jump**: Optionally calls `clustering` in `utils.py` for clustering.

---

### 7. **Clustering (Optional)**

- **Files Involved**: `run_model2.py`, `utils.py`
- **Functions**: `clustering`
- **Inputs**:
  - `adata_rna` with embeddings.
- **Outputs**:
  - Cluster labels (stored in `adata_rna.obs['SpatialGlue_cluster']`).
- **Purpose**: Perform spatial clustering on the learned embeddings.
- **Next Jump**: None (end of pipeline).

---

## Data Transformations and Computations

1. **Normalization**:
   - RNA data is normalized to a fixed total count and log-transformed.
   - Protein data is CLR-normalized.

2. **Dimensionality Reduction**:
   - PCA reduces the feature space for RNA and protein data.

3. **Graph Construction**:
   - Spatial graphs capture spatial relationships between cells/spots.
   - Feature graphs capture similarities in expression profiles.

4. **Model Training**:
   - The SpatialGlue model learns integrated embeddings using the constructed graphs.

5. **Clustering**:
   - Clustering algorithms (e.g., Leiden, Louvain) group cells/spots based on embeddings.

---

## Final Output and Observations

- **Final Output**:
  - `adata_rna.obsm['SpatialGlue']`: Integrated embeddings for RNA data.
  - (Optional) Cluster labels in `adata_rna.obs['SpatialGlue_cluster']`.

- **Significance**:
  - The embeddings can be used for downstream analyses, such as clustering, visualization, and identifying spatial patterns in multi-omics data.

---

## Role of Each File and Function

| File                 | Function                   | Role                                                            |
| -------------------- | -------------------------- | --------------------------------------------------------------- |
| `run_model2.py`      | Main script                | Orchestrates the entire pipeline.                               |
| `preprocess.py`      | `clr_normalize_each_cell`  | Normalizes protein data.                                        |
|                      | `pca`                      | Reduces dimensionality of RNA and protein data.                 |
|                      | `construct_neighbor_graph` | Constructs spatial and feature graphs.                          |
| `SpatialGlue_pyG.py` | `Train_SpatialGlue`        | Trains the SpatialGlue model to generate integrated embeddings. |
| `utils.py`           | `clustering`               | Performs clustering on the learned embeddings.                  |

---

This analysis provides a comprehensive understanding of the execution flow, data transformations, and the purpose of each step in the `run_model2.py` script, including function and file jumps. Let me know if you need further details!
