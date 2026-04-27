# Analysis of KNN and Graph Creation in SpatialGlue

This document explains how K-Nearest Neighbors (KNN) is utilized and how graphs are constructed within the SpatialGlue framework based on the provided source code.

## 1. K-Nearest Neighbors (KNN) Implementation

KNN is a fundamental part of the preprocessing pipeline in SpatialGlue, used to capture both spatial relationships and feature-based similarities.

### A. Spatial KNN (Location-based)
The spatial graph captures the physical proximity of cells or spots.
- **Location**: `preprocess.py`, function `construct_graph_by_coordinate`.
- **Method**: Uses `sklearn.neighbors.NearestNeighbors`.
- **Logic**:
    - It fits the spatial coordinates (`cell_position`).
    - It finds the `n_neighbors + 1` nearest neighbors for each spot (the +1 is because a spot is its own nearest neighbor).
    - It creates an edge list (x, y pairs) representing the connections between a spot and its physical neighbors.
- **Number of Neighbors**:
    - Default is typically 6 for Stereo-CITE-seq or Spatial-epigenome-transcriptome, and 3 for others (configurable).

### B. Feature KNN (Similarity-based)
The feature graph captures similarities in the expression profiles (e.g., RNA-seq or ATAC-seq data).
- **Location**: `preprocess.py`, function `construct_graph_by_feature`.
- **Method**: Uses `sklearn.neighbors.kneighbors_graph`.
- **Logic**:
    - Operates on the reduced feature space (`adata.obsm['feat']`), which usually contains PCA or LSI components.
    - Uses a `correlation` metric by default to define similarity.
    - The `mode` is set to `connectivity`, returning a binary matrix (1 if connected, 0 otherwise).
- **Number of Neighbors**: Default is **20** (`k=20`).

---

## 2. Graph Construction and Preprocessing

The transformation from raw neighbor indices to model-ready graph objects involves several steps.

### Step 1: Adjacency Matrix Creation
- **Spatial**: The edge list from KNN is converted into a `scipy.sparse.coo_matrix` via `transform_adjacent_matrix`.
- **Feature**: `kneighbors_graph` directly returns a sparse matrix.

### Step 2: Symmetrization and Clipping
- **Location**: `preprocess.py`, function `adjacent_matrix_preprocessing`.
- **Logic**:
    - The matrix is made symmetric: `adj = adj + adj.T`.
    - Any overlapping edges (where values might become 2) are clipped back to 1: `np.where(adj > 1, 1, adj)`. This ensures an unweighted undirected graph structure.

### Step 3: GCN-style Normalization
- **Location**: `preprocess.py`, function `preprocess_graph`.
- **Mathematical Operation**: $\tilde{A} = D^{-1/2} (A + I) D^{-1/2}$
    - It adds self-loops (identity matrix).
    - It performs degree-based normalization, which is standard for Graph Convolutional Networks (GCNs) to prevent gradient explosion and handle varying node degrees.

### Step 4: Torch Integration
- **Location**: `preprocess.py`, function `sparse_mx_to_torch_sparse_tensor`.
- **Process**: The normalized Scipy sparse matrix is converted into a `torch.sparse.FloatTensor`. This is then moved to the GPU/CPU for use in the PyTorch model.

---

## 3. Usage in the Model
In `SpatialGlue_pyG.py` (and `model.py`), these graphs are used as follows:
- The model receives **four graphs** per training step:
    1. Spatial Graph - Modality 1
    2. Feature Graph - Modality 1
    3. Spatial Graph - Modality 2
    4. Feature Graph - Modality 2
- These are passed into `Encoder_overall`, where each encoder uses `torch.spmm(adj, x)` to perform graph-based message passing.

## Summary Table

| Graph Type | Input Data | Metric | Library Used | Purpose |
| :--- | :--- | :--- | :--- | :--- |
| **Spatial Graph** | `obsm['spatial']` | Euclidean | `sklearn.neighbors.NearestNeighbors` | Captures physical niche |
| **Feature Graph** | `obsm['feat']` | Correlation | `sklearn.neighbors.kneighbors_graph` | Captures biological similarity |
