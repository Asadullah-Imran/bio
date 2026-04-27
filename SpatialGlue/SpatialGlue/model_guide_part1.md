# SpatialGlue Model Deep Dive - Part 1: Data to Tensors

This guide covers the **Initialization Phase** of the `SpatialGlue` model. This is the stage where the processed `AnnData` objects are converted into high-performance PyTorch Tensors and sent to the GPU for training.

---

## 🏗️ The `Train_SpatialGlue` Constructor

When you initialize the model using `model = Train_SpatialGlue(data, ...)`, the class prepares the entire execution environment.

### 1. Extraction of Features
The model extracts the PCA features (`obsm['feat']`) that were calculated during the preprocessing step. 

```python
# From SpatialGlue_pyG.py
self.features_omics1 = torch.FloatTensor(self.adata_omics1.obsm['feat'].copy()).to(self.device)
self.features_omics2 = torch.FloatTensor(self.adata_omics2.obsm['feat'].copy()).to(self.device)
```

*   **Input**: `numpy` arrays from `AnnData`.
*   **Output**: `torch.FloatTensor` on your selected `device` (CPU/CUDA).
*   **Note**: All RNA and Protein data are now unified in a shared numerical format (typically Float32).

---

## 🔄 The Adjacency Matrix Preprocessing

The most complex part of initialization is the call to `adjacent_matrix_preprocessing(adata_omics1, adata_omics2)`. This happens in `preprocess.py` and is vital for the stability of the Graph Convolutional Network (GCN).

### 1. Symmetrization
Even if your initial graph search was directed, the model ensures that if Cell A is a neighbor of Cell B, then Cell B is also a neighbor of Cell A.
```python
adj_spatial_omics1 = adj_spatial_omics1 + adj_spatial_omics1.T
```

### 2. Self-Loops
The code adds an "Identity Matrix" to the adjacency matrix. 
```python
# Inside preprocess_graph()
adj_ = adj + sp.eye(adj.shape[0])
```
> [!IMPORTANT]
> **Why Self-Loops?** Without this, a spot would only "see" its neighbors and completely ignore its own gene expression. Adding self-loops ensures the spot's own features are included in the weighted average during convolution.

### 3. Degree Normalization
This is the "Secret Sauce" of GCNs. The model calculates the **Degree Matrix (D)** and normalizes the **Adjacency Matrix (A)** using the formula:
$$\hat{A} = D^{-1/2} A D^{-1/2}$$

```python
degree_mat_inv_sqrt = sp.diags(np.power(rowsum, -0.5).flatten())
adj_normalized = adj_.dot(degree_mat_inv_sqrt).transpose().dot(degree_mat_inv_sqrt)
```
*   **Purpose**: If a spot has 100 neighbors, its signals would be 10x stronger than a spot with 10 neighbors. Normalization ensures that every spot contributes a "fraction" of its signal, keeping the values stable across the whole tissue.

---

## 📊 Summary: The 6 Foundation Tensors

By the end of Part 1, the model has created these 6 tensors globally available for the training loop:

| Tensor Name | Source | Shape | Purpose |
| :--- | :--- | :--- | :--- |
| `features_omics1` | RNA PCA | `(N, 20)` | The primary "identity" of each spot (RNA space). |
| `adj_spatial1` | Spatial Graph | `(N, N)` | The **Physical Map** (RNA view). |
| `adj_feature1` | Feature Graph | `(N, N)` | The **Phenotypic Map** (RNA view). |
| `features_omics2` | Protein PCA | `(N, 20)` | The primary "identity" of each spot (Protein space). |
| `adj_spatial2` | Spatial Graph | `(N, N)` | The **Physical Map** (Protein view). |
| `adj_feature2` | Feature Graph | `(N, N)` | The **Phenotypic Map** (Protein view). |

---

## 🚀 Transition to Part 2

The model is now initialized. All data is on the GPU, normalized, and formatted as sparse tensors. 

**Next Part**: We will look at the `forward()` pass inside `model.py` to see how the **Encoder** uses these 6 tensors to generate its first "Secret" representations of the tissue.
