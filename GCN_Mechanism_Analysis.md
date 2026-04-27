# How GCN Works in SpatialGlue

After constructing the graphs (Spatial and Feature) using KNN, SpatialGlue employs **Graph Convolutional Networks (GCNs)** to extract meaningful biological representations. This document explains the specific GCN mechanism used in the project.

---

## 1. The GCN Layer Formula

The GCN implementation in `model.py` follows the classic graph convolution operation. For each node (cell/spot), the representation is updated by aggregating information from its neighbors.

Mathematically, the operation is:
$$Z = \tilde{A} \cdot X \cdot W$$

Where:
- **$X$**: Input features (expression data).
- **$W$**: Trainable weight matrix (linear transformation).
- **$\tilde{A}$**: Normalized adjacency matrix (the graph structure).
- **$Z$**: The new "graph-aware" representation.

---

## 2. Implementation in `model.py`

In the `Encoder` and `Decoder` classes, the GCN operation is implemented in two simple steps within the `forward` method:

```python
def forward(self, feat, adj):
    # Step 1: Feature Transformation (Learnable projection)
    x = torch.mm(feat, self.weight) 
    
    # Step 2: Neighbor Aggregation (Message passing)
    x = torch.spmm(adj, x) 
    
    return x
```

### Breaking it down:
1.  **`torch.mm(feat, self.weight)`**: 
    - This is a standard linear layer. It transforms the high-dimensional input (e.g., 3000 genes or top PCA components) into a lower-dimensional latent space (e.g., 64 dimensions).
2.  **`torch.spmm(adj, x)`**:
    - This is the "Convolution" step. It performs **Sparse Matrix Multiplication**. 
    - Since `adj` is normalized (by `preprocess_graph` in `preprocess.py`), this multiplication effectively calculates a **weighted average** of the features of a spot and its neighbors.
    - Result: Each spot's new vector now "knows" about its local environment.

---

## 3. Why Normalization Matters

In `preprocess.py`, the function `preprocess_graph(adj)` prepares the matrix before it ever reaches the model:
`adj_normalized = adj_.dot(degree_mat_inv_sqrt).transpose().dot(degree_mat_inv_sqrt)`

- **Self-loops**: Adding the Identity matrix (`adj + I`) ensures a spot considers its own data, not just its neighbors.
- **Degree Scaling**: Dividing by node degrees prevents spots with many neighbors (high connectivity) from having "louder" signals than spots with few neighbors. This keeps training stable.

---

## 4. Multi-Graph Integration

SpatialGlue is unique because it doesn't just use one GCN. It uses **four parallel GCN streams** in the `Encoder_overall` class:

1.  **GCN 1**: Omics 1 (e.g. RNA) + **Spatial Graph**
2.  **GCN 2**: Omics 1 (e.g. RNA) + **Feature Graph**
3.  **GCN 3**: Omics 2 (e.g. Protein) + **Spatial Graph**
4.  **GCN 4**: Omics 2 (e.g. Protein) + **Feature Graph**

By running GCNs on both spatial and feature graphs, the model can learn whether a cell's identity is shaped more by its physical neighbors or by its internal expression profile.

---

## 5. Summary: From KNN to GCN

1.  **KNN** defines **WHO** the neighbors are.
2.  **Preprocessing** defines **HOW MUCH** each neighbor counts (normalization).
3.  **GCN** performs the **MESSAGE PASSING**, allowing cells to share information with their neighbors to create a denoised, spatially-aware embedding.
