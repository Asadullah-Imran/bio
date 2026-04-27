# SpatialGlue: Trace-Through with Dummy Data

This document provides a detailed, step-by-step trace of how data flows and transforms through the SpatialGlue pipeline. We will use a "Dummy Dataset" of just **3 spots** to see exactly how matrices change and how metadata is stored.

---

## 1. The Starting Point: Raw Dummy Data

Imagine we have 3 spots on a tissue slide.

### RNA Data (`adata_RNA`)
- **Spots**: Spot_0, Spot_1, Spot_2
- **Genes**: Gene_A, Gene_B, Gene_C, Gene_D, Gene_E
- **Coordinates**: (0,0), (0,1), (1,1)

| Spot | Gene_A | Gene_B | Gene_C | Gene_D | Gene_E | (X, Y) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| Spot_0 | 10 | 2 | 0 | 5 | 1 | (0, 0) |
| Spot_1 | 1 | 15 | 20 | 2 | 8 | (0, 1) |
| Spot_2 | 5 | 0 | 2 | 12 | 15 | (1, 1) |

### Protein Data (`adata_PRO`)
- **Proteins**: Prot_1, Prot_2

| Spot | Prot_1 | Prot_2 |
| :--- | :--- | :--- |
| Spot_0 | 100 | 20 |
| Spot_1 | 40 | 150 |
| Spot_2 | 10 | 90 |

---

## 2. Preprocessing & Graph Construction

### Step A: Normalization
1. **RNA**: `sc.pp.normalize_total` and `log1p`.
   - Data in `adata_RNA.X` changes from raw counts to log-normalized values.
2. **Protein**: `clr_normalize_each_cell`.
   - Data in `adata_PRO.X` shifts to centered log-ratio space.

### Step B: Feature Dimensionality Reduction (PCA)
`adata.obsm['feat'] = pca(adata, n_comps=4)`
- **RNA**: Becomes a (3, 4) matrix (reduced from 5 genes).
- **Protein**: Becomes a (3, 2) matrix (reduced from 2 proteins).
- **Storage**: Now stored in `.obsm['feat']`.

### Step C: Building the Graphs (KNN)
This is where the GNN gets its "map".

#### 1. Spatial Graph (`adj_spatial`)
Based on (X, Y) coordinates. If `n_neighbors=2`:
- Spot_0 is near Spot_1.
- Spot_1 is near Spot_0 and Spot_2.
- Spot_2 is near Spot_1.

**Data Change**: An edge list is created: `(0,1), (1,0), (1,2), (2,1)`.
**Storage**: `adata.uns['adj_spatial']` (stored as a DataFrame).

#### 2. Feature Graph (`adj_feature`)
Based on expression similarity in `.obsm['feat']`.
**Data Change**: A sparse connectivity matrix.
**Storage**: `adata.obsm['adj_feature']`.

---

## 3. Deep Dive: GCN Encoder to Decoder

This is the core "Learning" section. Before training, `adjacent_matrix_preprocessing` converts everything to **Normalized Torch Tensors**.

### A. GCN Encoder (Message Passing)
In `model.py`, the `Encoder.forward()` does two steps:

```python
def forward(self, feat, adj):
    # 1. Linear Transformation
    x = torch.mm(feat, self.weight) 
    
    # 2. Graph Aggregation (The "Convolution")
    x = torch.spmm(adj, x) 
    
    return x
```

#### Trace for Spot 1:
1. **Input**: PCA features of Spot 1 (size 4).
2. **Transform**: Multiplied by a weight matrix (4 x 64). Spot 1 now has a "Hidden Representation" of size 64.
3. **Aggregate**: `spmm(adj, x)`. 
   - Spot 1 looks at its neighbors (Spot 0 and Spot 2 in the spatial graph).
   - It calculates: `(Weight_0 * Hidden_0) + (Weight_1 * Hidden_1) + (Weight_2 * Hidden_2)`.
   - **Result**: Spot 1's vector now contains a blend of its own logic and its neighbors' logic.

#### Data Shapes at Each Stage
- **Before Encoder**:
  - RNA PCA features: (3 spots × 4 features) matrix `X_rna`
  - Protein PCA features: (3 spots × 2 features) matrix `X_pro`
  - Normalized adjacency tensors (spatial & feature) for each modality, shape (3,3) sparse.
- **After GCN Encoder**:
  - Four latent embeddings (`Z_rna_spatial`, `Z_rna_feature`, `Z_pro_spatial`, `Z_pro_feature`), each (3, 64).
- **After Within-Modality Attention**:
  - Unified RNA embedding `emb_latent_omics1`: (3, 64).
  - Unified Protein embedding `emb_latent_omics2`: (3, 64).
- **After Cross-Modality Attention**:
  - Combined embedding `emb_latent_combined`: (3, 64).
- **After GCN Decoder**:
  - Reconstructed PCA features for RNA and Protein, each (3, 4) (or (3,2) for protein) matrices `X'_rna`, `X'_pro`.

### B. Attention Layers (The Fusion)
SpatialGlue runs **four** parallel encoders (RNA-Spatial, RNA-Feature, PRO-Spatial, PRO-Feature).

1. **Within-Modality Attention**:
   - Compares the `RNA-Spatial` embedding and `RNA-Feature` embedding.
   - Learns alpha weights (e.g., "For Spot 1, RNA-Spatial is 70% important, RNA-Feature is 30%").
   - Result: `emb_latent_omics1` (Unified RNA representation).

2. **Cross-Modality Attention**:
   - Fuses `emb_latent_omics1` (RNA) and `emb_latent_omics2` (Protein).
   - Result: **`emb_latent_combined`** (The "SpatialGlue" embedding).

### C. GCN Decoder (Reconstruction)
Now the model must prove it learned something by rebuilding the original data.

```python
# From model.py
emb_recon_omics1 = self.decoder_omics1(emb_latent_combined, adj_spatial_omics1)
```

1. **Input**: The unified embedding (size 64).
2. **Transform**: Multiplied by a Decoder weight matrix (64 x 4).
3. **Aggregate**: Again, it uses the graph to smooth the reconstruction.
4. **Result**: A (3, 4) matrix that *should* look like the original PCA features.

### D. Training Loop (Why & How It Ends)
The model learns by iteratively updating its weights inside a **training loop** defined in `SpatialGlue/SpatialGlue_pyG.py` → `Train_SpatialGlue.train()`:

```python
for epoch in tqdm(range(self.epochs)):
    # forward pass through all four GCN encoders
    results = self.model(self.features_omics1, self.features_omics2,
                        self.adj_spatial_omics1, self.adj_feature_omics1,
                        self.adj_spatial_omics2, self.adj_feature_omics2)
    # compute reconstruction and correspondence losses
    loss = (self.weight_factors[0] * F.mse_loss(self.features_omics1, results['emb_recon_omics1']) +
            self.weight_factors[1] * F.mse_loss(self.features_omics2, results['emb_recon_omics2']) +
            self.weight_factors[2] * F.mse_loss(results['emb_latent_omics1'], results['emb_latent_omics1_across_recon']) +
            self.weight_factors[3] * F.mse_loss(results['emb_latent_omics2'], results['emb_latent_omics2_across_recon']))
    # back‑propagation step
    self.optimizer.zero_grad()
    loss.backward()
    self.optimizer.step()
```

**Why the loop exists?**
* The GCN parameters (weights in each encoder/decoder) are not known a‑priori. Gradient‑based optimization requires many passes over the data to gradually reduce the loss.
* Each epoch refines the latent embeddings and the attention weights (`alpha`) so the model better captures spatial and feature relationships.

**How the loop ends:**
* The loop runs for a fixed number of epochs (`self.epochs`, e.g., 600 for SPOTS).  
* In practice you could add an early‑stopping criterion (e.g., stop when loss improvement < ε for several epochs).  
* After the final epoch the model switches to evaluation mode, computes the final embeddings, and returns them.

---

---

## 4. Metadata Summary: Where is everything?

After running the pipeline, your `adata` becomes a treasure chest of information:

| Location | Key | Description |
| :--- | :--- | :--- |
| `.X` | | Normalized expression data. |
| `.obsm` | `'feat'` | PCA reduced features (Input to GCN). |
| `.obsm` | `'SpatialGlue'` | **The Result!** The final integrated embedding. |
| `.obsm` | `'adj_feature'` | The graph based on biological similarity. |
| `.uns` | `'adj_spatial'` | The graph based on physical coordinates. |
| `.obs` | `'SpatialGlue_cluster'` | Categorical labels (e.g., "Tumor", "Stroma"). |
| `.uns` | `'alpha'` | Attention weights (How much RNA vs Protein was used). |

## 5. Summary of Data Transformation Flow

1. **Raw Counts** $\to$ **Normalized** $\to$ **PCA (Matrix X)**
2. **Coordinates** $\to$ **KNN** $\to$ **Normalized Adj Matrix (Matrix A)**
3. **Encoder**: Matrix A $\times$ Matrix X $\times$ Weight $\to$ **Latent Embedding (Z)**
4. **Attention**: Combine multiple Z's $\to$ **Unified Z**
5. **Decoder**: Matrix A $\times$ Unified Z $\times$ Weight $\to$ **Reconstructed X'**
6. **Loss**: Minimize the difference between **X** and **X'**.
