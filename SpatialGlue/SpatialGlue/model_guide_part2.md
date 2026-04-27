# SpatialGlue Model Deep Dive - Part 2: The Neural Architecture

Once the data is converted into tensors, the **Neural Network** starts its work. In this part, we explore the `Encoder_overall` class in `model.py` and see how the **GCN (Graph Convolutional Network)** "crawls" through your tissue data.

---

## 🏗️ The Multi-Encoder Architecture

`SpatialGlue` isn't just one neural network; it's a team of specialized encoders working in parallel. 

Inside `Encoder_overall(Module)`, the model initializes:
*   Two **Encoders** (`encoder_omics1`, `encoder_omics2`): One for RNA, one for Protein.
*   Two **Decoders**: Used later for reconstruction.
*   Three **Attention Layers**: For merging the data.

```python
# From model.py
self.encoder_omics1 = Encoder(self.dim_in_feat_omics1, self.dim_out_feat_omics1)
self.encoder_omics2 = Encoder(self.dim_in_feat_omics2, self.dim_out_feat_omics2)
```

---

## 🚶 The GCN Step (Graph Convolution)

Each `Encoder` is a **Graph Convolutional Network (GCN)** layer. This is how the model "smooths" the data based on neighbors.

### The Math of a GCN Layer:
The `forward` pass of the encoder (`Encoder.forward`) follows a simple but powerful formula:
$$Z = A \cdot (X \cdot W)$$

1.  **Linear Transformation (`X \cdot W`)**: The spot's PCA features ($X$) are multiplied by a weight matrix ($W$). This transforms the 20 biological patterns into a new 64-dimensional latent space.
2.  **Aggregation (`A \cdot Y`)**: The result is multiplied by the Adjacency Matrix ($A$). 
    *   This is the "Crawl." For every spot, it looks at its neighbors and calculates a **weighted average** of the transformed features.

```python
# The actual logic in model.py
def forward(self, feat, adj):
    x = torch.mm(feat, self.weight) # 1. Transform spot's own features
    x = torch.spmm(adj, x)          # 2. Add up information from neighbors
    return x
```

---

## 🔄 Parallel Processing: Spatial vs. Feature

The magic of `SpatialGlue` is that it runs the **same encoder** over **two different maps** at the same time for each modality.

For RNA (Omics 1), the model generates two specific views:
1.  **The Physical View**: `encoder_omics1(features, adj_spatial)`
    *   *"Tell me what Spot #0 looks like based on who is physically touching it."*
2.  **The Biological View**: `encoder_omics1(features, adj_feature)`
    *   *"Tell me what Spot #0 looks like based on other cells that have similar gene expression patterns."*

```python
# From Encoder_overall.forward
emb_latent_spatial_omics1 = self.encoder_omics1(features_omics1, adj_spatial_omics1)  
emb_latent_feature_omics1 = self.encoder_omics1(features_omics1, adj_feature_omics1)
```

By the end of this step, the model has **4 different versions** of your tissue:
*   RNA (Spatial View)
*   RNA (Feature View)
*   Protein (Spatial View)
*   Protein (Feature View)

---

## 📊 Summary: The State of the Tensors

| Name | Result of... | What does it represent? |
| :--- | :--- | :--- |
| **`emb_latent_spatial`** | GCN on Coordinates | Local "Physical" Neighborhood context. |
| **`emb_latent_feature`** | GCN on PCA Similarity | Global "Biological" Similarity context. |

> [!NOTE]
> Even though we have 4 embeddings now, they are still "separated." The model hasn't decided yet which map is more important. 

**Next Part**: We will look at **Intra-Modality Attention**, where the model decides: *"For this specific spot, should I trust the physical neighbors more, or the biological cousins more?"*
