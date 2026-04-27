# SpatialGlue: GCN Architecture & Attention Deep Dive

This document provides a detailed technical explanation of the **Graph Convolutional Network (GCN)** and **Attention Mechanisms** within the SpatialGlue model. It traces the data from initial encoding through the hierarchical attention layers to final reconstruction.

---

## 🏗️ 1. The GCN Core: Transformation & Propagation

The GCN is the fundamental building block of the model. Its purpose is to integrate a spot's biological features with its surrounding context (spatial or phenotypic).

### The Mathematical Formula
Every GCN layer (found in the `Encoder` and `Decoder` classes in `model.py`) performs two primary operations:

$$Z = \hat{A} \cdot (X \cdot W)$$

1.  **Linear Transformation ($X \cdot W$)**:
    *   **Input ($X$)**: The PCA features of the spot (e.g., 20 or 50 dimensions).
    *   **Weight ($W$)**: A learnable matrix that projects the features into the **64-dimensional latent space**.
    *   *Implementation*: `x = torch.mm(feat, self.weight)`
2.  **Feature Propagation / Aggregation ($\hat{A} \cdot \text{result}$)**:
    *   **Adjacency ($\hat{A}$)**: The normalized adjacency matrix (N x N).
    *   **The Action**: For every spot, the model calculates a weighted average of its neighbors' transformed features.
    *   *Implementation*: `x = torch.spmm(adj, x)`

> [!NOTE] 
> **Why Normalized?** SpatialGlue uses $\hat{A} = D^{-1/2} A D^{-1/2}$ to ensure that spots with many neighbors don't produce massive values, keeping the neural network stable.

---

## 🧬 2. The Encoding Process: One Modality, Two Maps

SpatialGlue doesn't just run one GCN. It runs the **same encoder** over **two different graphs** simultaneously for each modality (RNA and Protein).

### The Parallel Views:
1.  **Spatial View**: Uses the `adj_spatial` matrix. 
    *   *Question*: "What does this spot look like based on its physical neighbors in the tissue?"
2.  **Feature View**: Uses the `adj_feature` matrix.
    *   *Question*: "What does this spot look like based on other spots with similar gene/protein expression?"

**State of the Tensors**: After encoding, the model holds 4 distinct representations:
*   RNA (Spatial View)
*   RNA (Feature View)
*   Protein (Spatial View)
*   Protein (Feature View)

---

## ⚖️ 3. Layer 1: Intra-Modality Attention (Level 1 Aggregation)

At this stage, we have two competing "opinions" for the RNA modality. The `AttentionLayer` acts as a judge to merge them.

### Input/Output:
*   **Input**: Two embeddings (Spatial and Feature) for a single modality.
*   **Output**: A single merged **Latent Representation** for that modality and a set of weights ($\alpha$).

### The Mechanism:
The model calculates the importance score ($\alpha$) for each view:
1.  **Scoring**: It applies a learnable weight ($W_\omega$) and a context vector ($u_\omega$) to the representations.
2.  **Softmax**: It uses a `softmax` function to ensure the two weights add up to 1.0 (e.g., Spatial gets 0.7, Feature gets 0.3).
3.  **Weighted Sum**: The final modality embedding is:
    $$\text{Embedding}_{\text{RNA}} = \alpha_1 \cdot \text{Emb}_{\text{Spatial}} + \alpha_2 \cdot \text{Emb}_{\text{Feature}}$$

---

## 🤝 4. Layer 2: Inter-Modality Attention (The "Glue")

This is the most critical step where RNA and Protein are finally integrated.

### Input/Output:
*   **Input**: Unified RNA Latent Vector and Unified Protein Latent Vector.
*   **Output**: **`emb_latent_combined`** (The final 64D representation used for clustering).

### Why this is powerful:
Unlike simple averaging, this cross-omic attention allows the model to be selective. For example, if the Protein data is noisy in a specific region of the tissue, the model will automatically assign a higher $\alpha$ to the RNA signal for those specific spots.

---

## 🔄 5. The Decoder: Quality Control & Alignment

The `Decoder` is another GCN layer that works in reverse. 

### Roles of the Decoder:
1.  **Reconstruction Loss**: It takes the final 64D "summary" and tries to rebuild the original 20D PCA features. If it fails, the "summary" wasn't good enough, and the model updates its weights.
    *   *Logic*: $Loss = MSE(\text{Original PCA}, \text{Decoded PCA})$
2.  **Correspondence Loss (Alignment)**: This is the "Glue" logic. The model passes RNA data through the **Protein Decoder** and then back through the **Protein Encoder**.
    *   *Goal*: If the RNA data can "survive" the journey through the Protein neural pipeline, it prove that the two modalities are perfectly aligned in the 64D space.

---

## ⏱️ 6. Propagation & Stopping Criteria

### How Propagation Happens:
Propagation is **recursive**. While each GCN layer mathematically looks at "1-hop" neighbors (direct contacts), the training process over hundreds of epochs allows information to effectively diffuse across the tissue. Since the model is end-to-end, the attention weights and feature transformations are updated based on information "flowing" through the adjacency matrices.

### When does it stop?
In `SpatialGlue_pyG.py`, the training is governed by a fixed loop:
*   **Default**: 600 epochs for SPOTS data (up to 1600 for ATAC data).
*   **Criterion**: There is no early stopping. The model runs for the full duration to ensure the `Correspondence Loss` (the most difficult loss to minimize) has reached a stable state, ensuring the RNA and Protein spaces are truly unified.

---

## 🎯 Conclusion
The GCN part of SpatialGlue is a hierarchical funnel:
1.  **Propagate** local information using graphs.
2.  **Merge** different graph views using Intra-Modality attention.
3.  **Fuse** modalities using Inter-Modality attention.
4.  **Verify** the result using Reconstruction and Correspondence decoders.
