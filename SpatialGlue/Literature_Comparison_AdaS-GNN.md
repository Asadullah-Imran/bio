# Literature Comparison: AdaS-GNN vs. SOTA Models

This document provides a technical comparison between the proposed **AdaS-GNN** architecture and the current state-of-the-art (SOTA) models in spatial multi-omics integration: **SpatialGlue** (Nature Methods, 2024) and **COSMOS** (Nature Communications, 2024).

---

## 1. SpatialGlue (Nature Methods, 2024)
**Full Title**: *Hierarchical attention-based integration of multi-omics data for spatial domain identification.*

### Mechanism:
SpatialGlue uses a hierarchical attention mechanism across modality-specific GCNs. It handles multiple views (Spatial graph and Feature graph) and fuses them via weighted attention.

### Key Differences from AdaS-GNN:
*   **Graph Dynamics**: SpatialGlue uses **Static Graphs**. Once the KNN graph is built based on physical coordinates, it remains unchanged. AdaS-GNN uses **Dynamic Pruning**, where edges are dropped if neighbors are biologically dissimilar.
*   **Convolutional Layer**: SpatialGlue relies on standard **Graph Convolutional Networks (GCN)**, which are susceptible to "over-smoothing." AdaS-GNN utilizes **GATv2** (Graph Attention Network v2), which allows nodes to prioritize specific neighbors dynamically.
*   **Boundary Handling**: SpatialGlue often results in "blurry" boundaries between tissue layers because it forces information flow across all physical neighbors. AdaS-GNN acts as a **"High-Pass Filter"** at tissue boundaries by cutting edges that connect different cell types.

---

## 2. COSMOS (Nature Communications, 2024)
**Full Title**: *Cooperative integration of spatially resolved multi-omics data with COSMOS.*

### Mechanism:
COSMOS focuses on "cooperative" aggregation. It uses dual GCN branches and a loss function designed to balance the contributions of different omics layers.

### Key Differences from AdaS-GNN:
*   **Learning Objective**: COSMOS is primarily driven by **Reconstruction Loss**. It tries to recreate the original gene/protein counts. AdaS-GNN introduces **Contrastive Loss (InfoNCE)**. Instead of just getting the counts right, AdaS-GNN focuses on making the latent representation of a cell unique and distinguishable from its neighbors.
*   **Topology Alignment**: COSMOS assumes that the underlying graph structure for RNA and Protein is relatively consistent and static. AdaS-GNN acknowledges that different modalities might benefit from **Modality-Specific Graph Refinement**, pruning the spatial map differently for RNA vs. Protein based on local signal quality.

---

## 3. Comparative Technical Matrix

| Feature | SpatialGlue (NM 2024) | COSMOS (NC 2024) | **AdaS-GNN (Proposed)** |
| :--- | :--- | :--- | :--- |
| **GNN Foundation** | GCN (Static) | GCN (Static) | **GATv2 (Attention-based)** |
| **Graph Philosophy** | Anchor (Physical Truth) | Cooperative (Shared Map) | **Refinement (Biological Map)** |
| **Edge Management** | Fixed KNN | Fixed KNN | **Dynamic Pruning / Edge Masking** |
| **Fusion Loss** | MSE (Reconstruction) | MSE (Weighted) | **InfoNCE (Contrastive Alignment)** |
| **Latency/Complexity** | Low | Low | **High (Graph re-evaluation required)** |
| **Boundary Resolution** | Moderate | Moderate | **High (Pruning prevents leakage)** |

---

## 4. Why AdaS-GNN is a Necessary Evolution

### Solving the "Over-Smoothing" Problem
In standard GNNs (GCN), the final representation of a cell is essentially the average of its neighborhood. In complex tissues (like the brain cortex or tumor margins), a cell is often physically adjacent to a cell of a completely different type. 
*   **The SOTA Flaw**: SpatialGlue and COSMOS will average these two cells together, making the resulting clusters "vague."
*   **The AdaS-GNN Solution**: By calculating similarity in the first layer and **pruning the edge**, AdaS-GNN ensures that "No information crosses the border" between different tissue layers.

### Better Multi-Modal Alignment
While SpatialGlue uses attention to weight modalities, it does not explicitly force the modalities into a shared manifold. 
*   **InfoNCE Innovation**: The Contrastive Loss in AdaS-GNN treats the RNA and Protein as two "views" of the same object. This mathematically forces a much tighter alignment, allowing for more robust cross-modal discovery (e.g., finding RNA markers for protein-defined clusters).

---

## 5. Summary for Supervisor Pitch
> "While SpatialGlue and COSMOS are excellent for general data integration, they share a fundamental engineering limitation: they treat the spatial graph as a fixed, unchangeable constraint. AdaS-GNN is the first architecture that **learns the tissue topology** by dynamically pruning edges at biological boundaries, resulting in higher resolution spatial domains and more accurate cross-modality alignment via Contrastive Learning."
