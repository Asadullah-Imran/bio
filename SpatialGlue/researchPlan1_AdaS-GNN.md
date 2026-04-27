# Research Proposal: AdaS-GNN
## Adaptive Spatial Multi-omics Graph Neural Network

**Working Title**: AdaS-GNN  
**Goal**: Overcoming the "Over-smoothing" and "Static Graph" limitations of current spatial multi-omics models (like SpatialGlue).

---

## 1. Executive Summary
Current state-of-the-art models for spatial multi-omics integration (e.g., SpatialGlue) rely on a **static physical map**. They assume that cells which are physically touching are always biologically similar. This leads to **"Over-smoothing"** at tissue boundaries (e.g., the interface between tumor and stroma), where biologically distinct cells are forced to share information.

**AdaS-GNN** introduces a **Dynamic Edge-Updating Module** that allows the neural network to "rewrite" the tissue map during training—pruning connections between dissimilar neighbors and strengthening links between functionally related cells.

---

## 2. Proposed Architecture

### Module 1: Dual-Omics Feature Extraction
*   **Purpose**: Processing raw modalities (RNA/Protein/ATAC) and building initial spatial benchmarks.
*   **Tech**: PyTorch Dataloaders, AnnData processing.
*   **Tasks**: Normalization, dimensionality reduction (PCA/LSI), and building the initial $K_{spatial}$ adjacency matrix.
*   **Team Workload**: Redowan & Arnob.

### Module 2: Dynamic Graph Attention (The Core Innovation)
*   **Purpose**: Move beyond standard GCNs to a dynamic graph learning framework.
*   **Core Tech**: GATv2 (Graph Attention Networks v2) + PyTorch Geometric (PyG).
*   **Mechanism**: 
    1.  Perform initial attention using GATv2.
    2.  Calculate **Cosine Similarity** between learned node embeddings.
    3.  Apply a **Differentiable Edge Mask** to prune edges where similarity falls below a learned threshold.
*   **Team Workload**: Pulok, Tarequl, & [USER].

### Module 3: Contrastive Cross-Omics Fusion
*   **Purpose**: Robustly align the RNA and Protein worlds in a shared latent space.
*   **Core Tech**: InfoNCE Loss (Contrastive Learning).
*   **Mechanism**: Maximize the mutual information between the RNA embedding of Spot $i$ and its corresponding Protein embedding, while pushing away embeddings of other spots.
*   **Team Workload**: [USER] (Custom Loss Function Design).

---

## 3. Mathematical Foundation

### A. Dynamic Adjacency Weight ($A'_{ij}$)
To prevent static over-smoothing, we propose a similarity-gated adjacency matrix:

$$A'_{ij} = \text{Softmax} \left( \frac{\text{emb}_i \cdot \text{emb}_j}{\tau} \right) \cdot M_{ij}$$

*   $M_{ij}$: The initial Spatial Mask.
*   $\text{emb}_i, \text{emb}_j$: Latent vectors from the GATv2 layer.
*   $\tau$: Temperature scaling factor.

### B. Contrastive Fusion Loss ($\mathcal{L}_{InfoNCE}$)
Instead of simple MSE, we align modalities by treating paired omics as positive samples:

$$\mathcal{L} = -\log \frac{\exp(\text{sim}(z_{i, \text{RNA}}, z_{i, \text{PRO}}) / \tau)}{\sum_{j=1}^N \exp(\text{sim}(z_{i, \text{RNA}}, z_{j, \text{PRO}}) / \tau)}$$

---

## 4. Technical Roadmap & Project Structure (GitHub Setup)

```text
AdaS-GNN/
├── data/                  # Raw .h5ad files
├── src/
│   ├── preprocess/        # Normalization, CLR, PCA
│   ├── layers/
│   │   ├── gat_v2.py      # GATv2 Implementation
│   │   └── dynamic_adj.py # Edge Pruning/Masking Logic
│   ├── models/
│   │   └── adas_gnn.py    # Overall Architecture
│   ├── loss/
│   │   └── contrastive.py # InfoNCE Implementation
│   └── trainer.py         # Training loop & Schedule
├── notebook/              # Discovery & Visualization
└── run_adas.py            # Main entry point
```

---

## 5. Supervisor Pitch Strategy
1.  **The Baseline**: We use SpatialGlue as our state-of-the-art benchmark.
2.  **The Gap**: SpatialGlue's static graph forces noise propagation across tissue layers.
3.  **The Solution**: AdaS-GNN uses dynamic pruning and contrastive loss to ensure only biologically meaningful information is shared across the graph.
4.  **Innovation**: This is not just applying a tool; it is a novel architecture potentially publishable in bioinformatics journals.
