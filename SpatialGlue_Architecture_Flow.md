# SpatialGlue Architecture & Data Flow

This document provides a step-by-step breakdown of how data flows through the SpatialGlue model, specifically explaining the relationship between **GCNs** and the **Attention Mechanism**.

---

## 1. High-Level Architecture Flow

The model follows an **Encoder-Aggregator-Decoder** structure. It processes multiple modalities (e.g., RNA and Protein) and multiple graphs (Spatial and Feature) simultaneously.

### The Sequence of Events:
1.  **Input**: Multi-omics features + Normalized Graphs.
2.  **GCN Encoding**: Features are passed through modality-specific GCNs.
3.  **Within-Modality Attention**: Combines Spatial and Feature information for each modality.
4.  **Cross-Modality Attention**: Fuses the two modalities into one **Unified Embedding**.
5.  **GCN Decoding**: The unified embedding is projected back to reconstructed features.

---

## 2. Detailed Data Path

Based on `model.py`, here is exactly what happens in the `forward()` pass:

### Phase A: Modality-Specific GCNs
The model runs **four** separate GCN operations.
- `emb_spatial_RNA` = GCN_Enc_RNA(RNA_features, **Spatial_Graph**)
- `emb_feature_RNA` = GCN_Enc_RNA(RNA_features, **Feature_Graph**)
- `emb_spatial_PRO` = GCN_Enc_PRO(PRO_features, **Spatial_Graph**)
- `emb_feature_PRO` = GCN_Enc_PRO(PRO_features, **Feature_Graph**)

### Phase B: Within-Modality Attention (The First "Mixer")
For each modality, the model asks: *"How much should I trust the spatial context vs. the expression profile?"*
- `emb_RNA` = Attention(emb_spatial_RNA, emb_feature_RNA)
- `emb_PRO` = Attention(emb_spatial_PRO, emb_feature_PRO)

### Phase C: Cross-Modality Attention (The Second "Mixer")
Now the model fuses the two different types of biological data:
- **`emb_unified`** = Attention(emb_RNA, emb_PRO)
This `emb_unified` (also called `SpatialGlue` in results) is the final output used for clustering/analysis.

### Phase D: Reconstruction (The Decoders)
To ensure the training is accurate, the model tries to work backwards:
- `recon_RNA` = GCN_Dec_RNA(emb_unified, **Spatial_Graph**)
- `recon_PRO` = GCN_Dec_PRO(emb_unified, **Spatial_Graph**)

---

## 3. Key Concepts Clarification

### Is GCN from Encoder to Decoder?
**Yes.** GCN is the mechanism used at both the beginning (Encoder) and the end (Decoder). It ensures that every representation the model learns is "context-aware" (it knows about its neighbors).

### Is Attention inside GCN?
**No.** Attention is a separate layer that acts as a connector.
- **GCN** captures **Local Context** (Spatial/Feature neighbors).
- **Attention** performs **Global Weighting** (Deciding which graph or which modality is more important for a particular cell).

### The "Sandwich" Diagram
Imagine the architecture as a sandwich:
- **[Top Bread]**: GCN Encoders (Gathering neighbor data)
- **[The Filling]**: Attention Layers (Merging different data types)
- **[Bottom Bread]**: GCN Decoders (Verifying the data by reconstructing it)

---

## 4. Visual Summary

```mermaid
graph TD
    A[Input Features] --> B[GCN Encoders]
    G[Graphs] --> B
    B --> C{Attention Layer 1}
    C --> |Weighted Sum| D{Attention Layer 2}
    D --> |Unified Embedding| E[GCN Decoders]
    E --> F[Reconstructed Features]
    
    subgraph "Encoder Stage"
    B
    end
    
    subgraph "Fusion Stage"
    C
    D
    end
    
    subgraph "Decoder Stage"
    E
    end
```
