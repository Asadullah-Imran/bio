# SpatialGlue: Research Strategy & Future Directions

This document outlines potential research avenues for extending or utilizing the SpatialGlue framework. It categorizes opportunities by biological, methodological, and algorithmic focus areas.

---

## 🔬 Potential Research Directions

### 1. Attention-Based Biological Interpretability
**Focus**: The hidden "Decision Logic" of the model.
*   **The Concept**: SpatialGlue calculates attention weights ($\alpha$) that determine which modality (RNA vs. Protein) or which graph (Spatial vs. Feature) is more trustworthy for every individual spot.
*   **Research Goal**: Map these $\alpha$ weights back to the tissue coordinates. Identify "Cross-Modality Conflict" regions where the RNA and Protein signatures clash. Research if these regions correlate with **biological boundaries** (e.g., tumor margins) or **technical noise**.

### 2. Adaptive Graph Topology
**Focus**: Optimizing the "Information Flow."
*   **The Concept**: Currently, the model uses fixed K-Nearest Neighbors ($k=6$ spatial, $k=20$ feature).
*   **Research Goal**: Develop a **Dynamic K** strategy. In areas of high cell density, $k$ should increase; in sparse areas, $k$ should decrease. Research how different graph construction methods (e.g., Delaunay Triangulation vs. Radius-based) impact the resolution of spatial domains.

### 3. Cross-Sample Transfer Learning
**Focus**: Scalability and Atlas Mapping.
*   **The Concept**: Standard SpatialGlue models are trained per-sample and cannot easily generalize to new, unseen slices.
*   **Research Goal**: Use the model as a **Spatial Encoder** for reference mapping. Research if a model pre-trained on a "Healthy Reference" can be used to perform zero-shot clustering or cell-type identification on a "Diseased Query" sample.

### 4. Advanced Loss & Multi-Task Learning
**Focus**: Algorithmic Robustness.
*   **The Concept**: The model relies on Mean Squared Error (MSE) for reconstruction and correspondence.
*   **Research Goal**: Integrate **Marker Gene Consistency** into the loss function. If a spot is predicted to be a "Neuron," the model should be penalized more heavily if it fails to reconstruct known neuronal markers (e.g., *Syt1*). This bridges the gap between unsupervised learning and known biological priors.

---

## 🎯 Recommended Core Focus: "Attention Mapping"

For immediate research impact, focusing on **Attention Interpretability** is highly recommended. It requires the least amount of architectural changes while providing the most "Biological Insight."

### First Research Action Items:
1.  **Extract Alpha**: Access the attention weights stored in `adata.uns['alpha']` (Inter-modality) and `adata.uns['alpha_omics1/2']` (Intra-modality).
2.  **Spatial Visualization**: Create heatmaps of these weights using coordinates.
    *   *Question*: "In which cluster does the model prioritize Protein over RNA?"
3.  **Data Quality Correlation**: Cross-reference high RNA-attention regions with high RNA count/quality metrics. Does the model naturally "ignore" noisy data?
4.  **Biological Validation**: Check if attention shifts occur precisely at known anatomical boundaries.

---

## 📝 Research Log & Observations
*Use this section to track your findings as you explore the directions above.*

- **[Date]**:
- **[Experiment]**:
- **[Observation]**:
