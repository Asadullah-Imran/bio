# SpatialGlue Model Deep Dive - Part 3: The Attention Mechanisms

In Part 2, we generated four different "views" of the tissue. Now, the model must decide which views to trust. This is the **Attention Phase**, where the `AttentionLayer` in `model.py` calculates the relative importance of every graph and every modality.

---

## 🧐 What is an Attention Layer?

Think of the Attention Layer as a **"Judge."**
*   **Input**: Two different versions of the same spot (e.g., RNA-Spatial and RNA-Feature).
*   **Decision**: It assigns a weight ($\alpha$) to each version.
*   **Output**: A single, weighted average representation.

If a spot is in the middle of a large, uniform tissue region, the **Spatial Graph** might get more weight. If a spot is a lone T-cell surrounded by different cells, the **Feature Graph** might get more weight.

---

## 1. Intra-Modality Attention (The First Choice)

The first level of attention happens *within* each modality. 

```python
# From model.py
emb_latent_omics1, alpha_omics1 = self.atten_omics1(emb_latent_spatial_omics1, emb_latent_feature_omics1)
emb_latent_omics2, alpha_omics2 = self.atten_omics2(emb_latent_spatial_omics2, emb_latent_feature_omics2)
```

*   **RNA Judge (`atten_omics1`)**: It looks at the RNA-Spatial and RNA-Feature views and merges them into a single **"Best RNA Representation."**
*   **Protein Judge (`atten_omics2`)**: It does the same for the two Protein views.

At this stage, we have one unified RNA embedding and one unified Protein embedding for every spot.

---

## 2. Inter-Modality Attention (The "Glue")

This is the most critical step of `SpatialGlue`. The model now has to "glue" the RNA and Protein worlds together.

```python
# The final merge
emb_latent_combined, alpha_omics_1_2 = self.atten_cross(emb_latent_omics1, emb_latent_omics2)
```

*   **Cross-Modal Judge (`atten_cross`)**: It looks at the RNA summary and the Protein summary. 
*   **The Weight (`alpha`)**: It calculates whether RNA or Protein is more "informative" for that specific spot.

> [!TIP]
> This is why SpatialGlue is so powerful. It doesn't just average the data. In one cluster, it might realize: *"My protein data is very clear here, so I'll give it 80% weight."* In another cluster: *"The protein is noisy here, I'll trust the RNA 90% instead."*

---

## 📉 Summary: The Hierarchy of Attention

The model makes three decisions for every spot:

| Decision | Inputs | Result |
| :--- | :--- | :--- |
| **RNA Aggregation** | Spatial vs. Feature (RNA) | One **RNA Latent Vector** |
| **Protein Aggregation** | Spatial vs. Feature (Prot) | One **Protein Latent Vector** |
| **Multi-Omics Fusion** | RNA Vector vs. Protein Vector | The final **SpatialGlue Latent Vector** |

### The Final "Output"
The final result of Part 3 is `emb_latent_combined`. This is a **64-dimensional vector** that represents the absolute best integrated "truth" the model can find for each spot.

**Next Part**: We will move to **Part 4: The Training Loop & Loss Functions**. We'll see how the model "checks its work" using **Reconstruction** and **Correspondence** to make sure these attention weights are actually correct!
