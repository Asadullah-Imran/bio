# SpatialGlue Model Deep Dive - Part 4: Training & Loss Functions

This is the final stage of the pipeline. In Parts 1–3, we prepared the data and defined the architecture. Now, we look at the `train()` loop in `SpatialGlue_pyG.py` to see how the model actually learns and "checks its work."

---

## 🏗️ The Training Loop Overview

The model trains for **600 epochs** (by default for SPOTS data). In every epoch, it performs a **Forward Pass** to generate embeddings and then calculates a **Loss** to see how far it is from the truth.

---

## ⚖️ The Two Pillars of Loss

`SpatialGlue` uses two types of mathematical "tests" to ensure the embeddings are high-quality.

### 1. Reconstruction Loss (Self-Check)
The model tries to reconstruct the original PCA features from the integrated embedding.
*   **Logic**: *"If I summarized your RNA into a 64D vector, can I successfully rebuild the original 20D PCA patterns from that summary?"*
*   **Purpose**: Ensures the model doesn't "forget" the original raw biological signal while it's doing its complex attention math.

```python
# From SpatialGlue_pyG.py
self.loss_recon_omics1 = F.mse_loss(self.features_omics1, results['emb_recon_omics1'])
```

### 📈 Tracking Progress
The model now prints your progress at the start and end of training:
*   **Epoch 0 - Initial Loss**: Shows you the "starting error" before the model has learned anything.
*   **Final Loss**: Shows you the total minimized error after training is complete.

### 2. Correspondence Loss (Cross-Check)
This is the most advanced part of `SpatialGlue`. It forces the RNA and Protein worlds to speak the same language. 

**The "Cross-Talk" Test:**
1.  Take the **RNA Embedding**.
2.  Pass it through the **Protein Decoder** and then back through the **Protein Encoder**.
3.  Compare the result to the original RNA embedding.

```python
# From model.py (The architectural trick)
emb_latent_omics1_across_recon = self.encoder_omics2(self.decoder_omics2(emb_latent_omics1, ...), ...)
```
*   **Objective**: If the RNA data can accurately pass through the "Protein Pipeline" and still look like itself, it means the RNA and Protein latent spaces are **perfectly aligned**. This is the "Glue" in `SpatialGlue`.

---

## ⚖️ Balancing the Modalities (`weight_factors`)

You'll notice the loss is a weighted sum:
```python
loss = 1 * loss_recon_rna + 5 * loss_recon_protein + 1 * loss_corr_rna + 1 * loss_corr_protein
```

> [!IMPORTANT]
> **Why is Protein multiplied by 5?**
> As we discussed, RNA often has a stronger signal than Protein in multi-omics experiments. By multiplying the Protein Reconstruction loss by 5, we force the Neural Network to pay **5x more attention** to protein errors. This prevents the RNA from "bullying" the protein and dominating the final output.

---

## 🏁 The Final Result: `emb_combined`

After 600 epochs of adjusting weights to minimize these 4 losses, the model is finished.
*   **`self.optimizer.step()`**: The math that actually updates the weights.
*   **`F.normalize`**: At the very end, the model normalizes the embeddings so they all sit on a unit sphere (this makes clustering algorithms like Leiden work much better).

### 🎁 What do you get at the end?
The `output` dictionary contains:
1.  **`SpatialGlue`**: The final, integrated 64D embedding (the "Truth").
2.  **`alpha`**: The attention weights (knowing exactly which modality "won" in each cluster).

---

## 🎯 Conclusion of the Deep Dive

Congratulations! You've traced the data from **Raw Counts** $\rightarrow$ **PCA Patterns** $\rightarrow$ **Graph Networks** $\rightarrow$ **Attention Judgments** $\rightarrow$ **Optimized Embeddings**.

You now understand the full internal machinery of `SpatialGlue`. You are ready to use these embeddings for high-resolution spatial clustering! 🧬✨
