# SpatialGlue Code Walkthrough

This document serves as a study guide to help you navigate and understand the codebase of **SpatialGlue**, a dual-attention Graph Neural Network (GNN) designed to decipher spatial domains from spatial multi-omics data.

---

## 📂 The Directory Structure

- `data/` : Contains the input omics datasets (often structured as AnnData `adata` objects). See `readme.md` here for download/format details.
- `paper/` : Contains original artifacts relating to the publication, such as the `Manuscript.pdf` and `Supplementary file.pdf`.
- `notebooks/` *(optional/external)* : Often contains raw scripting and jupyter notebooks that load the datsets and invoke the package.
- `SpatialGlue/` : The **core Python package** containing the model logic itself. This is where all the heavy lifting occurs.

---

## 🧠 The Logical Breakdown (How to Read the Core Package)

To truly understand how this system operates, you should read the core Python files inside the `SpatialGlue/` folder in the following sequence:

### Step 1: Data Preparation (`preprocess.py`)
> **Prerequisite:** Start here! GNNs run on graphs, and this file is responsible for building those graphs from raw biological counts and physical locations.

* **`construct_neighbor_graph()`**: The main wrapper. It invokes the lower-level functions below and attaches the results to the AnnData object.
* **`construct_graph_by_coordinate()`**: Takes the (X, Y) physical locations of the spots/cells and links neighboring cells to create the **Spatial Graph**.
* **`construct_graph_by_feature()`**: Evaluates the gene/protein expression matrix and links cells with similar expression profiles to create the **Feature Graph**.
* **`adjacent_matrix_preprocessing()`**: This crucial function takes the spatial and feature graphs created above, normalizes them, and converts them into optimized PyTorch Sparse Tensors so the neural network can ingest them.

### Step 2: The Core Engine (`model.py`)
> Now that you have the graphs, read this file to see how the Neural Network is structured.

* **`Encoder` & `Decoder`**: The individual, modality-specific GNN block modules. They multiply the graphs by trainable weight matrices.
* **`AttentionLayer`**: A custom attention mechanism. It learns to weight how much importance should be given to the spatial graph versus the feature graph (within-modality), and how to balance omics 1 versus omics 2 (cross-modality).
* **`Encoder_overall`**: This class bolts everything together. It takes two modalities, generates spatial/feature representations via the `Encoder`, combines them via the `AttentionLayer`, and passes them to the `Decoder`.

### Step 3: Training Orchestration (`SpatialGlue_pyG.py`)
> This file acts as the bridge connecting your raw data inputs to the model engine defined above. 

* **Initialization**: The `Train_SpatialGlue` class is instantiated here. It immediately calls `adjacent_matrix_preprocessing()` to get the PyTorch tensors.
* **`train()`**: The main loop. It runs data through `Encoder_overall` and calculates two important losses:
    1. **Reconstruction Loss**: It penalizes the model if the output data doesn't resemble the input biological features.
    2. **Consistency Loss**: It penalizes the model if Omics 1 doesn't align nicely with Omics 2.
* Once training finishes, it yields a unified, highly optimized representation `emb_combined`.

### Step 4: Post-processing (`utils.py`)
> What do we do with the unified embeddings generated in Step 3? We cluster them to find biological spatial domains!

* **`clustering()`**: Wraps around standard community detection algorithms like `mclust` (via an R backend script), `leiden`, or `louvain`.
* **`search_res()`**: Automatically finds the right resolution for community clustering to achieve a target number of cell domains.
* **`plot_weight_value()`**: Extracts the weights learned by the `AttentionLayer` and creates violin plots to visualize which omics modality contributed the most.

---

### Summary Checklist 
1. `preprocess.py` creates 4 adjacency matrices (2 modalities x 2 graph types).
2. `SpatialGlue_pyG.py` initiates a training loop.
3. `model.py` crunches these 4 matrices to learn rich, dual-attention embeddings.
4. `SpatialGlue_pyG.py` checks exactly how good these rich embeddings are by computing reconstruction/consistency loss and backpropagating errors.
5. After `X` training epochs, `utils.py` clusters these final embeddings into biological domains (e.g., classifying a brain region or a lymph node section).
