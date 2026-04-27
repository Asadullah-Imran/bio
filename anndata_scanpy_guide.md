# A Beginner's Guide to AnnData & Scanpy

If you are new to bioinformatics, `AnnData` (Annotated Data) and `Scanpy` can look intimidating. But don't worry—at their core, they are just **super-powered Excel spreadsheets** specific to biology. 

This guide breaks down exactly what you are seeing in your `data_analysis.ipynb` notebook and provides tips on how to handle it.

---

## 1. What is AnnData? (The Anatomy of your Data)
In Python data science, people usually use `pandas.DataFrame` (like an Excel sheet) to hold data. 

In single-cell biology, we use **AnnData** instead. Why? Because a single-cell experiment doesn't just produce one table; it produces a massive expression matrix, *plus* metadata about the cells, *plus* metadata about the genes, *plus* spatial coordinates. AnnData holds all these interlocking tables together in one convenient object.

When you print an `adata` (AnnData) object, it tells you exactly what tables it contains.

---

## 2. Deciphering Your Dataset Outputs

You printed two different datasets. Let's break down exactly what they mean.

### Dataset 1 (The Protein Data)
```text
AnnData object with n_obs × n_vars = 2653 × 21
    obsm: 'spatial'
```
*   `n_obs = 2653`: **Observations (Cells/Spots)**. You have exactly 2,653 cells (or spatial spots) in this tissue sample.
*   `n_vars = 21`: **Variables (Features)**. In this case, it is counting **Proteins**. You tracked 21 different proteins. 
*   `obsm`: **Observation Matrices**. A multi-dimensional array attached to your cells. `obsm: 'spatial'` means the X and Y (and maybe Z) structural coordinates of where those 2,653 cells physically lay on the slide are saved here. 

### Dataset 2 (The RNA/Gene Data)
```text
AnnData object with n_obs × n_vars = 2653 × 32285
    var: 'gene_ids', 'feature_types', 'genome'
    obsm: 'spatial'
```
*   `n_obs = 2653`: Notice this is the exact same number of cells as Dataset 1! This means you are looking at the exact same tissue sample. 
*   `n_vars = 32285`: You tracked **32,285 different Genes (RNA)**. 
*   `var`: **Variable Metadata**. This is extra information about your 32k genes. Here, you have 3 extra columns of info: their true ID (`gene_ids`), their type (`feature_types`), and what reference genome they came from (`genome`). 
*   `obsm`: Once again, the physical coordinates of the cells are saved in `spatial`.

---

## 3. How to Actually View the Data
If `adata` is your AnnData object, here is how you extract the data out of it like a normal pandas dataframe:

*   **`adata.X`**: The core data! This is a matrix of 2653 rows x 32285 columns containing the actual count of RNA/Proteins.
*   **`adata.obs`**: The metadata about the cells (e.g., Which cluster mapping they belong to, how many genes they express). You can view it via `print(adata.obs.head())`.
*   **`adata.var`**: The metadata about the genes/proteins. View via `print(adata.var.head())`.
*   **`adata.obsm['spatial']`**: The physical locations. View via `print(adata.obsm['spatial'])`.

---

## 4. Scanpy Tips & Tricks (`sc.pp`, `sc.tl`, `sc.pl`)

`Scanpy` (`sc`) is the standard Python package designed specifically to edit and plot AnnData objects. It comes with three main utility branches:

### 🧹 Preprocessing (`sc.pp`)
These are used to clean your data before actual analysis (like filtering dead cells out).
*   `sc.pp.filter_cells(adata, min_genes=200)`: Drops any dead/empty cells that express fewer than 200 genes.
*   `sc.pp.filter_genes(adata, min_cells=3)`: Drops any garbage genes that appear in fewer than 3 cells across the whole tissue.
*   `sc.pp.normalize_total(adata)`: Normalizes the counts per cell so you can fairly compare a cell with 10k total RNA to a cell with 5k total RNA.
*   `sc.pp.log1p(adata)`: Log-transforms the data. Essential for making biological "spikes" less extreme before feeding data into Neural Networks.

### 🛠️ Tools/Algorithms (`sc.tl`)
These do the heavy mathematical lifting and clustering.
*   `sc.tl.pca(adata)`: Runs Principal Component Analysis to reduce the 32,285 dimensions down to 50 manageable dimensions.
*   `sc.tl.leiden(adata)`: Clusters your cells into neighborhoods/groups based on similar expressions.

### 🎨 Plotting (`sc.pl`)
*   `sc.pl.spatial(adata)`: Immediately plots your tissue! It will draw 2,653 dots at the coordinates stored in `.obsm['spatial']`.
*   `sc.pl.spatial(adata, color="leiden")`: Plots the tissue, but colors the dots based on whatever clusters you calculated above.
