import torch
import scanpy as sc
import sys
import numpy as np
from scipy.sparse import issparse
# Make sure python can find the SpatialGlue module
sys.path.append('.') 

from SpatialGlue.preprocess import construct_neighbor_graph, pca, clr_normalize_each_cell
from SpatialGlue.SpatialGlue_pyG import Train_SpatialGlue

def show_info(adata, label):
    print(f"\n--- {label} ---")
    print(adata)
    # Check if X is sparse or dense
    data = adata.X[:5, :5]
    if issparse(data):
        data = data.toarray()
    print("Matrix Snippet (5x5, top-left core):")
    print(np.round(data, 4))

# ==========================================
# 1. LOAD DATA
# ==========================================


print("Loading data...")
# Make sure your original .h5ad files are exactly here!
rna_path = './SpatialGlue_Data/Mouse_Spleen/adata_RNA.h5ad'
pro_path = './SpatialGlue_Data/Mouse_Spleen/adata_Pro.h5ad'

adata_rna = sc.read_h5ad(rna_path)
adata_pro = sc.read_h5ad(pro_path)


# ==========================================
# USER QUESTION 1: "I need to see the code for log-transformation."
# ==========================================
print("Preprocessing RNA...")
# 1. Row-normalization
sc.pp.normalize_total(adata_rna, target_sum=1e4)
show_info(adata_rna, "After normalizing total (RNA)")

# 2. Log-transformation
sc.pp.log1p(adata_rna)                     
show_info(adata_rna, "After log1p transformation (RNA)")

# 3. Identify Highly Variable Genes (HVGs)
print("\nIdentifying highly variable genes (RNA)...")
sc.pp.highly_variable_genes(adata_rna, flavor="seurat_v3", n_top_genes=3000) 
print("RNA Var columns (HVG info):")
cols = ['gene_ids', 'feature_types', 'genome', 'n_cells', 'highly_variable', 'highly_variable_rank', 'means', 'variances', 'variances_norm']
existing_cols = [c for c in cols if c in adata_rna.var.columns]
print(adata_rna.var[existing_cols].head())

# Subset to HVGs
adata_rna_high = adata_rna[:, adata_rna.var.highly_variable].copy()

# 4. Scaling
sc.pp.scale(adata_rna_high)
show_info(adata_rna_high, "After scaling (RNA HVGs)")

# For Protein (ADT data), we CANNOT use `sc.pp.log1p()`. 
# Instead, the methodology dictates using a Centered Log-Ratio (CLR) transformation.
print("Preprocessing Protein (CLR-Transforming)...")
adata_pro = clr_normalize_each_cell(adata_pro)
show_info(adata_pro, "After CLR transformation (Protein)")

# 5. Protein Scaling
sc.pp.scale(adata_pro)
show_info(adata_pro, "After scaling (Protein)")

# Compress dimensions even further using PCA so the Neural Network doesn't crash 
# from too much input variables. (Methodology states exactly 50 PCs for RNA, 21 PCs for Protein)
print("\nPerforming PCA...")
adata_rna_high.obsm['feat'] = pca(adata_rna_high, n_comps=50)
print(f"RNA PCA Feat Shape: {adata_rna_high.obsm['feat'].shape}")
print("RNA PCA Snippet (top 5 spots, top 5 PCs):")
print(np.round(adata_rna_high.obsm['feat'][:5, :5], 4))

adata_pro.obsm['feat'] = pca(adata_pro, n_comps=21)
print(f"Protein PCA Feat Shape: {adata_pro.obsm['feat'].shape}")
print("Protein PCA Snippet (top 5 spots, top 5 PCs):")
print(np.round(adata_pro.obsm['feat'][:5, :5], 4))

# Finalize RNA variable back to the subsetted version for graph construction
adata_rna = adata_rna_high


# ==========================================
# 2. CONSTRUCT GRAPHS
# ==========================================
print("Constructing spatial and feature graphs...")
# 'SPOTS' automatically configures the neighbor math for mouse spleen
graph_data = construct_neighbor_graph(adata_rna, adata_pro, datatype='SPOTS')


# ==========================================
# USER QUESTION 2: "Is the weight factors [1, 5, 1, 1] fixed? Give me reasoning."
# ==========================================
# REASONING: The 4 weight factors correspond to:
# [Recon Loss RNA, Recon Loss Protein, Consistency Loss RNA, Consistency Loss Protein]
#
# Q: Why is Protein Reconstruction Loss multiplied by 5x? 
# A: Because RNA has 50 dimensions (PCs) and Protein only has 21! If you gave them 
#    both a weight of 1, the Neural Network would prioritize the RNA data simply 
#    because the RNA matrix is twice as large. By multiplying the Protein error 
#    gradient by 5, it forces the Neural Network to pay exactly equal attention 
#    to both modalities so the Protein doesn't get ignored!
#
# They are NOT permanently fixed. If you used CITE-seq data instead of SPOTS, 
# the Nature Methods paper explicitly changes them to [1, 10, 1, 10].


# ==========================================
# 3. INITIALIZE AND TRAIN MODEL
# ==========================================
print("Initializing SpatialGlue Model...")
# Setting datatype='SPOTS' internally sets epochs to exactly 600, and weights to [1, 5, 1, 1]
model = Train_SpatialGlue(graph_data, datatype='SPOTS', device=torch.device('cpu'))

print("Training started...")
# This will output a massive progress bar in your terminal
output = model.train()


# ==========================================
# 4. SAVE EMBEDDINGS
# ==========================================
print("Saving embeddings back into RNA anndata...")

# Extracted from the dual-attention aggregation layer!
adata_rna.obsm['SpatialGlue'] = output['SpatialGlue']

print("---------------------------------------------------------")
print("5. POST-PROCESSING (CLUSTERING)")
print("---------------------------------------------------------")
from SpatialGlue.utils import clustering
print("Clustering the embeddings to find spatial domains using Leiden...")
# We use leiden here to avoid requiring R and mclust installations
clustering(adata_rna, n_clusters=7, key='SpatialGlue', add_key='SpatialGlue_cluster', method='leiden', use_pca=False)

print("Post-processing complete! Final clusters found:")
print(adata_rna.obs['SpatialGlue_cluster'].value_counts())
print("---------------------------------------------------------")
