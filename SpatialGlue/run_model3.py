import torch
import scanpy as sc
import numpy as np
import sys
import matplotlib.pyplot as plt

# Adding SpatialGlue module path
sys.path.append('.') 
from SpatialGlue.preprocess import construct_neighbor_graph, pca, clr_normalize_each_cell
from SpatialGlue.SpatialGlue_pyG import Train_SpatialGlue
from SpatialGlue.utils import clustering

# ---------------------------------------------------------
# Step 1: Data Loading and Processing (Preparing the Raw Data)
# ---------------------------------------------------------
print("Loading Mouse Spleen Data...")
rna_path = './SpatialGlue_Data/Mouse_Spleen/adata_RNA.h5ad'
pro_path = './SpatialGlue_Data/Mouse_Spleen/adata_Pro.h5ad'

adata_omics1 = sc.read_h5ad(rna_path)
adata_omics2 = sc.read_h5ad(pro_path)


adata_omics1.var_names_make_unique()
adata_omics2.var_names_make_unique()

# Specify data type
data_type = 'SPOTS'

# Fix random seed
from SpatialGlue.preprocess import fix_seed
random_seed = 2022
fix_seed(random_seed)


from SpatialGlue.preprocess import clr_normalize_each_cell, pca

# RNA
sc.pp.filter_genes(adata_omics1, min_cells=10)
sc.pp.highly_variable_genes(adata_omics1, flavor="seurat_v3", n_top_genes=3000)
sc.pp.normalize_total(adata_omics1, target_sum=1e4)
sc.pp.log1p(adata_omics1)
sc.pp.scale(adata_omics1)

adata_omics1_high =  adata_omics1[:, adata_omics1.var['highly_variable']]
adata_omics1.obsm['feat'] = pca(adata_omics1_high, n_comps=adata_omics2.n_vars-1)

# Protein
adata_omics2 = clr_normalize_each_cell(adata_omics2)
sc.pp.scale(adata_omics2)
adata_omics2.obsm['feat'] = pca(adata_omics2, n_comps=adata_omics2.n_vars-1)

