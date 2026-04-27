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

adata_rna = sc.read_h5ad(rna_path)
adata_pro = sc.read_h5ad(pro_path)

# RNA Processing (Normalization + Log + HVG)
sc.pp.normalize_total(adata_rna, target_sum=1e4)
sc.pp.log1p(adata_rna)
sc.pp.highly_variable_genes(adata_rna, n_top_genes=3000)
adata_rna_filtered = adata_rna[:, adata_rna.var.highly_variable].copy()

# Protein Processing (CLR Normalization)
adata_pro = clr_normalize_each_cell(adata_pro)

# Dimensionality Reduction (PCA) - To simplify the model
adata_rna_filtered.obsm['feat'] = pca(adata_rna_filtered, n_comps=50)
adata_pro.obsm['feat'] = pca(adata_pro, n_comps=21)

# ---------------------------------------------------------
# Step 2: Graph Construction and Training (The AI "Glue" Phase)
# ---------------------------------------------------------
print("Building Spatial Neighbor Graphs...")
graph_data = construct_neighbor_graph(adata_rna_filtered, adata_pro, datatype='SPOTS')

print("Starting Model Training (600 Epochs)...")
# For SPOTS data, automatic weights [1, 5, 1, 1] will be set
model = Train_SpatialGlue(graph_data, datatype='SPOTS', device=torch.device('cuda' if torch.cuda.is_available() else 'cpu'))
output = model.train()

# Saving output embeddings
adata_rna.obsm['SpatialGlue'] = output['SpatialGlue']











import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

# --- Step 5: Post-Processing (Clustering) ---
print("---------------------------------------------------------")
print("Identifying Spatial Domains...")
from SpatialGlue.utils import clustering
clustering(adata_rna, n_clusters=7, key='SpatialGlue', add_key='SpatialGlue_cluster', method='leiden')

# --- Step 6: Detailed Observations and Visualization ---
print("\n--- Generating Full Observation Report ---")

# 1. Viewing the Spatial Map (The Physical View)
fig, ax = plt.subplots(1, 2, figsize=(16, 7))
sc.pl.spatial(adata_rna, color='SpatialGlue_cluster', spot_size=1.2, 
              title="SpatialGlue: Tissue Domains", ax=ax[0], show=False)

# 2. Protein Signal Heatmap (The Biological View)
# This will show which proteins are more abundant in which cluster (e.g., CD3 abundance indicates T-cell Zone)
print("Creating Protein Analysis Heatmap...")
adata_pro.obs['SpatialGlue_cluster'] = adata_rna.obs['SpatialGlue_cluster']
sc.pl.matrixplot(adata_pro, var_names=adata_pro.var_names, groupby='SpatialGlue_cluster', 
                 cmap='viridis', title="Protein Expression per Cluster", ax=ax[1], show=False)
plt.tight_layout()
plt.show()

# 3. Cluster Size Analysis (Statistical View)
print("\n--- Cluster Size Distribution (%) ---")
counts = adata_rna.obs['SpatialGlue_cluster'].value_counts(normalize=True) * 100
for cluster_id, percentage in counts.sort_index().items():
    print(f"Cluster {cluster_id}: {percentage:.2f}% of the tissue")

# 4. Modality Weight Analysis (AI's Decision View)
print("\n--- Modality Weights (AI's Decision) ---")
weights = pd.DataFrame(output['alpha'], columns=['RNA_Weight', 'Protein_Weight'])
avg_rna = weights['RNA_Weight'].mean()
avg_pro = weights['Protein_Weight'].mean()

print(f"Average RNA Importance: {avg_rna:.2f}")
print(f"Average Protein Importance: {avg_pro:.2f}")

if avg_pro > 0.4:
    print("Interpretation: Protein data is contributing significantly to defining these borders!")
else:
    print("Interpretation: RNA data is the primary driver for these domains.")

print("\n--- Final Observation Summary ---")
print("1. Look at the Spatial Map: Spots of the same color form a 'Domain'.")
print("2. Look at the Heatmap: Bright yellow bars show which proteins define that color.")
print("3. Example: If Cluster 3 is yellow for 'CD3', then Cluster 3 is the T-Cell Zone.")

print("\nAll steps completed successfully!")











# # ---------------------------------------------------------
# # Step 3: Clustering and Visualization (Interpretation)
# # ---------------------------------------------------------
# print("Identifying Spatial Domains using Leiden Clustering...")
# clustering(adata_rna, n_clusters=7, key='SpatialGlue', add_key='SpatialGlue_cluster', method='leiden')

# # Result 1: Spatial Map (The Biological Map)
# print("\n--- Displaying Spatial Domains ---")
# sc.pl.spatial(adata_rna, color='SpatialGlue_cluster', spot_size=1.2, 
#               title="SpatialGlue: Tissue Domains in Mouse Spleen")

# # Result 2: Modality Weights (RNA vs Protein Importance)
# print("\n--- Modality Weights Analysis ---")
# # This will show where RNA or Protein had more influence in the cells
# import pandas as pd
# weights = pd.DataFrame(output['alpha'], columns=['RNA_Weight', 'Protein_Weight'])
# print(f"Average Importance - RNA: {weights['RNA_Weight'].mean():.2f}, Protein: {weights['Protein_Weight'].mean():.2f}")

# print("\nAll steps completed successfully!")