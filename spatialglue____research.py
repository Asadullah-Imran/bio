

import scanpy as sc

# Path for Mouse Spleen
rna_path = '/content/SpatialGlue/all_datasets/SpatialGlue/Mouse_Spleen/adata_RNA.h5ad'
pro_path = '/content/SpatialGlue/all_datasets/SpatialGlue/Mouse_Spleen/adata_Pro.h5ad'

adata_omics1 = sc.read_h5ad(rna_path)
adata_omics2 = sc.read_h5ad(pro_path)

print("Data loaded successfully from the separate data folder!")

adata_omics1.var_names_make_unique()
adata_omics2.var_names_make_unique()

print("variable named unique")

# Specify data type
data_type = 'SPOTS'

# Fix random seed
from SpatialGlue.preprocess import fix_seed
random_seed = 2022
fix_seed(random_seed)

print(adata_omics1)

print(adata_omics2)

"""# Pre-processing data
SpatialGlue adopts standard pre-processing steps for the transcriptomic and protein data. Specifically,for the transcriptomics data,the gene expression counts are log-transformed and normalized by library size via the SCANPY package. The top 3,000 highly variable genes (HVGs) are selected as input of PCA for dimension reduction. To ensure a consistent input dimension with the protein data, the first k (number of proteins) principal components are retained and used as the input of the model. The protein expresssion counts are normliazed using CLR (Centered Log Ratio). All principal components after PCA dimension reduction are used as the input of the model.
"""

from SpatialGlue.preprocess import clr_normalize_each_cell, pca

# RNA
print("RNA pre processing started...")
print("before anything (rna)",adata_omics1)
sc.pp.filter_genes(adata_omics1, min_cells=10)
print("After filtering genes (RNA):", adata_omics1)

sc.pp.highly_variable_genes(adata_omics1, flavor="seurat_v3", n_top_genes=3000)
print("After identifying highly variable genes (RNA):", adata_omics1)

sc.pp.normalize_total(adata_omics1, target_sum=1e4)
print("After normalizing total (RNA):", adata_omics1)

sc.pp.log1p(adata_omics1)
print("After log1p transformation (RNA):", adata_omics1)

sc.pp.scale(adata_omics1)
print("After scaling (RNA):", adata_omics1)

adata_omics1_high =  adata_omics1[:, adata_omics1.var['highly_variable']]
print("Shape of highly variable genes (RNA):", adata_omics1_high.shape)

adata_omics1.obsm['feat'] = pca(adata_omics1_high, n_comps=adata_omics2.n_vars-1)
print("After PCA for RNA (adata_omics1.obsm['feat'] shape):", adata_omics1.obsm['feat'].shape)



# Protein
print("Protein pre processing started...")
print("before anything (protein)",adata_omics2)
adata_omics2 = clr_normalize_each_cell(adata_omics2)
print("After CLR normalization (Protein):", adata_omics2)

sc.pp.scale(adata_omics2)
print("After scaling (Protein):", adata_omics2)

adata_omics2.obsm['feat'] = pca(adata_omics2, n_comps=adata_omics2.n_vars-1)
print("After PCA for Protein (adata_omics2.obsm['feat'] shape):", adata_omics2.obsm['feat'].shape)

print(adata_omics1)

print()
print(adata_omics1.obsm['feat'].shape)

print(adata_omics2)
print()
print(adata_omics2.obsm['feat'].shape)

"""# Constructing neighbor graph
To preserve the physical proximity between spots and phenotypic proximity of spots which have the same cell types but are spatially non-adjacent to each other, we construct two neighbors graphs, i.e., spatial graph and feature graph. Spatial graph is constructed based on spatial information while feature graph is constructed based on expression profiles.


"""

from SpatialGlue.preprocess import construct_neighbor_graph
data = construct_neighbor_graph(adata_omics1, adata_omics2, datatype=data_type)

print(data)

print(data['adata_omics1'].uns['adj_spatial'])

"""# Training the model
The SpatialGlue model aims to learn an integrated latent representation by adaptively integrating expression profiles of different omics modalities in a spatially aware manner.

After model training, SpatialGlue returns ‘output’ file. The ‘output’ file include multiple output results. Let’s go through each of the results in more detail:

1. Latent Representations:

- ‘emb_latent_omics1’: latent representation for the first omics modality.

- ‘emb_latent_omics2’: latent representation for the second omics modality.

- ‘SpatialGlue’: joint representation learned by incorporating expression data and spatial location information.

The joint representation can be used for downstream analysis such as clustering, visualization, or identifying differentially expressed genes (DEGs).

2. Attention Weight Values:

- ‘alpha_omics1’: intra-modality attention weight for the first omics modality, explaining the contribution of each graph to each cluster.

- ‘alpha_omics2’: intra-modality attention weight for the second omics modality, explaining the contribution of each graph to each cluster.

- ‘alpha’: inter-modality attention weight explaining the contribution of each modality to each cluster.

These intra- and inter-modality attention weights provide interpretable insights into the importance of each neighborhood graph and modality to each cluster.
"""

import torch

# Define the device for model training
device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
print("device is,", device)

# define model
from SpatialGlue.SpatialGlue_pyG import Train_SpatialGlue
model = Train_SpatialGlue(data, datatype=data_type, device=device)

# train model
output = model.train()

print(output.keys())

adata = adata_omics1.copy()
adata.obsm['emb_latent_omics1'] = output['emb_latent_omics1'].copy()
adata.obsm['emb_latent_omics2'] = output['emb_latent_omics2'].copy()
adata.obsm['SpatialGlue'] = output['SpatialGlue'].copy()
adata.obsm['alpha'] = output['alpha']
adata.obsm['alpha_omics1'] = output['alpha_omics1']
adata.obsm['alpha_omics2'] = output['alpha_omics2']

print(adata)

"""# Cross-omics integrative analysis
After integration, we perform clustering analysis using the joint representation. Here we provid three optional kinds of tools for clustering, including mclust, leiden, and louvain. In our experiment, we find ‘mclust’ algorithm performs better than ‘leiden’ and ‘louvain’ on spatial data in most cases. Therefore, we recommend using ‘mclust’ algorithm for clustering.


"""

# we set 'mclust' as clustering tool by default. Users can also select 'leiden' and 'louvain'
from SpatialGlue.utils import clustering
tool = 'leiden' # mclust, leiden, and louvain
clustering(adata, key='SpatialGlue', add_key='SpatialGlue', n_clusters=5, method=tool, use_pca=True)

# flip tissue image
import numpy as np
adata.obsm['spatial'] = np.rot90(np.rot90(np.rot90(np.array(adata.obsm['spatial'])).T).T).T
adata.obsm['spatial'][:,1] = -1*adata.obsm['spatial'][:,1]

# visualization
import matplotlib.pyplot as plt
fig, ax_list = plt.subplots(1, 2, figsize=(7, 3))
sc.pp.neighbors(adata, use_rep='SpatialGlue', n_neighbors=10)
sc.tl.umap(adata)

sc.pl.umap(adata, color='SpatialGlue', ax=ax_list[0], title='SpatialGlue', s=20, show=False)
sc.pl.embedding(adata, basis='spatial', color='SpatialGlue', ax=ax_list[1], title='SpatialGlue', s=25, show=False)

plt.tight_layout(w_pad=0.3)
plt.show()

# annotation
adata.obs['SpatialGlue_number'] = adata.obs['SpatialGlue'].copy()

# 'MZMØ' represents marginal zone macrophage, 'MMMØ' represents marginal metallophilic macrophages, 'RpMØ' represents red pulp macrophage
adata.obs['SpatialGlue'].cat.rename_categories({1: 'MMMØ',
                                                   2: 'MZMØ',
                                                   3: 'B cell',
                                                   4: 'T cell',
                                                   5: 'RpMØ'
                                                   }, inplace=True)

# reorder
import pandas as pd
list_ = ['MZMØ','MMMØ','RpMØ','B cell', 'T cell']
adata.obs['SpatialGlue']  = pd.Categorical(adata.obs['SpatialGlue'],
                      categories=list_,
                      ordered=True)

# plotting with annotation
fig, ax_list = plt.subplots(1, 2, figsize=(6.5, 3))

sc.pl.umap(adata, color='SpatialGlue', ax=ax_list[0], title='SpatialGlue', s=20, show=False)
sc.pl.embedding(adata, basis='spatial', color='SpatialGlue', ax=ax_list[1], title='SpatialGlue', s=25, show=False)
ax_list[0].get_legend().remove()

plt.tight_layout(w_pad=0.3)
plt.show()

# plotting modality weight values.
import pandas as pd
import seaborn as sns
plt.rcParams['figure.figsize'] = (5,3)
df = pd.DataFrame(columns=['RNA', 'protein', 'label'])
df['RNA'], df['protein'] = adata.obsm['alpha'][:, 0], adata.obsm['alpha'][:, 1]
df['label'] = adata.obs['SpatialGlue'].values
df = df.set_index('label').stack().reset_index()
df.columns = ['label_SpatialGlue', 'Modality', 'Weight value']
ax = sns.violinplot(data=df, x='label_SpatialGlue', y='Weight value', hue="Modality",
                split=True, inner="quart", linewidth=1, show=False)
ax.set_title('RNA vs protein')
ax.set_xlabel('SpatialGlue label')
ax.legend(bbox_to_anchor=(1.4, 1.01), loc='upper right')

plt.tight_layout(w_pad=0.05)
#plt.show()