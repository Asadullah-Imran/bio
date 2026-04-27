import scanpy as sc

# Replace with the path to your .h5ad file
file_path = "Data_SpatialGlue/Dataset1_Mouse_Spleen1/adata_RNA.h5ad"

# Read the .h5ad file
adata = sc.read_h5ad(file_path)

# Display the AnnData object
print(adata)



# sc.pp.normalize_total(adata)
# sc.pp.log1p(adata)
# sc.pp.highly_variable_genes(adata)
# sc.pp.neighbors(adata, n_neighbors=10)