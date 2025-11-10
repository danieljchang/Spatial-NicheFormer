import scanpy as sc
import squidpy as sq
from pathlib import Path
import matplotlib.pyplot as plt
import warnings

warnings.filterwarnings('ignore')
data_dir = Path('./data/151507/')


adata = sc.read_visium(
    data_dir,
    count_file='151507_filtered_feature_bc_matrix.h5'
)

adata.var_names_make_unique()

print(adata)


adata.var['mt'] = adata.var_names.str.startswith('MT-')
sc.pp.calculate_qc_metrics(adata, qc_vars=['mt'], percent_top=None, log1p=False, inplace=True)
print("QC metrics calculated.")

# 2b. Basic filtering
min_genes_per_spot = 200
min_cells_per_gene = 3  # (here 'cells' means 'spots')

print(f"Filtering spots with < {min_genes_per_spot} genes.")
print(f"Filtering genes expressed in < {min_cells_per_gene} spots.")
sc.pp.filter_cells(adata, min_genes=min_genes_per_spot)
sc.pp.filter_genes(adata, min_cells=min_cells_per_gene)
print("Filtering complete.")

# 2c. Normalization and Log-transform
print("Normalizing and log-transforming data...")
sc.pp.normalize_total(adata, target_sum=1e4, inplace=True)
sc.pp.log1p(adata)

# 2d. Identify Highly Variable Genes (HVGs)
print("Identifying highly variable genes...")
sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)

print("\nPreprocessing complete.")
print("Processed AnnData object:")
print(adata)

# --- 3. Visualization ---
print("\nGenerating and saving visualizations...")

# Set plot settings
plt.rcParams['figure.figsize'] = (6, 6)

# 3a. Plot QC metrics spatially
sc.pl.spatial(
    adata,
    color=['total_counts', 'n_genes_by_counts'],
    spot_size=1.6,
    save='_qc_spatial.png'
)
print("Saved 'spatial_qc_spatial.png'")

# 3b. Plot mitochondrial percentage
# High MT% can indicate stressed or damaged cells.
sc.pl.spatial(
    adata,
    color='pct_counts_mt',
    spot_size=1.6,
    save='_mt_spatial.png'
)
print("Saved 'spatial_mt_spatial.png'")

# 3c. Plot Highly Variable Genes
sc.pl.highly_variable_genes(adata, save='_hvg.png')
print("Saved 'show_hvg.png'")


# --- 4. Save Processed Data ---
processed_file = 'processed_adata.h5ad'
adata.write_h5ad(processed_file)
print(f"All done! Processed data saved to '{processed_file}'")