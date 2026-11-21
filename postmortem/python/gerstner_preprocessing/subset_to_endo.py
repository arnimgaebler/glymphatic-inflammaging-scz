import scanpy as sc
import pandas as pd
import numpy as np
import logging
import sys
import os
import anndata as ad

logging.basicConfig(level=logging.INFO)

dir_ = '<data_dir>/Transcriptomics/HighResolution/public_not_reanalyzed_data/Gerstner_2025_PMID40053590/'
out_dir = f'{dir_}singlecell_objects/'

logging.info(f'Reading in h5ad.')
adata = sc.read_h5ad(f'{dir_}GSE254569_adata_RNA.h5ad')
adata.X = adata.layers['counts']

logging.info(f'Subsetting to celltype.')
adata = adata[adata.obs[adata.obs.major_celltypes.isin(['Endothelial'])].index,:]

logging.info(f'Writing h5ad.')
adata.write_h5ad(f'{out_dir}endothelial.h5ad')
adata.obs.to_csv(f'{out_dir}endothelial.obs.csv')
