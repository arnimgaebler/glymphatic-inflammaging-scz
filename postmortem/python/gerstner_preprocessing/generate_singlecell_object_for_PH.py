import scanpy as sc
import pandas as pd
import numpy as np
import logging
import sys
import os
import anndata as ad
import matplotlib.pyplot as plt
import copy
import scanpy.external as sce
import seaborn as sns
from pathlib import Path
from scipy.sparse import csc_matrix

logging.basicConfig(level=logging.INFO)

study = 'Gerstner_public_counts'

dir_ = '<data_dir>/Transcriptomics/HighResolution/public_not_reanalyzed_data/Gerstner_2025_PMID40053590/'
out_dir = f'{dir_}singlecell_objects/all_cells/'
plots_dir = f'{out_dir}plots/'

if not os.path.isdir(plots_dir):
    path = Path(plots_dir)
    path.mkdir(parents=True)

logging.info(f'Reading in h5ad.')
adata = sc.read_h5ad(f'{dir_}GSE254569_adata_RNA.h5ad')

logging.info(f'Updating counts layers.')
del adata.layers['sct_corrected']
adata.X = copy.deepcopy(adata.layers['counts'])
adata.layers['raw_counts'] = copy.deepcopy(adata.layers['counts'])
adata.layers['raw_counts'] = csc_matrix(adata.layers['raw_counts']) # csc_matrix(adata.layers['raw_counts'].toarray())
del adata.layers['counts']

logging.info(f'Normalizing data.')
#normalize adata
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
adata.X = csc_matrix(adata.X)

##Sanity check
print('Max counts in adata.X')
print(np.max(adata.X))
print(np.shape(adata.X))

print('Max counts in adata.layers counts')
print(np.max(adata.layers['raw_counts']))
print(np.shape(adata.layers['raw_counts']))

#update var
logging.info(f'Updating adata.var for PH compatibility.')
adata.var['ensembl_id'] = list(adata.var['gene_ids'])
del adata.var['gene_ids']
adata.var['gene_id'] = list(adata.var.index)
adata.var['gene_symbol'] = list(adata.var.index)

#add back all metadata
logging.info(f'Updating adata.var for PH compatibility.')
meta_obs_full = pd.read_csv(f'{out_dir}/meta_obs.csv',index_col=0)
adata.obs = meta_obs_full.loc[adata.obs.index,:]

#required fields for PH: SampleID, Platform, Protocol and Species (Study ad Barcode also apparently required but works without)
logging.info(f'Adding PH fields and converting to categories.')
adata.obs['Barcode'] = list(adata.obs.index)
adata.obs['Platform'] = 'scRNA-Seq'
adata.obs['Protocol'] = '10xgenomics'
adata.obs['Species'] = 'Hs'
adata.obs['SampleID'] = [study+'_'+y for y in list(adata.obs['Donor'])]
adata.obs['Study'] = study

#####################################################
#add in subumaps
logging.info(f'Reading in adata_sub and adding sub umaps -- no doublets.')
adata_sub = sc.read_h5ad(f'{out_dir}adata.no_doublets.h5ad',backed='r')
#extract umap and barcodes into a dictionary
umap_coord_dict = {}
for idx,bc in enumerate(adata_sub.obs.index):
    umap_coord_dict[bc] = list(adata_sub.obsm['X_umap'][idx,:])

#add umap into adata
umap_coords = []
for bc in adata.obs.index:
    if bc in umap_coord_dict:
        umap_coords.append(umap_coord_dict[bc])
    else:
        umap_coords.append([np.nan,np.nan])

#convert to numpy array
adata.obsm['X_umap_no_doublets'] = np.asarray(umap_coords,dtype='float32')

#####################################################
#add in subumaps
logging.info(f'Reading in adata_sub and adding sub umaps -- microglia.')
adata_sub = sc.read_h5ad(f'{dir_}singlecell_objects/microglia_dimreduc/lib_batch_batch_corr/filter_v1/adata.h5ad',backed='r')
#extract umap and barcodes into a dictionary
umap_coord_dict = {}
for idx,bc in enumerate(adata_sub.obs.index):
    umap_coord_dict[bc] = list(adata_sub.obsm['X_umap'][idx,:])

#add umap into adata
umap_coords = []
for bc in adata.obs.index:
    if bc in umap_coord_dict:
        umap_coords.append(umap_coord_dict[bc])
    else:
        umap_coords.append([np.nan,np.nan])

#convert to numpy array
adata.obsm['X_umap_microglia'] = np.asarray(umap_coords,dtype='float32')

#####################################################
#add in subumaps
logging.info(f'Reading in adata_sub and adding sub umaps -- astrocytes.')
adata_sub = sc.read_h5ad(f'{dir_}singlecell_objects/astrocytes_dimreduc/lib_batch_batch_corr/filter_v1/adata.h5ad',backed='r')
#extract umap and barcodes into a dictionary
umap_coord_dict = {}
for idx,bc in enumerate(adata_sub.obs.index):
    umap_coord_dict[bc] = list(adata_sub.obsm['X_umap'][idx,:])

#add umap into adata
umap_coords = []
for bc in adata.obs.index:
    if bc in umap_coord_dict:
        umap_coords.append(umap_coord_dict[bc])
    else:
        umap_coords.append([np.nan,np.nan])

#convert to numpy array
adata.obsm['X_umap_astrocytes'] = np.asarray(umap_coords,dtype='float32')

#####################################################
#add in subumaps
logging.info(f'Reading in adata_sub and adding sub umaps -- oligos.')
adata_sub = sc.read_h5ad(f'{dir_}singlecell_objects/oligos_dimreduc/lib_batch_batch_corr/filter_v1/adata.h5ad',backed='r')
#extract umap and barcodes into a dictionary
umap_coord_dict = {}
for idx,bc in enumerate(adata_sub.obs.index):
    umap_coord_dict[bc] = list(adata_sub.obsm['X_umap'][idx,:])

#add umap into adata
umap_coords = []
for bc in adata.obs.index:
    if bc in umap_coord_dict:
        umap_coords.append(umap_coord_dict[bc])
    else:
        umap_coords.append([np.nan,np.nan])

#convert to numpy array
adata.obsm['X_umap_oligos'] = np.asarray(umap_coords,dtype='float32')

#####################################################
#add in subumaps
logging.info(f'Reading in adata_sub and adding sub umaps -- exc neurons.')
adata_sub = sc.read_h5ad(f'{dir_}singlecell_objects/excitatory_neurons_dimreduc/lib_batch_batch_corr/filter_v1/adata.h5ad',backed='r')
#extract umap and barcodes into a dictionary
umap_coord_dict = {}
for idx,bc in enumerate(adata_sub.obs.index):
    umap_coord_dict[bc] = list(adata_sub.obsm['X_umap'][idx,:])

#add umap into adata
umap_coords = []
for bc in adata.obs.index:
    if bc in umap_coord_dict:
        umap_coords.append(umap_coord_dict[bc])
    else:
        umap_coords.append([np.nan,np.nan])

#convert to numpy array
adata.obsm['X_umap_exc_neurons'] = np.asarray(umap_coords,dtype='float32')


#####################################################
#add in subumaps
logging.info(f'Reading in adata_sub and adding sub umaps -- inh neurons.')
adata_sub = sc.read_h5ad(f'{dir_}singlecell_objects/inhibitory_neurons_dimreduc/lib_batch_batch_corr/filter_v1/adata.h5ad',backed='r')
#extract umap and barcodes into a dictionary
umap_coord_dict = {}
for idx,bc in enumerate(adata_sub.obs.index):
    umap_coord_dict[bc] = list(adata_sub.obsm['X_umap'][idx,:])

#add umap into adata
umap_coords = []
for bc in adata.obs.index:
    if bc in umap_coord_dict:
        umap_coords.append(umap_coord_dict[bc])
    else:
        umap_coords.append([np.nan,np.nan])

#convert to numpy array
adata.obsm['X_umap_inh_neurons'] = np.asarray(umap_coords,dtype='float32')


#####################################################
#add in subumaps
logging.info(f'Reading in adata_sub and adding sub umaps -- others.')
adata_sub = sc.read_h5ad(f'{dir_}singlecell_objects/endo_dimreduc/lib_batch_batch_corr/filter_v1/adata.h5ad',backed='r')
#extract umap and barcodes into a dictionary
umap_coord_dict = {}
for idx,bc in enumerate(adata_sub.obs.index):
    umap_coord_dict[bc] = list(adata_sub.obsm['X_umap'][idx,:])

#add umap into adata
umap_coords = []
for bc in adata.obs.index:
    if bc in umap_coord_dict:
        umap_coords.append(umap_coord_dict[bc])
    else:
        umap_coords.append([np.nan,np.nan])

#convert to numpy array
adata.obsm['X_umap_other_cells'] = np.asarray(umap_coords,dtype='float32')

#cleanup
del adata.uns

#convert objects to categories
for obs in adata.obs.columns:
    if adata.obs[obs].dtype == 'object':
        adata.obs[obs] = adata.obs[obs].astype('category')

for obs in ['lib_batch','leiden_r1','leiden_r0.8','leiden_r0.5','Disease_Status']:
    if obs in adata.obs.columns:
        adata.obs[obs] = adata.obs[obs].astype('category')

#save adata
logging.info(f'Saving adata.')
adata.write_h5ad(f'<data_dir>/shared/expr/sc-browser/{study}.h5ad')

#make sample table for PH GZ
logging.info(f'Making sample table.')
columns_to_filter = ['n_genes_by_counts','log1p_n_genes_by_counts','total_counts','log1p_total_counts','pct_counts_in_top_50_genes','pct_counts_in_top_100_genes','pct_counts_in_top_200_genes','pct_counts_in_top_500_genes',
                     'total_counts_mito','log1p_total_counts_mito','pct_counts_mito','n_counts','n_genes','dd_doublet','dd_score','leiden_r1','leiden_r0.8','leiden_r0.5','celltype_r1','celltype_r0.8',
                     'celltypes_final','major_celltypes','class','subclass','subtype','cluster','Barcode']
meta_df = copy.deepcopy(adata.obs)
columns_subset = [x for x in list(meta_df.columns) if x not in columns_to_filter]
meta_df = meta_df[columns_subset]
meta_df = meta_df[~meta_df.duplicated()]
meta_df.index = [int(x) for x in np.linspace(0,len(meta_df.index)-1,len(meta_df.index))]
meta_df['Paired'] = 'Y'
meta_df['SeqFile'] = [f'{x}.fastq:{x}.fastq' for x in meta_df['SampleID']]
meta_df['UMILen'] = 12
meta_df['BarcodeLen'] = 16
meta_df['Status'] = 'Analyzed'
meta_df['CellNumber'] = 'CR'
meta_df['Excluded'] = 'N'
meta_df['normalizationMethod'] = 'log'

meta_df.to_excel(f'<data_dir>/shared/sampleTable.d/{study}.xlsx',index=False)