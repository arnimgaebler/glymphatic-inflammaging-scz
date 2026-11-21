import scanpy as sc
import pandas as pd
import numpy as np
import logging
import sys
import os
import anndata as ad

logging.basicConfig(level=logging.INFO)

########## HELPER FUNCTIONS ##########
def make_pseudobulk_object(adata,col_id,group_col,use_raw=True,):
    """
    make_pseudobulk_object makes a psueudobulk adata file from input adata based on following params:

    :param adata: input adata object
    :param group_col: column in metadata to group cells by
    :param col_id: column in metadata to generate pseudobulks within each group
    :param use_raw: use adata.raw to extract counts (assumes counts are stored in raw), if set to False, uses adata.X
    :return: adata object containing psueudbbulks (summed count expression across cells belonging to each pseudobulk)
             with new field in adata.obs (n_cells = # cells in each pseudobulk), pseudobulk ids are updated as: '__'.join([group,col_id_subset])
    :Ex. if group_col is individual_id and col_id is Microglia_subcluster, will generate an adata object
         with each 'pseudobulk cell' containing summed counts for all cells in each Microglia_subcluster across
         all individuals in the sample.
    :Note: if n_cells field is already present in adata.obs, then the script assumes that the passed in adata object is already at the 
         pseudobulk level and will merge pseudobulks together based on group_col and col_id
    """ 
    psuedobulk_counts = []
    orig_columns = adata.obs.columns
    pseudobulk_obs_idx = []
    list_tmp = []
    n_cells = []
    adata_obs_columns = list(adata.obs.columns)
    logging.info(f'Generating summed counts across each group in {group_col} for each entry in col_id {col_id}')
    for group in set(adata.obs[group_col]):
        adata_group_sub = adata[adata.obs[adata.obs[group_col]==group].index,:]
        for subset_col in set(adata_group_sub.obs[col_id]):
            adata_sub = adata_group_sub[adata_group_sub.obs[adata_group_sub.obs[col_id]==subset_col].index,:]
            if use_raw:
                summed_counts = np.sum(adata_sub.raw.X,axis=0)
            else:
                summed_counts = np.sum(adata_sub.X,axis=0)
            psuedobulk_counts.append(summed_counts)
            #Note: Here, we assume that if n_cells in adata.obs, then passed in adata object is already at pseudoublk level
            if 'n_cells_in_pseudobulk' in adata_obs_columns:
                n_cells.append(sum(adata_sub.obs['n_cells_in_pseudobulk']))
            else:
                n_cells.append(len(adata_sub.obs))
            list_tmp.append(adata_sub.obs.iloc[0])
            pseudobulk_obs_idx.append('__'.join([subset_col,group]))
    pseudobulk_obs = pd.DataFrame(list_tmp, columns=orig_columns)
    pseudobulk_obs['n_cells_in_pseudobulk'] = n_cells
    pseudobulk_obs.index = pseudobulk_obs_idx
    logging.info('Concatenating summed counts and generating pseudobulk adata object')
    #make adata object from concatenated pseudobulks
    psuedobulk_counts = np.vstack(psuedobulk_counts)
    adata_pb = ad.AnnData(psuedobulk_counts)
    adata_pb.obs = pseudobulk_obs
    adata_pb.var = adata_sub.var
    adata_pb = adata_pb[sorted(adata_pb.obs.index),:]
    return adata_pb

def save_adata(adata, out_file, out_meta):
    adata.write_h5ad(out_file)
    adata.obs.to_csv(out_meta)

celltype = 'subclass'
dir_ = '<data_dir>/Transcriptomics/HighResolution/public_not_reanalyzed_data/PsychAD/'
adata = sc.read_h5ad(f'{dir_}merged_final_clean.h5ad')
#update X to layers - counts
adata.X = adata.layers['counts']

donor_map = pd.read_csv(f'{dir_}/de-identify_AllDonors_simple.csv',index_col=0)
donor_map_dict = {}
for anonymized_id,individualID in zip(list(donor_map.index),donor_map['individualID']):
  donor_map_dict[individualID] = anonymized_id

adata.obs['individualID'] = list(adata.obs['SubID_export_synapse'])
adata.obs['anonymized_id'] = [donor_map_dict[x] for x in adata.obs['individualID']]

#Make pseudobulks on individualID_and_tissue (group_col) level across each cell type (col_id)
col_id = 'subclass'
group_col = 'individualID'
adata.obs[col_id] = [x.replace('-','_').replace(' ','_') for x in adata.obs[col_id]] ## NOTE: no special characters in col_id! Otherwise there will be issues with PH upload.

#updating Adaptvie subclass
subclass_new = []
for subclass,subtype in zip(list(adata.obs['subclass']),list(adata.obs['subtype'])):
  if subclass == 'Adaptive':
    subclass_new.append(subtype)
  else:
    subclass_new.append(subclass)

adata.obs['subclass'] = subclass_new
logging.info(f'Making pseudobulks on {group_col} and {col_id} level')
adata_pb = make_pseudobulk_object(adata,col_id,group_col,use_raw=False,)

del adata_pb.obs['n_genes']
del adata_pb.obs['n_counts']
adata_pb.obs['subtype'] = list(adata_pb.obs['subclass'])

save_adata(adata_pb, f'{dir_}pseudobulk_objects/{celltype}.h5ad', f'{dir_}pseudobulk_objects/{celltype}.obs.csv')
