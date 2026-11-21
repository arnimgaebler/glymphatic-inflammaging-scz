import scanpy as sc
import pandas as pd
import numpy as np
import logging
import sys
import os
import copy

def add_pseudobulk_PH_fields_to_sample_table(sample_table):
  #PH fields
  sample_table['Species'] = 'Hs'
  sample_table['Protocol'] = 'scPseudoBulk'
  sample_table['Platform'] = 'RNA-Seq'
  sample_table['Status'] = 'Analyzed'
  cell_numbers = []
  for sample in sample_table['scOriginalSample']:
    cell_numbers.append(sum(sample_table[sample_table['scOriginalSample']==sample]['n_cells_in_pseudobulk']))
  sample_table['CellNumber'] = cell_numbers
  sample_table['Excluded'] = ['N']*len(sample_table.index)
  sample_table_columns = ['OriginalSample','Study','scOriginalCluster','scOriginalSample','scOriginalStudy','SampleID','Platform','CellNumber','Protocol','Species','Excluded','Status']
  for col in adata_pb.obs.columns:
    if col not in sample_table_columns:
      sample_table_columns.append(col)
  sample_table = sample_table[sample_table_columns]
  return sample_table

def add_all_metadata(sample_table):
  cohort_metadat = pd.read_csv('<data_dir>/Transcriptomics/HighResolution/public_not_reanalyzed_data/PsychAD/cohort_metadata.csv',index_col=0)
  cohort_metadat_dict = cohort_metadat.to_dict()
  for col in cohort_metadat_dict.keys():
    if col in sample_table.columns:
      print(col)
    else:
      sample_table[col] = [cohort_metadat_dict[col][x] for x in sample_table['anonymized_id']]
  return sample_table

celltype = 'subclass'
pb_output_dir = '<data_dir>/Transcriptomics/scPseudoBulk/'
min_pb_cells = 10
singlecell_study = 'PsychAD'
pb_study_name = f'PB_{celltype}_{singlecell_study}'
group_col = 'individualID'
col_id = 'subclass'
  
#Add needed pseudoubulk fields
adata_pb = sc.read_h5ad('<data_dir>/Transcriptomics/HighResolution/public_not_reanalyzed_data/PsychAD/pseudobulk_objects/subclass.h5ad')

#flter pseudobulks with less than min_cells_per_pseudobulk cells
logging.info(f'Number of pseudobulks before filtering on min_pb_cells = {min_pb_cells}: {len(adata_pb.obs)}')
adata_pb = adata_pb[adata_pb.obs['n_cells_in_pseudobulk']>=min_pb_cells]
logging.info(f'Number of pseudobulks after filtering on min_pb_cells = {min_pb_cells}: {len(adata_pb.obs)}')

sample_table = copy.deepcopy(adata_pb.obs)
sample_table = sample_table.loc[adata_pb.obs.index,:]

#add general PH fields to sample table
sample_table['Study'] = pb_study_name
sample_table['scOriginalSample'] = sample_table[group_col]
sample_table['scOriginalCluster'] = sample_table[col_id]
sample_table['scOriginalStudy'] = singlecell_study
sample_table['OriginalSample'] = ['_'.join(x) for x in zip(list(sample_table['Study']),list(sample_table['scOriginalSample']),list(sample_table['scOriginalCluster']))]
sample_table['SampleID'] = sample_table['OriginalSample']

#update adata_pb.obs with new sample names
adata_pb.obs.index = list(sample_table['OriginalSample'])

#add necessary PH fields to sample_table
sample_table = add_pseudobulk_PH_fields_to_sample_table(sample_table)

#add all metadata from metadata file
sample_table = add_all_metadata(sample_table)

#fix special characters in sample table columns
new_columns = []
for col in sample_table.columns:
  if '.' in col:
    col = col.replace('.','_')
  new_columns.append(col)

sample_table.columns = new_columns

logging.info(f'saving sample table...')
#save sample table with all samples
sample_table.to_excel(f'<data_dir>/shared/sampleTable.d/sampleTable_PseudoBulk_{pb_study_name}.xlsx',index=False)

#write count matrix to file for PH upload
logging.info(f'writing scPseudobulk count matrix to: {pb_output_dir}scPseudobulk_count_matrix_{pb_study_name}.csv')
out_fn = f'{pb_output_dir}scPseudobulk_count_matrix_{pb_study_name}.csv'
output = open(out_fn,'w')
output.write('\t'.join(['"'+x+'"' for x in adata_pb.obs.index])+'\n')
for i,gene in enumerate(adata_pb.var.index):
  output.write('"'+gene+'"'+'\t')
  output.write('\t'.join([str(int(x)) for x in adata_pb.X[:,i]])+'\n')

output.close()

#gzip file
if os.path.exists(f'{out_fn}.gz'):
  os.system(f'rm {out_fn}.gz')

os.system(f'gzip {out_fn}')
