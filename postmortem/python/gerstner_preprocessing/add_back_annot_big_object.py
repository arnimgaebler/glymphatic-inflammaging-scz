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

logging.basicConfig(level=logging.INFO)

def dim_reduction(adata,n_neighbors=15,n_pcs=30):
    logging.info(f'Performing dim reduction...')
    sc.tl.pca(adata, svd_solver='arpack')
    sc.pp.neighbors(adata, n_neighbors=n_neighbors, n_pcs=n_pcs)
    sc.tl.umap(adata)
    return adata

def dim_reduction_haromany(adata,batch,n_neighbors=15,n_pcs=30):
    logging.info(f'Performing dim reduction using harmony...')
    sc.tl.pca(adata, svd_solver='arpack')
    sce.pp.harmony_integrate(adata, batch)
    sc.pp.neighbors(adata, n_neighbors=n_neighbors, n_pcs=n_pcs,use_rep='X_pca_harmony')
    sc.tl.umap(adata)
    return adata

def prepare_for_dim_reduc(adata,n_top_genes=5000,normalize=True,update_raw=True,subset_hvg=False):
    logging.info(f'Preparing for dim reduction...')
    if update_raw:
        adata_raw = copy.deepcopy(adata)
        adata.raw = adata_raw
    if normalize:
        sc.pp.normalize_total(adata, target_sum=1e4)
        sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata,n_top_genes=n_top_genes)
    if subset_hvg:
        adata = adata[:, adata.var["highly_variable"]]
    return adata

def save_adata(adata, out_file, out_meta):
    adata.write_h5ad(out_file)
    adata.obs.to_csv(out_meta)

def make_plots(adata,cluster_annot,plots_dir):
    #plot QC metrics
    fig = plt.figure(figsize=(14,24))
    qc_vals = ['nCount_RNA_log10','nFeature_RNA_log10','percent.mt_log10','percent.mt']
    for i in range(len(qc_vals)):
        ax = plt.subplot(len(qc_vals),1,i+1)
        sc.pl.violin(adata,groupby=cluster_annot,keys=[qc_vals[i]],rotation=90,cmap='Spectral',ax=ax)
    plt.savefig(f'{plots_dir}/qc_values_violin_by_cluster.png',dpi=300,bbox_inches='tight')
    #plot other QC metrics
    fig = plt.figure(figsize=(10,18))
    for i in range(len(qc_vals)):
        ax = plt.subplot(len(qc_vals),1,i+1)
        sc.pl.violin(adata,groupby='Study',keys=[qc_vals[i]],rotation=90,cmap='Spectral',ax=ax)
    plt.savefig(f'{plots_dir}/qc_values_violin_by_study.png',dpi=300,bbox_inches='tight')
    fig = make_composition_bar_plot(adata,cluster_annot,colormap='Spectral')
    plt.savefig(f'{plots_dir}/cluster_comp_by_study.png',dpi=300,bbox_inches='tight')

def make_composition_bar_plot(adata,cluster_annot,group_var='Study',colormap='Spectral'):
    cell_meta_dat = adata.obs
    studies = sorted(set(adata.obs[group_var]))
    colors=sns.color_palette(colormap,n_colors=len(studies))
    color_dict={}
    for j,study in enumerate(studies):
        color_dict[study]=colors[j]
    n_clusters = len(set(cell_meta_dat[cluster_annot]))
    fig = plt.figure(figsize=(max([n_clusters/2,4]),6))
    ax = plt.subplot(111)
    clusters = []
    try:
        for idx,clust in enumerate([str(x) for x in sorted([int(x) for x in set(cell_meta_dat[cluster_annot])])]):
            cell_metadat_clust = cell_meta_dat[cell_meta_dat[cluster_annot] == clust][group_var].value_counts()
            n_cells_clust = sum(cell_metadat_clust)
            bottom = 0
            for study in studies:
                plt.bar(idx,cell_metadat_clust[study]/n_cells_clust,color=color_dict[study],bottom=bottom,edgecolor=None,width=1)
                bottom+=cell_metadat_clust[study]/n_cells_clust
            clusters.append(clust)
    except:
        for idx,clust in enumerate(sorted(set(cell_meta_dat[cluster_annot]))):
            cell_metadat_clust = cell_meta_dat[cell_meta_dat[cluster_annot] == clust][group_var].value_counts()
            n_cells_clust = sum(cell_metadat_clust)
            bottom = 0
            for study in studies:
                plt.bar(idx,cell_metadat_clust[study]/n_cells_clust,color=color_dict[study],bottom=bottom,edgecolor=None,width=1)
                bottom+=cell_metadat_clust[study]/n_cells_clust
            clusters.append(clust)
    ax.spines[['right', 'top']].set_visible(False)
    plt.xlim(-0.5,idx+0.5)
    plt.ylim(0,1)
    plt.xticks(range(len(clusters)),clusters,rotation=90)
    #make legend
    for study in studies[::-1]:
        plt.bar(-10,0,color=color_dict[study],label=study)
    # Shrink current axis by 20%
    box = ax.get_position()
    ax.set_position([box.x0, box.y0, box.width * 0.8, box.height])
    # Put a legend to the right of the current axis
    ax.legend(loc='center left', bbox_to_anchor=(1, 0.5),frameon=False,title=group_var,title_fontsize=12)
    plt.xlabel(f'Cluster {cluster_annot}',fontsize=14)
    plt.ylabel('% Cells',fontsize=14)
    plt.title('Cluster Composition by '+group_var,fontsize=14)
    return fig

dir_ = '<data_dir>/Transcriptomics/HighResolution/public_not_reanalyzed_data/Gerstner_2025_PMID40053590/'
out_dir = f'{dir_}singlecell_objects/all_cells/'
plots_dir = f'{out_dir}plots/'

if not os.path.isdir(plots_dir):
    path = Path(plots_dir)
    path.mkdir(parents=True)

logging.info(f'Reading in h5ad.')
adata = sc.read_h5ad(f'{dir_}GSE254569_adata_RNA.h5ad')
adata.X = adata.layers['counts']

# add all info from celltype annotations
annots_to_add = ['class','subclass','subtype','cluster']

base_dir = '<data_dir>/Transcriptomics/HighResolution/public_not_reanalyzed_data/Gerstner_2025_PMID40053590/singlecell_objects/'

# order: 
ct_order = ['astrocytes','microglia','oligos','endo','inhibitory_neurons','excitatory_neurons']
annot_dict = {}
for class_iter in annots_to_add:
    annot_dict[class_iter] = {}

for ct in ct_order:
    logging.info(f'Reading in meta data for {ct}.')
    meta_data_full_fn = f'{base_dir}{ct}_dimreduc/lib_batch_batch_corr/meta_obs.csv'
    meta_data_filtered_fn = f'{base_dir}{ct}_dimreduc/lib_batch_batch_corr/filter_v1/meta_obs.csv'
    meta_data_full = pd.read_csv(meta_data_full_fn,index_col=0)
    meta_data_filtered = pd.read_csv(meta_data_filtered_fn,index_col=0)
    full_cells = set(meta_data_full.index)
    filtered_cells = set(meta_data_filtered.index)
    doublet_cells = list(full_cells-filtered_cells)
    for annot in annots_to_add:
        for cell_id,value in zip(meta_data_filtered.index,meta_data_filtered[annot]):
            annot_dict[annot][cell_id] = value
    for cell_id in doublet_cells:
        for annot in annots_to_add:
            annot_dict[annot][cell_id] = 'doublets'
    if ct == 'excitatory_neurons':
        meta_data_filtered_fn = f'{base_dir}{ct}_dimreduc/lib_batch_batch_corr/filter_v1/subset_reculster/meta_obs.csv'
        meta_data_filtered = pd.read_csv(meta_data_filtered_fn,index_col=0)
        for annot in annots_to_add:
            for cell_id,value in zip(meta_data_filtered.index,meta_data_filtered[annot]):
                annot_dict[annot][cell_id] = value

for annot in annots_to_add:
    adata.obs[annot] = [annot_dict[annot][x] for x in adata.obs.index]

fig = sc.pl.umap(adata,color=['Donor','Age','AgeBin','Sex','Classification','lib_batch','major_celltypes','celltypes_final','class','subclass','subtype','cluster'],sort_order=False,palette='nipy_spectral_r',use_raw=False,cmap='viridis',ncols=1,return_fig=True)
plt.savefig(f'{plots_dir}/umap.png',dpi=100,bbox_inches='tight')

logging.info(f'Normalizing data.')
#normalize adata
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

#save_adata
save_adata(adata, f'{out_dir}adata.h5ad', f'{out_dir}meta_obs.csv')

#subset to non-doublets
logging.info(f'Filtering non-doublets.')
adata = adata[list(adata.obs.index[adata.obs['class'] != 'doublets']),:]

logging.info(f'Subclustering.')

#prepare for dim-reduction
adata = prepare_for_dim_reduc(adata,n_top_genes=5000,normalize=False,subset_hvg=False,update_raw=False)
x = adata.X
sc.pp.scale(adata, max_value=10)

#dim reduc and clustering
adata.obs['batch_sex'] = [str(x)+'_'+str(y) for x,y in zip(adata.obs['lib_batch'],adata.obs['Sex'])]
adata = dim_reduction_haromany(adata,'batch_sex',n_neighbors=15,n_pcs=30)

#update expression with x
adata.X = x

print('Max counts in adata.X')
print(np.max(adata.X))
print(np.shape(adata.X))

print('Max counts in adata.layers counts')
print(np.max(adata.layers['counts']))
print(np.shape(adata.layers['counts']))

fig = sc.pl.umap(adata,color=['Donor','Age','AgeBin','Sex','Classification','lib_batch','major_celltypes','celltypes_final','class','subclass','subtype','cluster'],sort_order=False,palette='nipy_spectral_r',use_raw=False,cmap='viridis',ncols=1,return_fig=True)
plt.savefig(f'{plots_dir}/umap_no_doublets.png',dpi=100,bbox_inches='tight')

#save_adata
save_adata(adata, f'{out_dir}adata.no_doublets.h5ad', f'{out_dir}meta_obs.no_doublets.csv')
