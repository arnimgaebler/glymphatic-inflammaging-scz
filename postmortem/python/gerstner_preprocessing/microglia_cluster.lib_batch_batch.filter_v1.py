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

#specify output dirs
out_dir = f'<data_dir>/Transcriptomics/HighResolution/public_not_reanalyzed_data/Gerstner_2025_PMID40053590/singlecell_objects/microglia_dimreduc/lib_batch_batch_corr/filter_v1/'
plots_dir = f'{out_dir}/plots/'

if not os.path.isdir(plots_dir):
  path = Path(plots_dir)
  path.mkdir(parents=True)

logging.info(f'Reading raw counts adata.')

#load adata raw counts
adata = sc.read_h5ad('<data_dir>/Transcriptomics/HighResolution/public_not_reanalyzed_data/Gerstner_2025_PMID40053590/singlecell_objects/microglia_dimreduc/lib_batch_batch_corr/adata.h5ad')

'''
logging.info(f'Normalizing adata.')
#normalize adata
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
'''

#remove clusters 13, 9, 11, 10 -- doublets
doublet_clusters = ['13','9','10','11']
doublet_annot = []
for x in adata.obs['leiden_1.2']:
    if x in doublet_clusters:
        doublet_annot.append('Yes')
    else:
        doublet_annot.append('No')

adata.obs['doublet'] = doublet_annot
fig = sc.pl.umap(adata,color=['doublet'],sort_order=False,palette='nipy_spectral_r',use_raw=False,cmap='viridis',ncols=1,return_fig=True)
plt.savefig(f'{plots_dir}/umap.doublets.png',dpi=100,bbox_inches='tight')

adata = adata[list(adata.obs.index[~adata.obs['leiden_1.2'].isin(doublet_clusters)]),:]

##############################################

logging.info(f'Subclustering.')

#prepare for dim-reduction
adata = prepare_for_dim_reduc(adata,n_top_genes=5000,normalize=False,subset_hvg=False,update_raw=False)
x = adata.X
sc.pp.scale(adata, max_value=10)

#dim reduc and clustering
adata.obs['batch_sex'] = [str(x)+'_'+str(y) for x,y in zip(adata.obs['lib_batch'],adata.obs['Sex'])]
adata = dim_reduction_haromany(adata,'batch_sex',n_neighbors=15,n_pcs=30)
sc.tl.leiden(adata,resolution=1.0)
adata.obs['leiden_1'] = list(adata.obs['leiden'])

#dim reduc and clustering
logging.info(f'Clustering with resolution 1.2')
sc.tl.leiden(adata,resolution=1.2)
adata.obs['leiden_1.2'] = list(adata.obs['leiden'])

#dim reduc and clustering
logging.info(f'Clustering with resolution 0.8')
sc.tl.leiden(adata,resolution=0.8)
adata.obs['leiden_0.8'] = list(adata.obs['leiden'])

#dim reduc and clustering
logging.info(f'Clustering with resolution 0.6')
sc.tl.leiden(adata,resolution=0.6)
adata.obs['leiden_0.6'] = list(adata.obs['leiden'])

del adata.obs['leiden']

#update expression with x
adata.X = x

fig = sc.pl.umap(adata,color=['Donor','Age','AgeBin','Sex','Classification','lib_batch','leiden_0.6','leiden_0.8','leiden_1','leiden_1.2'],sort_order=False,palette='nipy_spectral_r',use_raw=False,cmap='viridis',ncols=1,return_fig=True)
plt.savefig(f'{plots_dir}/umap.png',dpi=100,bbox_inches='tight')

#define general markers
marker_dict = {"Endo":['CLDN5','ELOVL7','FLT1','VWF'],
               "Pericyte":['SLC19A1','SLC6A12','PDGFRB','GRM8'],
               "SMC":['ACTA2','TAGLN','CNN1'],
               "VLMC":["COL1A1","LUM","OGN"],
               "Fibrob":['BICC1','ABCA9','FBLN1','CEMIP','ABCA10','ABCA6'],
               "B Cells":['CD19','MS4A1'], 
               "CD8+ T Cells":['CD8A','CD3E','CD3G','THEMIS','CD2'],
               "NK Cells":['CD247','SKAP1','PRF1','NKG7','GNLY','KLRD1'],
               'Micro':['CX3CR1','P2RY12','C1QA','C1QB','C1QC','PTPRC','ITGAM'],
               'Macrophage':['F13A1','MRC1','CD163','RBM47','STAB1','FMN1'],
               "Monocyte":['LYN','CTSS','IRAK3','LCP1'],
               "Oligos":['PDGFRA','OLIG1','OLIG2','MBP','MOBP','PLP1'],
               "Astros":['AQP4','AQP1','GFAP','SLC1A2'],
               "CPEC":['TTR','HTR2C'],
               "Epend":['RARRES2','CCDC153','TMEM212'],
               "Neurons":['RBFOX1','RBFOX3','GRIA2','GRIA3','SNAP25','SLC17A7','SLC17A6','TBR1','GAD1','GAD2','SST','VIP','PVALB','RELN']}

counter = 0
var_group_positions = []
var_group_labels = []
markers = []
for ct in marker_dict.keys():
    overlapping_genes = [x for x in marker_dict[ct] if x in adata.var.index]
    markers.extend(overlapping_genes)
    if len(overlapping_genes) > 0:
        var_group_positions.append((counter,counter+len(overlapping_genes)-1))
        counter = counter + len(overlapping_genes)
        var_group_labels.append(ct)

#var_group_positions = [(x,y-1) for (x,y) in var_group_positions]

adata.obs['leiden_1.2'] = adata.obs['leiden_1.2'].astype('str')
adata.obs['leiden_1.2'] = adata.obs['leiden_1.2'].astype('category')
sc.tl.dendrogram(adata,groupby='leiden_1.2')
fig = sc.pl.dotplot(adata,markers,var_group_labels=var_group_labels,var_group_positions=var_group_positions,groupby='leiden_1.2',use_raw=False,cmap='bwr',return_fig=True,dendrogram=True,standard_scale='var')
fig.savefig(f'{plots_dir}/dot_plot_general_genes.all_genes.png',dpi=300,bbox_inches='tight')

fig = sc.pl.umap(adata,color=markers,sort_order=False,palette='nipy_spectral_r',use_raw=False,cmap='Reds',ncols=6,return_fig=True)
plt.savefig(f'{plots_dir}/genes.all_cells.umap.png')

markers_micro = ['P2RY12','ITGAX','ITGAM','PTPRG','LPL','DPYD','MYO1E','TMEM163','HAMP','CXCR4','IL1B','CH25H','IFI44L','ISG15','FTL','FTH1','HSPH1','BAG3','DNAJB1','MKI67','TOP2A']
markers_micro = [x for x in markers_micro if x in adata.var.index]
fig = sc.pl.umap(adata,color=markers_micro,sort_order=False,palette='nipy_spectral_r',use_raw=False,cmap='Reds',ncols=6,return_fig=True)
plt.savefig(f'{plots_dir}/genes.microglia.umap.png')

sc.tl.dendrogram(adata,groupby='leiden_1.2')
fig = sc.pl.dotplot(adata,markers_micro,groupby='leiden_1.2',use_raw=False,cmap='bwr',return_fig=True,dendrogram=True,standard_scale='var')
fig.savefig(f'{plots_dir}/dot_plot_general_genes.microglia_genes.png',dpi=300,bbox_inches='tight')

#QC Plots
fig = plt.figure(figsize=(12,16),dpi=300)
ax1 = plt.subplot(3,1,1)
ax1 = sc.pl.violin(adata,groupby='leiden_1.2',keys='total_counts',palette='Spectral',ax=ax1,show=False)
ax2 = plt.subplot(3,1,2)
ax2 = sc.pl.violin(adata,groupby='leiden_1.2',keys='log1p_total_counts',palette='Spectral',ax=ax2,show=False)
ax3 = plt.subplot(3,1,3)
ax3 = sc.pl.violin(adata,groupby='leiden_1.2',keys='pct_counts_mito',palette='Spectral',ax=ax3,show=False)
plt.subplots_adjust(hspace=0.15)
plt.savefig(f'{plots_dir}/QC_vals.png',dpi=300,bbox_inches='tight')

#update objects in adata.obs to category
for col in list(adata.obs.dtypes.loc[adata.obs.dtypes == 'object'].index):
  adata.obs = adata.obs.astype({col: "str"})
  adata.obs = adata.obs.astype({col: "category"})

#save_adata
save_adata(adata, f'{out_dir}adata.h5ad', f'{out_dir}meta_obs.csv')

#write markers out to file
sc.tl.rank_genes_groups(adata, groupby='leiden_1.2', method='t-test_overestim_var')
markers_df = sc.get.rank_genes_groups_df(adata,group=None)
markers_df.to_csv(f'{out_dir}/cluster_markers.csv')
