
scripts_dir = '~/manuscript/scripts/'
data_dir = '~/manuscript/data/'
plots_dir = '~/manuscript/figures/fig7/'

setwd(scripts_dir)
source('./figure_libraries_and_functions.R')

##################################################

sobj_micro_astro = read_rds(file.path(data_dir, 'seuratObj_joined_micro_astro_batch_cor.rds'))

# -------------------------------------------------------------------------
# glymphatic score singscore signature score

#calculate glymphatic score using singscore
rank_mat_astro = rankGenes(as.matrix(GetAssayData(sobj_micro_astro, assay = 'astrocyte_corrected', slot = 'data')))
score_df = simpleScore(rank_mat_astro, upSet = c('AQP4','DTNA'), downSet = c('SNTA1','DMD'))
glymph_score = data.frame(ID = rownames(score_df), glymphatic_score = score_df$TotalScore, row.names = rownames(score_df))
rownames(glymph_score) = str_replace_all(rownames(glymph_score),'_Micro','')
rownames(glymph_score) = str_replace_all(rownames(glymph_score),'PB_subclass_PsychAD_','')
rownames(glymph_score) = str_replace_all(rownames(glymph_score),'PB_subclass_Gerstner_public_counts_','')

# micro, astrocyte, endothelial combined object ---------------------------

####################################
#read in psychad + gerstner datasets
# Gerstner ----------------------------------------------------------------
sample_table_fn <- '<data_dir>/shared/sampleTable.d/sampleTable_PB_subclass_Gerstner_public_counts.xlsx'
study <- 'PB_subclass_Gerstner_public_counts'
sobj_gerstner <- load_pb_study_into_seurat_obj(projectObj,study,sample_table_fn)
gc()
sobj_gerstner = subset(sobj_gerstner, subset = scOriginalCluster %in% c('Endo','PC','PVM','Micro','Astro'))
sobj_gerstner$neuropsych_diagnosis = from_to(vec= sobj_gerstner$Classification, old_new_map_vec=c(
  'BipolarDisorder'= 'BPD',
  'Control'= 'CTR',
  'MajorDepression'= 'MDD',
  'SchizoaffectiveDisorder'= 'SchizoaffectiveDisorder',
  'Schizophrenia'= 'SCZ'
))
sobj_gerstner = subset(sobj_gerstner, neuropsych_diagnosis %in% c('CTR','SCZ'))
#common assay 'RNA' is required for integration
sobj_gerstner =  CreateSeuratObject(GetAssayData(sobj_gerstner, assay = 'Gene_Symbol_Data', slot = 'counts'), meta.data = sobj_gerstner@meta.data)
table(sobj_gerstner$subclass) #use Astro and Micro
gc()

# psychAD ------------------------------------------------------------------

sample_table_fn <- '<data_dir>/shared/sampleTable.d/sampleTable_PseudoBulk_PB_subclass_PsychAD.xlsx'
study <- 'PB_subclass_PsychAD'
seuratObj <- load_pb_study_into_seurat_obj(projectObj,study,sample_table_fn)
gc()
seuratObj = subset(seuratObj, subset = scOriginalCluster %in% c('Endo','PC','PVM','Micro','Astro'))
seuratObj = subset(seuratObj, Brain_bank %in% c('MSSM','HBCC'))
seuratObj = subset(seuratObj, neuropsych_diagnosis %in% c('CTR','SCZ'))
#common assay 'RNA' is required for integration
seuratObj =  CreateSeuratObject(GetAssayData(seuratObj, assay = 'Gene_Symbol_Data', slot = 'counts'), meta.data = seuratObj@meta.data)
sobj_hbcc = seuratObj[, seuratObj$Brain_bank == 'HBCC']
sobj_mssm = seuratObj[, seuratObj$Brain_bank == 'MSSM']
rm(seuratObj)

##############################
#subset to shared genes across datasets
shared_genes = intersect(rownames(sobj_gerstner),rownames(sobj_mssm))
sobj_gerstner = sobj_gerstner[shared_genes,]
sobj_hbcc = sobj_hbcc[shared_genes,]
sobj_mssm = sobj_mssm[shared_genes,]
#merge objects
sobj = merge(sobj_gerstner,  list(sobj_hbcc, sobj_mssm))
sobj@meta.data$individualID
sobj@meta.data$individualID_fixed = rownames(sobj@meta.data)
sobj@meta.data$individualID_fixed = str_replace_all(sobj@meta.data$individualID_fixed,'_Endo','')
sobj@meta.data$individualID_fixed = str_replace_all(sobj@meta.data$individualID_fixed,'_Micro','')
sobj@meta.data$individualID_fixed = str_replace_all(sobj@meta.data$individualID_fixed,'_Astro','')
sobj@meta.data$individualID_fixed = str_replace_all(sobj@meta.data$individualID_fixed,'PB_subclass_PsychAD_','')
sobj@meta.data$individualID_fixed = str_replace_all(sobj@meta.data$individualID_fixed,'PB_subclass_Gerstner_public_counts_','')
sobj@meta.data$individualID_fixed
#subset sobj to individuals in merged astro/micro object
sub_indivs = sobj$individualID_fixed[sobj$individualID_fixed %in% sobj_micro_astro$individualID_fixed]
sobj = subset(sobj,individualID_fixed %in% sub_indivs)
metadat_micro_astro = sobj_micro_astro@meta.data
rownames(metadat_micro_astro) = metadat_micro_astro$individualID_fixed
sobj$Inflammation_group = metadat_micro_astro[sobj$individualID_fixed,]$Inflammation_group
sobj$Source = metadat_micro_astro[sobj$individualID_fixed,]$Source
sobj_all <- JoinLayers(sobj)
sobj_all$Age = as.numeric(sobj_all$Age)

##############################
sobj_endo = subset(sobj_all,subset=scOriginalCluster == 'Endo')
sobj_micro = subset(sobj_all,subset=scOriginalCluster == 'Micro')
sobj_astro = subset(sobj_all,subset=scOriginalCluster == 'Astro')

sobj_endo = NormalizeData(sobj_endo)
sobj_micro = NormalizeData(sobj_micro)
sobj_astro = NormalizeData(sobj_astro)

######################################
########### Combat Astro #############
######################################

# ##Optional: batch-correct expression values
# or use correctExprShift() ?
batch <- factor(sobj_astro$Source)

# Optional: biological model to preserve (recommended if available)
mod <- model.matrix(~ Inflammation_group + Age + Sex + neuropsych_diagnosis, data = sobj_astro@meta.data)   # or ~1 if none

expr_corrected <- ComBat(
  dat = GetAssayData(sobj_astro, assay = 'RNA', slot = 'data'),
  batch = batch,
  mod = mod,
  par.prior = TRUE,
  prior.plots = FALSE
)
sobj_astro[['combat_corrected']] = CreateAssayObject(data = expr_corrected)

#####################################
########### Combat endo #############
#####################################

# ##Optional: batch-correct expression values
# or use correctExprShift() ?
batch <- factor(sobj_endo$Source)

# Optional: biological model to preserve (recommended if available)
mod <- model.matrix(~ Inflammation_group + Age + Sex + neuropsych_diagnosis, data = sobj_endo@meta.data)   # or ~1 if none

expr_corrected <- ComBat(
  dat = GetAssayData(sobj_endo, assay = 'RNA', slot = 'data'),
  batch = batch,
  mod = mod,
  par.prior = TRUE,
  prior.plots = FALSE
)
sobj_endo[['combat_corrected']] = CreateAssayObject(data = expr_corrected)

######################################
########### Combat Micro #############
######################################

# ##Optional: batch-correct expression values
# or use correctExprShift() ?
batch <- factor(sobj_micro$Source)

# Optional: biological model to preserve (recommended if available)
mod <- model.matrix(~ Inflammation_group + Age + Sex + neuropsych_diagnosis, data = sobj_micro@meta.data)   # or ~1 if none

expr_corrected <- ComBat(
  dat = GetAssayData(sobj_micro, assay = 'RNA', slot = 'data'),
  batch = batch,
  mod = mod,
  par.prior = TRUE,
  prior.plots = FALSE
)
sobj_micro[['combat_corrected']] = CreateAssayObject(data = expr_corrected)

# -------------------------------------------------------------------------
# Astrocyte DAPC heatmap


########################################
########## Astrocytes heatmap ##########
########################################

sobj = sobj_astro

sobj$Glymphatic_Score = glymph_score[sobj$individualID_fixed,]$glymphatic_score


#e.g. use RNA
DefaultAssay(sobj) = 'combat_corrected' 


sub_mat = t(GetAssayData(sobj, slot = 'data')[c('DTNA','AQP4','DMD','SNTA1'), ])
cor_mat = cor(sub_mat)
ht = Heatmap(cor_mat, name = 'Pcor', col = colorRamp2(seq(-1, 1, length = 3), c("dodgerblue3", "gray99", "firebrick3")), cluster_columns = F, cluster_rows = F)

svglite(file.path(plots_dir, 'A1_astrocyte_dapc_correlation_heatmap.svg'), width = 4, height = 3.5, fix_text_size = F)
draw(ht, annotation_legend_side = "right", heatmap_legend_side = "right")
dev.off()

custom_cols = list(
  Inflammation_group = man_col_psy(sobj$Inflammation_group, return_col_vec = T),
  Sex = man_col_psy(sobj$Sex, return_col_vec = T),
  Diagnosis = man_col_psy(sobj$neuropsych_diagnosis, return_col_vec = T),
  Age = circlize::colorRamp2(range(sobj$Age),colors = c('white','darkgreen')),
  Glymphatic_Score = circlize::colorRamp2(c(min(sobj$Glymphatic_Score),
                                            max(sobj$Glymphatic_Score)),
                                          colors = c('gray95','blue3'))
)

cell_order = rownames(sobj@meta.data[order(sobj@meta.data$Glymphatic_Score),])

sobj = ScaleData(sobj,assay = 'combat_corrected')

ht = custom_heatmap2(sobj, group_by = NULL, genes = c('DTNA', 'AQP4', 'DMD', 'SNTA1'), annotation_columns = c('Glymphatic_Score','Inflammation_group'),#, 'Sex','Age','Source'),
                     custom_colors = custom_cols,
                     borders = gpar(col = "white", lwd = 0), column_gap = 0.01,
                     title = 'Astrocyte Gene Expression',
                     fontsize=10,title_fontsize=12,
                     cell_order=cell_order,cluster_columns = F,cluster_rows=F,column_split = NULL
                     )

svglite(file.path(plots_dir, 'A2_astrocyte_dapc_heatmap.svg'), width = 8, height = 7, fix_text_size = F)
draw(ht, annotation_legend_side = "right", heatmap_legend_side = "right")
dev.off()

# -------------------------------------------------------------------------
# Astrocyte/Microglia/Endothelial cell glymphatic dysfunction correlation heatmaps

sum_counts = rowSums(sobj@assays$RNA$counts)
pcorrs <- cor(sobj@meta.data$Glymphatic_Score, t(sobj@assays$combat_corrected$scale.data))
pcorr_df = as.data.frame(pcorrs)
pcorr_df = as.data.frame(t(pcorr_df))
colnames(pcorr_df) = c('pcorr')

pcorrs <- cor(sobj@meta.data$Glymphatic_Score, t(sobj@assays$combat_corrected$scale.data),method = 'spearman')
pcorr_df_s = as.data.frame(pcorrs)
pcorr_df_s = as.data.frame(t(pcorr_df_s))
colnames(pcorr_df_s) = c('spearman_corr')
pcorr_df$spearman_corr = pcorr_df_s[rownames(pcorr_df),,drop=F]$spearman_corr
pcorr_df$sum_counts = unlist(unname(sum_counts[rownames(pcorr_df)]))
pcorr_df = pcorr_df[pcorr_df$sum_counts >= 10,]

top_up_genes = rownames(pcorr_df[order(pcorr_df$pcorr,decreasing=T),][1:200,])
top_down_genes = rownames(pcorr_df[order(pcorr_df$pcorr),][1:200,])
top_up_genes = rev(top_up_genes)

genelist = list(
  top200_pcorr_up_genes = top_up_genes,
  top200_pcorr_down_genes = top_down_genes
)

sub_genes = c('SNTA1','DTNA','DMD','NRXN1',"SLC1A2","NRXN1","SLC6A1","CHI3L1",'CD44','C1R','SOCS3','CCL2','BCL6','FGFR3','GRM3','GRIA2','NTRK2','STAT3', "PXDN", "PRKN")
all_genes=c(top_up_genes,top_down_genes)

row_labels = rep('',length(all_genes))
row_labels[all_genes %in% sub_genes] = all_genes[all_genes %in% sub_genes]

ht = custom_heatmap2(sobj, group_by = NULL, genes = genelist, annotation_columns = c('Glymphatic_Score','Inflammation_group'),#, 'Sex','Age','Source'),
                     custom_colors = custom_cols,
                     borders = gpar(col = "white", lwd = 0), column_gap = 0.01,
                     title = 'Astrocyte Gene Expression',
                     fontsize=10,title_fontsize=12,
                     cell_order=cell_order,cluster_columns = F,cluster_rows=F,column_split = NULL,
                     row_labels = row_labels, label_subset = sub_genes)

svglite(file.path(plots_dir, 'B_astrocyte_heatmap.svg'), width = 8, height = 7, fix_text_size = F)
draw(ht, annotation_legend_side = "right", heatmap_legend_side = "right")
dev.off()

pcorr_df = add_gene_ensembl_id_to_table(pcorr_df)
pcorr_df = pcorr_df[order(-pcorr_df$pcorr),]
pcorr_df

write.csv(pcorr_df, file.path(plots_dir, 'STab_Astrocyte.correlations.csv'))

#######################################
########## Microglia heatmap ##########
#######################################

sobj = sobj_micro
sobj@meta.data$Diagnosis = sobj@meta.data$neuropsych_diagnosis
sobj@meta.data$Glymphatic_Score = glymph_score[sobj@meta.data$individualID_fixed,]$glymphatic_score

#e.g. use RNA
DefaultAssay(sobj) = 'combat_corrected' 

custom_cols = list(
  Inflammation_group = man_col_psy(sobj$Inflammation_group, return_col_vec = T),
  Sex = man_col_psy(sobj$Sex, return_col_vec = T),
  Diagnosis = man_col_psy(sobj$neuropsych_diagnosis, return_col_vec = T),
  Age = circlize::colorRamp2(range(sobj$Age),colors = c('white','darkgreen')),
  Glymphatic_Score = circlize::colorRamp2(c(min(sobj$Glymphatic_Score),
                                            max(sobj$Glymphatic_Score)),
                                          colors = c('gray95','blue3'))
)

cell_order = rownames(sobj@meta.data[order(sobj@meta.data$Glymphatic_Score),])

sobj = ScaleData(sobj,assay = 'combat_corrected')
sum_counts = rowSums(sobj@assays$RNA$counts)
pcorrs <- cor(sobj@meta.data$Glymphatic_Score, t(sobj@assays$combat_corrected$scale.data))
pcorr_df = as.data.frame(pcorrs)
pcorr_df = as.data.frame(t(pcorr_df))
colnames(pcorr_df) = c('pcorr')

pcorrs <- cor(sobj@meta.data$Glymphatic_Score, t(sobj@assays$combat_corrected$scale.data),method = 'spearman')
pcorr_df_s = as.data.frame(pcorrs)
pcorr_df_s = as.data.frame(t(pcorr_df_s))
colnames(pcorr_df_s) = c('spearman_corr')
pcorr_df$spearman_corr = pcorr_df_s[rownames(pcorr_df),,drop=F]$spearman_corr
pcorr_df$sum_counts = unlist(unname(sum_counts[rownames(pcorr_df)]))
pcorr_df = pcorr_df[pcorr_df$sum_counts >= 10,]

top_up_genes = rownames(pcorr_df[order(pcorr_df$pcorr,decreasing=T),][1:200,])
top_down_genes = rownames(pcorr_df[order(pcorr_df$pcorr),][1:200,])
top_up_genes = rev(top_up_genes)

genelist = list(
  top200_pcorr_up_genes = top_up_genes,
  top200_pcorr_down_genes = top_down_genes
)

sub_genes = c('IL1B','TLR2','CX3CR1','P2RY12','STAT3','JAK3','CSF1R','SPP1','BCL6','IFITM3','S100A8',
              'SYNDIG1','IGF1','FCGR3A','SOCS3','CD163','P2RY13', "PRKN")

all_genes=c(top_up_genes,top_down_genes)

row_labels = rep('',length(all_genes))
row_labels[all_genes %in% sub_genes] = all_genes[all_genes %in% sub_genes]

ht = custom_heatmap2(sobj, group_by = NULL, genes = genelist, annotation_columns = c('Glymphatic_Score','Inflammation_group'),#, 'Sex','Age','Source'),
                     custom_colors = custom_cols,
                     borders = gpar(col = "white", lwd = 0), column_gap = 0.01,
                     title = 'Microglia Gene Expression',
                     fontsize=10,title_fontsize=12,
                     cell_order=cell_order,cluster_columns = F,cluster_rows=F,column_split = NULL,
                     row_labels = row_labels, label_subset = sub_genes)

svglite(file.path(plots_dir, 'B_micro_heatmap.svg'), width = 8, height = 7, fix_text_size = F)
draw(ht, annotation_legend_side = "right", heatmap_legend_side = "right")
dev.off()

pcorr_df = add_gene_ensembl_id_to_table(pcorr_df)
pcorr_df = pcorr_df[order(-pcorr_df$pcorr),]


write.csv(pcorr_df, file.path(plots_dir, 'STab_Microglia.correlations.csv'))

#########################################
########## Endothelial heatmap ##########
#########################################

sobj = sobj_endo
sobj@meta.data$Diagnosis = sobj@meta.data$neuropsych_diagnosis
sobj@meta.data$Glymphatic_Score = glymph_score[sobj@meta.data$individualID_fixed,]$glymphatic_score

#e.g. use RNA
DefaultAssay(sobj) = 'combat_corrected' 

custom_cols = list(
  Inflammation_group = man_col_psy(sobj$Inflammation_group, return_col_vec = T),
  Sex = man_col_psy(sobj$Sex, return_col_vec = T),
  Diagnosis = man_col_psy(sobj$neuropsych_diagnosis, return_col_vec = T),
  Age = circlize::colorRamp2(range(sobj$Age),colors = c('white','darkgreen')),
  Glymphatic_Score = circlize::colorRamp2(c(min(sobj$Glymphatic_Score),
                                            max(sobj$Glymphatic_Score)),
                                          colors = c('gray95','blue3'))
)

cell_order = rownames(sobj@meta.data[order(sobj@meta.data$Glymphatic_Score),])

sobj = ScaleData(sobj,assay = 'combat_corrected')
sum_counts = rowSums(sobj@assays$RNA$counts)
pcorrs <- cor(sobj@meta.data$Glymphatic_Score, t(sobj@assays$combat_corrected$scale.data))
pcorr_df = as.data.frame(pcorrs)
pcorr_df = as.data.frame(t(pcorr_df))
colnames(pcorr_df) = c('pcorr')

pcorrs <- cor(sobj@meta.data$Glymphatic_Score, t(sobj@assays$combat_corrected$scale.data),method = 'spearman')
pcorr_df_s = as.data.frame(pcorrs)
pcorr_df_s = as.data.frame(t(pcorr_df_s))
colnames(pcorr_df_s) = c('spearman_corr')
pcorr_df$spearman_corr = pcorr_df_s[rownames(pcorr_df),,drop=F]$spearman_corr
pcorr_df$sum_counts = unlist(unname(sum_counts[rownames(pcorr_df)]))
pcorr_df = pcorr_df[pcorr_df$sum_counts >= 10,]

top_up_genes = rownames(pcorr_df[order(pcorr_df$pcorr,decreasing=T),][1:200,])
top_down_genes = rownames(pcorr_df[order(pcorr_df$pcorr),][1:200,])
top_up_genes = rev(top_up_genes)

genelist = list(
  top200_pcorr_up_genes = top_up_genes,
  top200_pcorr_down_genes = top_down_genes
)

sub_genes = c('LAMA3','OCLN','SRGAP2','LSR','PECAM1','STAT3','SOCS3','IL4R','BCL6','CEBPD','CD99','ADAMTS9','ABCG2','ADGRA2',"PDLIM1", "LRRK2", "PRKN", "SELENOP")

all_genes=c(top_up_genes,top_down_genes)


row_labels = rep('',length(all_genes))
row_labels[all_genes %in% sub_genes] = all_genes[all_genes %in% sub_genes]

ht = custom_heatmap2(sobj, group_by = NULL, genes = genelist, annotation_columns = c('Glymphatic_Score','Inflammation_group'),#, 'Sex','Age','Source'),
                     custom_colors = custom_cols,
                     borders = gpar(col = "white", lwd = 0), column_gap = 0.01,
                     title = 'Endothelial Gene Expression',
                     fontsize=10,title_fontsize=12,
                     cell_order=cell_order,cluster_columns = F,cluster_rows=F,column_split = NULL,
                     row_labels = row_labels, label_subset = sub_genes)

svglite(file.path(plots_dir, 'B_endo_heatmap.svg'), width = 8, height = 7, fix_text_size = F)
draw(ht, annotation_legend_side = "right", heatmap_legend_side = "right")
dev.off()

pcorr_df = add_gene_ensembl_id_to_table(pcorr_df)
pcorr_df = pcorr_df[order(-pcorr_df$pcorr),]
pcorr_df

write.csv(pcorr_df, file.path(plots_dir, 'STab_Endothelial.correlations.csv'))

