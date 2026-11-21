library(readxl)
library(Seurat)
library(transcriptomicsBase)
library(tidyverse)
library(SeuratDisk)
library(jj)
library(ggplot2)
library(broom)
library(forestmangr)
library(dplyr)
library(tidyverse)
library(RColorBrewer)
library(patchwork)

# Evotec-internal platform configuration (defines projectObj, loadSharedExpr; see README)
source("<data_dir>/Apps/config.R")

#helper function to map ensemble_id to gene symbol
get_map_to_genesymbols <- function(ensembl_ids) {
  # get evoMetaData entity overview for gene annotation mapping
  evometadat_overview <- evoMetadata::get_entity_overview()
  evometadat_overview$id # ids list the possible id mappings
  # map Ensembl IDs to Gene Sybmols
  x <- data.frame(ID = ensembl_ids, stringsAsFactors = FALSE)
  src_entity <- "evoMetadataBase:gene_ensembl_hs"
  dst_entity <- "evoMetadataBase:genesymbol_ensembl_hs"
  x <- evoMetadata::map_df(x, src_entity, dst_entity,
                           id_column = "ID", output_column_id = "GeneSymbol", 
                           keep_unmapped_entries  = TRUE, map_to = "one")
  # replace all gene names which were NA to original ensemble id
  x <- x %>% mutate(GeneSymbol = coalesce(GeneSymbol,ID))
  # make GeneSymbols unique -- adds a '.1, .2, ...' to duplicated names
  x$GeneSymbol <- make.unique(x$GeneSymbol)
  return(x)
}

load_pb_study_into_seurat_obj <- function(projectObj,study,sample_table_fn,sample_order=FALSE) {
  
  #load expression matrix and create Seurat object
  expr_mat <- loadSharedExpr(projectObj = projectObj, studies = study, )
  
  rownames(expr_mat) <- expr_mat$ID
  expr_mat$ID <- NULL
  if (sample_order) {
    expr_mat = expr_mat[,sort(colnames(expr_mat))]
  }
  seuratObj <- CreateSeuratObject(expr_mat)
  
  #add metadata
  metadata <- read_excel(sample_table_fn)
  seuratObj@meta.data$OriginalSample <- rownames(seuratObj@meta.data)
  seuratObj@meta.data$orig.ident <- NULL
  seuratObj@meta.data$nCount_RNA <- NULL
  seuratObj@meta.data$nFeature_RNA <- NULL
  seuratObj@meta.data <- inner_join(seuratObj@meta.data,metadata,by='OriginalSample')
  rownames(seuratObj@meta.data) <- seuratObj@meta.data$OriginalSample
  
  #Make new assay with gene symbols as keys
  data <- seuratObj@assays$RNA$counts
  genesymbol_map <- get_map_to_genesymbols(rownames(data))
  rownames(data) <- genesymbol_map$GeneSymbol
  seuratObj[['Gene_Symbol_Data']] <- CreateAssayObject(data)
  DefaultAssay(seuratObj) <- 'Gene_Symbol_Data'
  
  return(seuratObj)
}

match_groups <- function(data, case_col, case_val = 'case', control_val = 'control', group_col, group_col2=NULL, num_col, id_col, max_age_diff = 1, incr = 1) {
  data = data[sample(nrow(data)), ]
  # Split the data into cases and controls
  cases <- data[data[[case_col]] == case_val, ]
  controls <- data[data[[case_col]] == control_val, ]
  message(sprintf('The dataset contains %i cases and %i controls', nrow(cases), nrow(controls)))
  match_df = jj_initialize_df(2, nrow = nrow(cases), init = NA, col.names = c('case', 'control'))
  # Iterate over each case to find a matching control
  for (i in 1:nrow(cases)) {
    if(i %% 100 == 0) message(i)
    case <- cases[i, ]
    match_df$case[i] = case[[id_col]]
    adiff = 0
    while(is.na(match_df$control[i]) & adiff <= max_age_diff){
      if(!is.null(group_col2)){
        match_df$control[i] <- controls[(abs(controls[[num_col]] - case[[num_col]]) <= adiff) &  (controls[[group_col]] == case[[group_col]]) &  (controls[[group_col2]] == case[[group_col2]]) , id_col][1] # & controls[[sex_col]] == case[[sex_col]], 'FID'][1]
      }else{
        match_df$control[i] <- controls[(abs(controls[[num_col]] - case[[num_col]]) <= adiff) &  (controls[[group_col]] == case[[group_col]]), id_col][1] # & controls[[sex_col]] == case[[sex_col]], 'FID'][1]
      }
      
      adiff = adiff+incr
    }
    controls = controls[!controls[[id_col]] %in% na.omit(match_df$control), ]
  }
  colnames(match_df) = c(case_val, control_val)
  message(sprintf('For %i cases matched controls were found', sum(complete.cases(match_df))))
  match_df
}

# Gerstner ----------------------------------------------------------------

#Read in Pseudobulk expression from Gerstner into a Seurat object 
sample_table_fn <- '<data_dir>/shared/sampleTable.d/sampleTable_PB_subclass_Gerstner_public_counts.xlsx'
study <- 'PB_subclass_Gerstner_public_counts'
sobj_gerstner <- load_pb_study_into_seurat_obj(projectObj,study,sample_table_fn,sample_order=TRUE)
gc()

sobj_gerstner = subset(sobj_gerstner, subset = scOriginalCluster %in% c('Micro','Astro'))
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
#Keep only samples with both Astro and Micro pseudobulk (n_donor = 2) -- All samples have both a microglia and astrocyte pseudobulk
sum(table(sobj_gerstner$Donor) == 1)

# psychAD ------------------------------------------------------------------

#Read in Pseudobulk expression from PsychAD into a Seurat object 
sample_table_fn <- '<data_dir>/shared/sampleTable.d/sampleTable_PseudoBulk_PB_subclass_PsychAD.xlsx'
study <- 'PB_subclass_PsychAD'
seuratObj <- load_pb_study_into_seurat_obj(projectObj,study,sample_table_fn)
gc()

seuratObj = subset(seuratObj, subset = scOriginalCluster %in% c('Micro','Astro'))
seuratObj = subset(seuratObj, Brain_bank %in% c('MSSM','HBCC'))
#Note: Min Age in Gerstner is 26 -- so let's keep young HBCC SCZ samples
#seuratObj = subset(seuratObj, Age_min_30 == 'Yes')
seuratObj = subset(seuratObj, neuropsych_diagnosis %in% c('CTR','SCZ'))
#common assay 'RNA' is required for integration
seuratObj =  CreateSeuratObject(GetAssayData(seuratObj, assay = 'Gene_Symbol_Data', slot = 'counts'), meta.data = seuratObj@meta.data)
sobj_hbcc = seuratObj[, seuratObj$Brain_bank == 'HBCC']
sobj_mssm = seuratObj[, seuratObj$Brain_bank == 'MSSM']
rm(seuratObj)
#Keep only samples with both Astro and Micro pseudobulk (n_donor = 2) -- All samples have both a microglia and astrocyte pseudobulk
sum(table(sobj_hbcc$individualID) == 1)
sum(table(sobj_mssm$individualID) == 1)
hbcc_samples_with_astro_and_micro = names(table(sobj_hbcc$individualID)[table(sobj_hbcc$individualID) == 2])
mssm_samples_with_astro_and_micro = names(table(sobj_mssm$individualID)[table(sobj_mssm$individualID) == 2])
sobj_hbcc = subset(sobj_hbcc,subset=individualID %in% hbcc_samples_with_astro_and_micro)
sobj_mssm = subset(sobj_mssm,subset=individualID %in% mssm_samples_with_astro_and_micro)
gc()

##############################

#select age- and gender-matched controls
#hbcc
set.seed(6)
hbcc_use = match_groups(dplyr::distinct(sobj_hbcc@meta.data, scOriginalSample, .keep_all = T), case_col = 'neuropsych_diagnosis', case_val = 'SCZ', control_val = 'CTR',
                       group_col = 'Sex', num_col = 'Age', id_col = 'scOriginalSample', max_age_diff = 5)

dr_df = sobj_hbcc@meta.data %>% dplyr::filter(individualID %in% c(hbcc_use$SCZ, hbcc_use$CTR))
dr_df$Diagnosis_Sex = factor(paste(dr_df$neuropsych_diagnosis, dr_df$Sex), levels = c('SCZ Male', 'CTR Male', 'SCZ Female', 'CTR Female'))
hbcc_gg = ggplot(dr_df, aes(y=Diagnosis_Sex, x = Age, fill = neuropsych_diagnosis)) + ggridges::geom_density_ridges(scale = 0.9) +
 labs(title = 'HBCC', subtitle = sprintf('# SCZ samples with matched conrols: %i', nrow(hbcc_use)))
hbcc_gg

#mssm
set.seed(1)
mssm_use = match_groups(dplyr::distinct(sobj_mssm@meta.data, scOriginalSample, .keep_all = T), case_col = 'neuropsych_diagnosis', case_val = 'SCZ', control_val = 'CTR',
                       group_col = 'Sex', num_col = 'Age', id_col = 'scOriginalSample', max_age_diff = 5)
dr_df = sobj_mssm@meta.data %>% dplyr::filter(individualID %in% c(mssm_use$SCZ, mssm_use$CTR))
dr_df$Diagnosis_Sex = factor(paste(dr_df$neuropsych_diagnosis, dr_df$Sex), levels = c('SCZ Male', 'CTR Male', 'SCZ Female', 'CTR Female'))
mssm_gg =  ggplot(dr_df, aes(y=Diagnosis_Sex, x = Age, fill = neuropsych_diagnosis)) + ggridges::geom_density_ridges(scale = 0.9) +
 labs(title = 'MSSM', subtitle = sprintf('# SCZ samples with matched conrols: %i', nrow(mssm_use)))
hbcc_gg+mssm_gg

#subset sobj
sobj_hbcc = sobj_hbcc[, sobj_hbcc$individualID %in% c(hbcc_use$SCZ, hbcc_use$CTR)]
sobj_mssm = sobj_mssm[, sobj_mssm$individualID %in% c(mssm_use$SCZ, mssm_use$CTR)]

##################################################
############## Subset to Astrocytes ##############
##################################################

#subset to Astro
sobj_gerstner_astro = subset(sobj_gerstner, scOriginalCluster == 'Astro')
sobj_hbcc_astro = subset(sobj_hbcc, scOriginalCluster == 'Astro')
sobj_mssm_astro = subset(sobj_mssm, scOriginalCluster == 'Astro')

#append Astro to gene names
data_gerstner_astro <- sobj_gerstner_astro@assays$RNA$counts
data_hbcc_astro <- sobj_hbcc_astro@assays$RNA$counts
data_mssm_astro <- sobj_mssm_astro@assays$RNA$counts
rownames(data_gerstner_astro) = paste0('Astro.',rownames(data_gerstner_astro))
rownames(data_hbcc_astro) = paste0('Astro.',rownames(data_hbcc_astro))
rownames(data_mssm_astro) = paste0('Astro.',rownames(data_mssm_astro))
sobj_gerstner_astro =  CreateSeuratObject(data_gerstner_astro, meta.data = sobj_gerstner_astro@meta.data)
sobj_hbcc_astro =  CreateSeuratObject(data_hbcc_astro, meta.data = sobj_hbcc_astro@meta.data)
sobj_mssm_astro =  CreateSeuratObject(data_mssm_astro, meta.data = sobj_mssm_astro@meta.data)

#subsbet common genes
common_genes = Reduce(intersect, list(rownames(sobj_gerstner_astro), rownames(sobj_hbcc_astro), rownames(sobj_mssm_astro)))
sobj_astro = merge(sobj_hbcc_astro[common_genes, ], list(sobj_mssm_astro[common_genes, ], sobj_gerstner_astro[common_genes, ]))
sobj_astro = NormalizeData(sobj_astro)
sobj_astro <- FindVariableFeatures(sobj_astro)
var_features_astro = VariableFeatures(sobj_astro)

#################################################
############## Subset to Microglia ##############
#################################################

#subset to Micro
sobj_gerstner_micro = subset(sobj_gerstner, scOriginalCluster == 'Micro')
sobj_hbcc_micro = subset(sobj_hbcc, scOriginalCluster == 'Micro')
sobj_mssm_micro = subset(sobj_mssm, scOriginalCluster == 'Micro')

#append Micro to gene names
data_gerstner_micro <- sobj_gerstner_micro@assays$RNA$counts
data_hbcc_micro <- sobj_hbcc_micro@assays$RNA$counts
data_mssm_micro <- sobj_mssm_micro@assays$RNA$counts
rownames(data_gerstner_micro) = paste0('Micro.',rownames(data_gerstner_micro))
rownames(data_hbcc_micro) = paste0('Micro.',rownames(data_hbcc_micro))
rownames(data_mssm_micro) = paste0('Micro.',rownames(data_mssm_micro))
sobj_gerstner_micro =  CreateSeuratObject(data_gerstner_micro, meta.data = sobj_gerstner_micro@meta.data)
sobj_hbcc_micro =  CreateSeuratObject(data_hbcc_micro, meta.data = sobj_hbcc_micro@meta.data)
sobj_mssm_micro =  CreateSeuratObject(data_mssm_micro, meta.data = sobj_mssm_micro@meta.data)

#subsbet common genes
common_genes = Reduce(intersect, list(rownames(sobj_gerstner_micro), rownames(sobj_hbcc_micro), rownames(sobj_mssm_micro)))
sobj_micro = merge(sobj_hbcc_micro[common_genes, ], list(sobj_mssm_micro[common_genes, ], sobj_gerstner_micro[common_genes, ]))
sobj_micro = NormalizeData(sobj_micro)
sobj_micro <- FindVariableFeatures(sobj_micro)
var_features_micro = VariableFeatures(sobj_micro)

#################################################
#### Merge Astro and Micro objects by cohort ####
#################################################

#Note: pull data from sobj_micro and sobj_astro objects to get normalized data
data_gerstner_micro_astro <- rbind(sobj_micro[rownames(sobj_micro), colnames(sobj_gerstner_micro)]@assays$RNA$data, sobj_astro[rownames(sobj_astro), colnames(sobj_gerstner_astro)]@assays$RNA$data)
data_hbcc_micro_astro <- rbind(sobj_micro[rownames(sobj_micro), colnames(sobj_hbcc_micro)]@assays$RNA$data, sobj_astro[rownames(sobj_astro), colnames(sobj_hbcc_astro)]@assays$RNA$data)
data_mssm_micro_astro <- rbind(sobj_micro[rownames(sobj_micro), colnames(sobj_mssm_micro)]@assays$RNA$data, sobj_astro[rownames(sobj_astro), colnames(sobj_mssm_astro)]@assays$RNA$data)
sobj_gerstner_micro_astro = CreateSeuratObject(data_gerstner_micro_astro, meta.data = rbind(sobj_gerstner_micro@meta.data,sobj_gerstner_astro@meta.data))
sobj_hbcc_micro_astro =  CreateSeuratObject(data_hbcc_micro_astro, meta.data = rbind(sobj_hbcc_micro@meta.data,sobj_hbcc_astro@meta.data))
sobj_mssm_micro_astro =  CreateSeuratObject(data_mssm_micro_astro, meta.data = rbind(sobj_mssm_micro@meta.data,sobj_mssm_astro@meta.data))

# merge the objects (v5) -------------------------------------------------------

sobj = merge(sobj_gerstner_micro_astro,  list(sobj_hbcc_micro_astro, sobj_mssm_micro_astro))
sobj@meta.data$individualID_fixed = rownames(sobj@meta.data)
sobj@meta.data$individualID_fixed = str_replace_all(sobj@meta.data$individualID_fixed,'_Micro','')
sobj@meta.data$individualID_fixed = str_replace_all(sobj@meta.data$individualID_fixed,'PB_subclass_PsychAD_','')
sobj@meta.data$individualID_fixed = str_replace_all(sobj@meta.data$individualID_fixed,'PB_subclass_Gerstner_public_counts_','')
sobj@meta.data$individualID_fixed
sobj@assays$RNA$data.1 = sobj@assays$RNA$counts.1
sobj@assays$RNA$data.2 = sobj@assays$RNA$counts.2
sobj@assays$RNA$data.3 = sobj@assays$RNA$counts.3
sobj$Source = sobj$Brain_bank
sobj$Source[is.na(sobj$Source)] = 'Gerstner'
sobj$Source_Sex = paste(sobj$Source, sobj$Sex)
#Note: Do NOT re-normalize since this will renormalize datasets across Micro and Astro, not good
#sobj = NormalizeData(sobj)

VariableFeatures(sobj) = c(var_features_micro,var_features_astro)

sobj <- ScaleData(sobj, features = VariableFeatures(sobj))
sobj <- RunPCA(sobj)
sobj <- IntegrateLayers(object = sobj, method = CCAIntegration, orig.reduction = "pca", new.reduction = "integrated.cca", k.weight = 20)
#alternatives, e.g. 
#sobj <- IntegrateLayers(object = sobj, method = HarmonyIntegration, orig.reduction = "pca", new.reduction = "harmony", k.weight = 20)
sobj <- JoinLayers(sobj)
n_dims=15
k.param=20
sobj <- FindNeighbors(sobj, dims = 1:n_dims, k.param=k.param, reduction = 'integrated.cca')
sobj <- RunUMAP(sobj, dims = 1:n_dims, reduction = "integrated.cca")
sobj <- FindClusters(sobj, resolution=0.2)
sobj <- FindClusters(sobj, resolution=0.5)
sobj <- FindClusters(sobj, resolution=1.0)

#Define inflammation subgroup based on joint astrocyte/microglia patient clustering
sobj$Inflammation_group = from_to(vec= sobj$RNA_snn_res.0.2, old_new_map_vec=c(
  '0'= 'Low',
  '1'= 'High'))
sobj$Inflammation_group = factor(sobj$Inflammation_group, levels = c('Low','High'))

sobj$Diagnosis =  factor(sobj$neuropsych_diagnosis, levels = c('CTR','SCZ'))
sobj$Diagnosis_Inflammation_group = ifelse(sobj$Diagnosis == 'CTR', 'CTR',
                                           ifelse(sobj$Inflammation_group == 'High', 'SCZ_High','SCZ_Low'))
sobj$Diagnosis_Inflammation_group = factor(sobj$Diagnosis_Inflammation_group, levels = c('CTR','SCZ_Low','SCZ_High'))
sobj$Sex =  factor(sobj$Sex, levels=c('Male','Female'))
sobj$Source = factor(sobj$Source, levels=c('HBCC','Gerstner','MSSM'))

sobj$Brain_pH[is.na(sobj$Brain_pH)] = sobj$pH[is.na(sobj$Brain_pH)]
sobj$pH = sobj$Brain_pH
sobj$Brain_pH = NULL

sobj$Age = as.numeric(sobj$Age)
sobj$PMI = as.numeric(sobj$PMI)
sobj$pH = as.numeric(sobj$pH)

#saveRDS(sobj,'seuratObj_joined_micro_astro.rds')

##########################################

# SVA Batch correction and metadata preparation -- Microglia & Astrocytes
library(singscore)
library(patchwork)
library(sva)

sobj = readRDS('seuratObj_joined_micro_astro.rds')

#separate out the assays
DefaultAssay(sobj) = 'RNA'
ass_mat = GetAssayData(sobj, assay = 'RNA', slot = 'counts')[grepl('^Micro', rownames(sobj)), ]
rownames(ass_mat) = gsub('^Micro\\.', '', rownames(ass_mat))
sobj[["microglia"]] <- CreateAssayObject(counts = ass_mat)

ass_mat = GetAssayData(sobj, assay = 'RNA', slot = 'counts')[grepl('^Astro', rownames(sobj)), ]
rownames(ass_mat) = gsub('^Astro\\.', '', rownames(ass_mat))
sobj[["astrocyte"]] <- CreateAssayObject(counts = ass_mat)


batch <- factor(sobj$Source)
mod <- model.matrix(~ Inflammation_group + Age + Sex + neuropsych_diagnosis, data = sobj@meta.data)   # or ~1 if none

expr_corrected <- ComBat(
  dat = GetAssayData(sobj, assay = 'astrocyte', slot = 'data'),
  batch = batch,
  mod = mod,
  par.prior = TRUE,
  prior.plots = FALSE
)
sobj[['astrocyte_corrected']] = CreateAssayObject(data = expr_corrected)

expr_corrected <- ComBat(
  dat = GetAssayData(sobj, assay = 'microglia', slot = 'data'),
  batch = batch,
  mod = mod,
  par.prior = TRUE,
  prior.plots = FALSE
)
sobj[['microglia_corrected']] = CreateAssayObject(data = expr_corrected)

expr_corrected <- ComBat(
  dat = GetAssayData(sobj, assay = 'RNA', slot = 'data'),
  batch = batch,
  mod = mod,
  par.prior = TRUE,
  prior.plots = FALSE
)
sobj[['corrected']] = CreateAssayObject(data = expr_corrected)

write_rds(sobj, 'seuratObj_joined_micro_astro_batch_cor.rds')
