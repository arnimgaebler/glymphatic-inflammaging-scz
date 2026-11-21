
scripts_dir = '~/manuscript/scripts/'
data_dir = '~/manuscript/data/'
plots_dir = '~/manuscript/figures/fig6/'

setwd(scripts_dir)
source('./figure_libraries_and_functions.R')

##################################################

sobj = read_rds(file.path(data_dir, 'seuratObj_joined_micro_astro_batch_cor.rds'))

# -------------------------------------------------------------------------
# AQP4 and DAPC gene expression by diagnosis (expression violins)

options(contrasts = c("contr.sum", "contr.poly"))
features_use = c('AQP4', 'SNTA1', 'DTNA', 'DMD','DAG1')
dr_df = jj_bind_features_with_dr_df(sobj, assay = 'astrocyte', slot = 'data', dr_df = sobj@meta.data, features = features_use)

pval_list = modelcom_list = list()
for(i in features_use){
  dr_df$Expr = dr_df[[i]]
  lmodel <- lm( Expr ~ Diagnosis + Age + Sex + PMI + pH + Source, data = dr_df)
  lmodelia <- lm(Expr ~ Diagnosis * Age * Sex + PMI + pH + Source, data = dr_df)
  modelcom_list[[i]] = anova(lmodel, lmodelia, test = 'LRT')
  
  amodel <- car::Anova(lmodel, type = 2) #car package anova offers type II and III f test
  pvals <- amodel[["Pr(>F)"]] #
  names(pvals) <- rownames(amodel)
  pval_list[[i]] <- pvals
}


# Get significance of interaction model compared to additive model
(ia_comparison_pvals = sapply(modelcom_list, function(x) x$`Pr(>Chisq)`[2])) #x$`Pr(>Chi)`[2]))

#arrange p values into matrix for plotting
pval_mat <- do.call(cbind, pval_list)
pval_mat = pval_mat[!rownames(pval_mat) %in% c('Residuals'), ]
pval_mat = t(apply(pval_mat, 1, p.adjust, method = 'fdr'))

## Get diagnosis coefficient significance
res = pval_mat %>% t %>% as.data.frame %>% rownames_to_column('Feature') %>% 
  dplyr::select(Feature, Diagnosis) %>% 
  dplyr::mutate(group1 = 'SCZ', group2 = 'CTR') %>% 
  dplyr::mutate(p_val_adj = ifelse(
    Diagnosis >= 0.001, sprintf("%.3f", Diagnosis), format(Diagnosis, scientific = TRUE, digits = 1)
  ))

epxr_corrected = t(jj_get_feature_mat(GetAssayData(sobj, assay = 'astrocyte_corrected', slot = 'data'), features = features_use))
epxr_corrected = cbind(sobj@meta.data, epxr_corrected)
rownames(epxr_corrected) = NULL

ggl = list()
for(i in features_use){
  ggl[[i]] = violin_boxplot(epxr_corrected, 'Diagnosis', i, pval_df = dplyr::filter(res, Feature == i), 
                            custom_cols = man_col_psy(epxr_corrected$Diagnosis, return_col_vec = T), title = i) +  labs(y = 'Norm. Expr.') 
}

svglite(file.path(plots_dir, 'B_dapc_aqp4_expr_violin_by_diagnosis.svg'), width = 15, height = 4, fix_text_size = FALSE)
patchwork::wrap_plots(ggl, nrow = 1)
dev.off()


# -------------------------------------------------------------------------
# AQP4 and DAPC gene expression by inflammation group (expression violins)

options(contrasts = c("contr.sum", "contr.poly"))
features_use = c('AQP4', 'SNTA1', 'DTNA', 'DMD','DAG1')
dr_df = jj_bind_features_with_dr_df(sobj, assay = 'astrocyte', slot = 'data', dr_df = sobj@meta.data, features = features_use)

pval_list = pval_df_list = modelcom_list = list()
for(i in features_use){
  dr_df$Expr = dr_df[[i]]
  lmodel <- lm( Expr ~ Diagnosis_Inflammation_group + Age + Sex + PMI + pH + Source, data = dr_df)
 
  glht_fit <- multcomp::glht(
    lmodel,
    linfct = multcomp::mcp(Diagnosis_Inflammation_group = "Dunnett")
  )
  
  res_df <- broom::tidy(summary(glht_fit))
  res_df$group1 = sapply(strsplit(res_df$contrast, ' - '), '[[', 1)
  res_df$group2 = sapply(strsplit(res_df$contrast, ' - '), '[[', 2)
  res_df$Feature = i
  pval_df_list[[i]] = res_df
  
  amodel <- car::Anova(lmodel, type = 2) 
  pvals <- amodel[["Pr(>F)"]]
  names(pvals) <- rownames(amodel)
  pval_list[[i]] <- pvals
  
}

#combine into matrix: rows = covariates, cols = genes
pval_mat <- do.call(cbind, pval_list)
pval_mat = pval_mat[!rownames(pval_mat) %in% c('Residuals'),, drop = F]
pval_mat = t(apply(pval_mat, 1, p.adjust, method = 'fdr'))

#overall significance of diagnosis_inflammation_group predictor
ftest_df = data.frame(p = t(pval_mat)[, 'Diagnosis_Inflammation_group']) %>%  
  dplyr::mutate(p_val_adj = reformat_p_vals(p)) %>% 
  rownames_to_column('Feature')


res = bind_rows(pval_df_list) %>% dplyr::group_by(contrast) %>% dplyr::mutate(p_val_adj = p.adjust(adj.p.value, method = 'fdr')) %>% dplyr::ungroup() %>% 
  dplyr::mutate(p_val_adj = reformat_p_vals(p_val_adj))

epxr_corrected = t(jj_get_feature_mat(GetAssayData(sobj, assay = 'astrocyte_corrected', slot = 'data'), features = features_use))
epxr_corrected = cbind(sobj@meta.data, epxr_corrected)
rownames(epxr_corrected) = NULL

ggl = list()
for(i in features_use){
  ggl[[i]] = violin_boxplot(epxr_corrected, 'Diagnosis_Inflammation_group', i, pval_df = dplyr::filter(res, Feature == i), shape = 'Diagnosis', custom_shape = custom_shapes, 
                            custom_cols = man_col_psy(epxr_corrected[['Diagnosis_Inflammation_group']], return_col_vec = T), 
                            title = i, subtitle = paste0("F-test (Group): p = ", ftest_df$p_val_adj[ftest_df$Feature == i])) +
    labs(y = 'Norm. Expr.') #+ rotate_x_text()
}

svglite(file.path(plots_dir, 'C_dapc_aqp4_expr_violin_by_inflammation_group.svg'), width = 15, height = 4, fix_text_size = FALSE)
patchwork::wrap_plots(ggl, nrow = 1)
dev.off()
