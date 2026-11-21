
scripts_dir = '~/manuscript/scripts/'
data_dir = '~/manuscript/data/'
plots_dir = '~/manuscript/figures/fig5_figs2/'

setwd(scripts_dir)
source('./figure_libraries_and_functions.R')

##################################################

#dimension reduction and clustering were done based on combined microglia and astrocyte expression matrices 
#dataset source was corrected in the expression matrix with sva::combat
sobj = read_rds(file.path(data_dir, 'seuratObj_joined_micro_astro_batch_cor.rds'))

# -------------------------------------------------------------------------
# UMAP colored by inflammation group and with diagnosis as shape

gg = jj_plot_features(sobj, features =  'Inflammation_group', reduction = 'umap',return_gg_object = T, shape = 'Diagnosis',
                      custom_colors = man_col_psy(sobj$Inflammation_group, return_col_vec = T), 
                      pt_size = pt_size, custom_theme = theme_classic())[[1]] + scale_shape_manual(values = custom_shapes) +
  labs(color = 'Inflammation\ngroup', x = 'UMAP 1', y = 'UMAP 2', shape = 'Diagnosis') + 
  coord_fixed() + theme(text=element_text(size=15))

svglite(file.path(plots_dir, 'B_umap_clusters.svg'), width = 6, height = 5, fix_text_size = FALSE)
gg 
dev.off()


#get the legend with bigger point sizes
gg = ggplot(sobj@meta.data, aes(colour = Inflammation_group, x=Age, y =Age)) + geom_point(size = 5) + man_col_psy(sobj$Inflammation_group) + theme_classic() + labs(color = 'Inflammation\ngroup')
ggl = as_ggplot(ggpubr::get_legend(gg))
svglite(file.path(plots_dir, 'B_infl_group_legend.svg'), width = 1.3, height = 1, fix_text_size = FALSE)
ggl
dev.off()


# -------------------------------------------------------------------------
# UMAP colored by marker gene expression

dr_df = jj_get_reduction_coords(sobj, 'umap')
features_use = c('Micro.CX3CR1','Micro.IL4R', 'Astro.NDRG2','Astro.CHI3L1')
#features_use2 = c('Micro.P2RY12','Micro.C1QB','Astro.ETNPPL','Astro.CCL2')
dr_df = jj_bind_features_with_dr_df(sobj, assay = 'corrected', slot = 'data', dr_df = dr_df, features = features_use)
ggl = jj_plot_features(dr_df, features =  features_use, return_gg_object = T, cont_or_disc = 'c', my_title = gsub('Micro\\.', '', gsub('Astro\\.', '', features_use)),
                       pt_size = 1, custom_theme = theme_void(), cap_top = 'auto')
ggl = lapply(ggl, function(x) x +  
               coord_fixed() + theme(text=element_text(size=13), legend.position = 'none'))

svglite(file.path(plots_dir, 'C_umap_markers.svg'), width = 6, height = 3, fix_text_size = FALSE)
patchwork::wrap_plots(ggl, nrow = 1)
dev.off()

ggl = as_ggplot(ggpubr::get_legend(jj_plot_features(dr_df, features =  features_use[1], return_gg_object = T)[[1]] + labs(color = 'Norm.\nExpr.')))
svglite(file.path(plots_dir, 'C_expr_legend.svg'), width = 1, height = 2, fix_text_size = FALSE)
ggl
dev.off()

# -------------------------------------------------------------------------
# Marker gene heatmap for astrocytes and microglia

#annotation colors
custom_cols = list(
  Inflammation_group = man_col_psy(sobj$Inflammation_group, return_col_vec = T),
  Diagnosis = man_col_psy(sobj$Diagnosis, return_col_vec = T)
)

#microglia gene selection
custom_genes = list(
  `Homeostatic/neuroprotective` = c('TMEM119','P2RY12','P2RY13','CX3CR1','SALL1','OLFML3','CSF1R'),
  Inflammatory = c('TLR2','MYD88','IL1B','CXCL16','NFKB1','RELA','NFKBIA','STAT3','HLA-DRA')
)

DefaultAssay(sobj) = 'microglia_corrected'
ht1 = custom_heatmap(sobj, group_by = 'Inflammation_group', genes = custom_genes, annotation_columns = c('Diagnosis'),
                     custom_colors = custom_cols, title = 'Gene Expression', row_title = 'Microglia',row_title_gp = gpar(fontsize = 16, fontface = "bold"),
                     borders = gpar(lwd=0), column_split = T, column_gap = 0.01, cluster_row_slices = F)


custom_genes = list(
  `Homeostatic/neuroprotective` = c("NRXN1","NRXN3", "GRM3", 'BDNF','SPARCL1'),
  Inflammatory = c('C3','GFAP','CHI3L1','CD44','VIM','CCL2', 'STAT3','PSMB8','FBLN5')
)
DefaultAssay(sobj) = 'astrocyte_corrected'
ht2 = custom_heatmap(sobj, group_by = 'Inflammation_group', genes = custom_genes, annotation_columns = c('Diagnosis'),
                     custom_colors = custom_cols, title = '', row_title = 'Astrocytes',row_title_gp = gpar(fontsize = 16, fontface = "bold"),
                     borders = gpar(lwd=0), column_split = T, column_gap = 0.01, cluster_row_slices = F)

ht2@top_annotation = NULL
ht_list <- ht1 %v% ht2

svglite(file.path(plots_dir, 'SFig2A_infl_group_marker_heatmap.svg'), width = 12, height = 8, fix_text_size = FALSE)
draw(ht_list)
dev.off()

# -------------------------------------------------------------------------
# Barplot of inflammation group by diagnosis

dr_df = sobj@meta.data

dr_df %>% dplyr::distinct(individualID_fixed, .keep_all = T) %>% dplyr::group_by(Diagnosis, Inflammation_group) %>% dplyr::summarise(n = n())
gg_diagnosis_simple = ggplot(dr_df, aes(x = Diagnosis, fill = Inflammation_group)) + geom_bar(position = "fill") +
  theme_classic(base_size = 15) + man_col_psy(dr_df$Inflammation_group, fill = T) + 
  labs(fill = 'Inflammation group',x = '', y = 'Fraction of donors') 

svglite(file.path(plots_dir, 'D_barplot_inflammation_group_by_diagnosis.svg'), width = 4.5, height = 3,  fix_text_size = FALSE)
gg_diagnosis_simple
dev.off()


# -------------------------------------------------------------------------
# Forest plot for inflammation group

######################################
######## Logistic Regression #########
######################################
metadat_sub = sobj@meta.data
metadat_sub$Age_rounded = round(metadat_sub$Age/10)
immune_map_binary = c('Low'=0,'High'=1)
metadat_sub$immune_subtype_merged_mapped = immune_map_binary[metadat_sub$Inflammation_group]
metadat_sub$Disease = metadat_sub$Diagnosis

#############################
######## Full model #########
#############################
log_model <- glm(immune_subtype_merged_mapped ~ Diagnosis + Age_rounded + Sex + PMI + pH + Source, data = metadat_sub, family = "binomial")
model_df = tidy_model(log_model, adjust_p = F)
model_gg2 = forest_plot(model_df, title = 'Inflammation Group',pval_title='p-value')

svglite(file.path(plots_dir,'SFig2B_inflammation_group_forest_plot_full.svg'), width = 6, height = 4, fix_text_size = F)
model_gg2
dev.off()

################################
######## Reduced model #########
################################
log_model <- glm(immune_subtype_merged_mapped ~ Diagnosis + Age_rounded + Sex, data = metadat_sub, family = "binomial", )
model_df = tidy_model(log_model, adjust_p = F)
model_gg2 = forest_plot(model_df, title = 'Inflammation Group',pval_title='p-value')


svglite(file.path(plots_dir,'E_inflammation_group_forest_plot.svg'), width = 6, height = 4, fix_text_size = F)
model_gg2
dev.off()



# -------------------------------------------------------------------------
# Barplots for inflammation group by diagnosis, age bin and gender

metadat = sobj@meta.data

########################
### Add Age binning ####
########################

metadat$AgeBin[metadat$Age < 40] = "<40"
metadat$AgeBin[metadat$Age < 50 & metadat$Age >= 40] = "40-49"
metadat$AgeBin[metadat$Age < 60 & metadat$Age >= 50] = "50-59"
metadat$AgeBin[metadat$Age < 70 & metadat$Age >= 60] = "60-69"
metadat$AgeBin[metadat$Age >= 70] = "70+"

metadat$Inf_Diag_Sex = paste0(metadat$Inflammation_group,'_',metadat$neuropsych_diagnosis,'_',metadat$Sex)
metadat$Inf_Diag = paste0(metadat$Inflammation_group,'_',metadat$neuropsych_diagnosis)

# Pre-calculate percentage
meta_df = as.data.frame(table(metadat[,c('AgeBin','Inf_Diag_Sex')]))
meta_df_plot <- meta_df %>%
  group_by(AgeBin) %>%
  mutate(n = Freq,
         total = sum(Freq),
         pct = Freq / total)

meta_df_plot$AgeBin = factor(meta_df_plot$AgeBin, levels=c('<40','40-49',"50-59","60-69","70+"))
meta_df_plot$Sex = str_split_i(meta_df_plot$Inf_Diag_Sex,'_',3)
meta_df_plot$Diagnosis = str_split_i(meta_df_plot$Inf_Diag_Sex,'_',2)
meta_df_plot$InfGroup = str_split_i(meta_df_plot$Inf_Diag_Sex,'_',1)
meta_df_plot$InfDiag = paste0(meta_df_plot$InfGroup,'_',meta_df_plot$Diagnosis)
meta_df_plot$InfDiag = factor(meta_df_plot$InfDiag,levels=c('High_SCZ','High_CTR','Low_SCZ','Low_CTR'))
meta_df_plot$AgeBin_diag = paste0(meta_df_plot$AgeBin,'_',meta_df_plot$Diagnosis)

##########################
#### Stacked Bar Plot ####
##########################

gg = ggplot(meta_df_plot, aes(x = AgeBin, y = n, fill = InfGroup)) +
  #geom_bar(stat = "identity", position = position_dodge()) +
  geom_bar(stat = "identity", position = "fill") +
  geom_text(#aes(label = paste0(scales::percent(pct, accuracy = 1),'\n(N=',Freq,')')),
    aes(label = paste0('N=',Freq)),
    position = position_fill(vjust = 0.5), size = 6) +
  #geom_bar(stat = "identity") +#, position = "fill") +
  #geom_text(aes(label = paste0(scales::percent(pct, accuracy = 1),'\n(N=',Freq,')')),
  #          position = position_fill(vjust = 0.5), size = 6) +
  scale_fill_manual(values=c('#E7298A','#E6AB02')) +
  #scale_y_continuous(labels = scales::percent) +
  facet_wrap(~ Sex+Diagnosis, nrow = 1) +
  theme_bw(base_size=22) +
  xlab('Age Bin') +
  ylab('% Donors')#+theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))

svglite(file.path(plots_dir, 'F_inflammation_group_barplots.svg'), width = 20, height = 7, fix_text_size = F)
gg
dev.off()


# -------------------------------------------------------------------------
# Predicted Values and 95% CI

# Use Age instead of Age_rounded for predicted values
log_model <- glm(immune_subtype_merged_mapped ~ Diagnosis + Age + Sex, data = metadat_sub, family = "binomial", )

newdat <- expand.grid(
  Age = seq(min(metadat_sub$Age), max(metadat_sub$Age), by = 1),
  Diagnosis = c('CTR','SCZ'),
  Sex = c("Male", "Female")
)

newdat$Diagnosis = factor(newdat$Diagnosis,levels=c('CTR','SCZ'))

predicted_values = predict(log_model, newdata = newdat, type = "response", se.fit = TRUE)

newdat$pred <- predicted_values$fit
newdat$se <- predicted_values$se.fit
newdat$ymin = newdat$pred - 1.96*newdat$se #95% CI
newdat$ymax = newdat$pred + 1.96*newdat$se #95% CI

gg = ggplot(newdat, aes(x = Age, y = pred, color = Diagnosis)) +
  geom_ribbon(aes(x=Age,  ymin=ymin, ymax=ymax, fill=Diagnosis), alpha=0.2, colour=NA) +
  geom_line(linewidth = 1.2) +
  facet_wrap(~ Sex, labeller = label_both) +
  scale_color_manual(
    values = man_col_psy(c("CTR","SCZ"), return_col_vec = T),
    labels = c("Diagnosis = CTR","Diagnosis = SCZ")
  ) +
  scale_fill_manual(
    values = man_col_psy(c("CTR","SCZ"), return_col_vec = T),
  ) +
  labs(
    x = "Age",
    y = "Predicted P(Inf+)",
    color = "Diagnosis"
  ) +
  coord_cartesian(ylim = c(0, 1)) +
  theme_minimal(base_size = 14) +
  theme(
    strip.text = element_text(face = "bold"),
    legend.position = "bottom"
  )

svglite(file.path(plots_dir, 'G_inflammation_group_predictions.svg'), width = 8, height = 5, fix_text_size = F)
gg
dev.off()
