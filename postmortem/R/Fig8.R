
scripts_dir = '~/manuscript/scripts/'
data_dir = '~/manuscript/data/'
plots_dir = '~/manuscript/figures/fig8/'

setwd(scripts_dir)
source('./figure_libraries_and_functions.R')

##################################################

sobj = read_rds(file.path(data_dir, 'seuratObj_joined_micro_astro_batch_cor.rds'))

# -------------------------------------------------------------------------
# glymphatic score singscore and astrocyte aging signature score

#calculate glymphatic score using singscore
rank_mat_astro = rankGenes(as.matrix(GetAssayData(sobj, assay = 'astrocyte_corrected', slot = 'data')))
score_df = simpleScore(rank_mat_astro, upSet = c('AQP4','DTNA'), downSet = c('SNTA1','DMD'))
sobj$`Glymphatic score` = score_df$TotalScore


#load Gerstner aging signature (supplementary tables from https://www.nature.com/articles/s41593-024-01742-z#Sec39)
gerstner_df <- openxlsx::read.xlsx("<data_dir>/aging_analysis/41593_2024_1742_MOESM2_ESM.xlsx", sheet = 'Table S9',startRow = 3) #s6 contains all fine cell types
gerstner_df = gerstner_df %>% dplyr::filter(adj.P.Val < 0.05)
astrocyte_aging_sig = gerstner_df %>% dplyr::filter(assay == 'Astrocytes')
astrocyte_aging_up = unique(na.omit(astrocyte_aging_sig$ID[astrocyte_aging_sig$logFC > 0]))
astrocyte_aging_down = unique(na.omit(astrocyte_aging_sig$ID[astrocyte_aging_sig$logFC < 0]))
score_df = simpleScore(rank_mat_astro, upSet = astrocyte_aging_up, downSet = astrocyte_aging_down)
sobj$`Astrocyte aging signature` = score_df$TotalScore

microglia_aging_sig = gerstner_df %>% dplyr::filter(assay == 'Microglia') 
microglia_aging_sig_up = unique(na.omit(microglia_aging_sig$ID[microglia_aging_sig$logFC > 0]))
microglia_aging_sig_down = unique(na.omit(microglia_aging_sig$ID[microglia_aging_sig$logFC < 0]))

rank_mat_micro = rankGenes(as.matrix(GetAssayData(sobj, assay = 'microglia_corrected', slot = 'data')))
score_df = simpleScore(rank_mat_micro, upSet = microglia_aging_sig_up, downSet = microglia_aging_sig_down)
sobj$`Microglia aging signature` = score_df$TotalScore


# -------------------------------------------------------------------------
# correlation of aging score against biological age split by glymphatic dysfunction group

options(contrasts = c("contr.treatment", "contr.poly"))


dr_df = sobj@meta.data
dr_df$median_glymph = ifelse(dr_df$`Glymphatic score` > median(dr_df$`Glymphatic score`[dr_df$Diagnosis == 'SCZ']), 'high','low')
dr_df$`Glymphatic dysfunction group` = ifelse(dr_df$Diagnosis == 'SCZ' & dr_df$median_glymph == 'high', 'SCZ glymph-', 
                                              ifelse(dr_df$Diagnosis == 'SCZ' & dr_df$median_glymph == 'low', 'SCZ glymph+', 'CTR'))

dr_df$`Glymphatic dysfunction group` = factor(dr_df$`Glymphatic dysfunction group`, levels = c('CTR', 'SCZ glymph+','SCZ glymph-'))

table(dr_df$`Glymphatic dysfunction group`); 
median(dr_df$`Glymphatic score`);
median(dr_df$`Glymphatic score`[dr_df$Diagnosis == 'SCZ'])

#################################
## scatter plot for astrocytes
#################################

model_null <- lm(
  `Astrocyte aging signature` ~ Age + Sex + PMI + pH,
  data = dr_df
)
model_full <- lm(
  `Astrocyte aging signature` ~ `Glymphatic dysfunction group` * Age + Sex + PMI + pH,
  data = dr_df
)
anova_test = anova(model_null, model_full, test = 'LRT')
p_val <- reformat_p_vals(anova_test$`Pr(>Chi)`[2])

gg_age_astro = ggplot(dr_df, aes(x=Age, y = `Astrocyte aging signature`, colour = `Glymphatic dysfunction group`)) + 
  geom_smooth(method='lm', formula= y~x, se = T, fill = 'grey90') + 
  geom_point(aes(shape = Diagnosis)) + 
  labs(y = 'Aging signature score',  subtitle = paste0("LRT (null vs full): p = ", p_val)) +
  man_col_psy(dr_df$`Glymphatic dysfunction group`)+ #stat_cor(method = 'pearson') + 
  theme_classic(base_size = 13, base_family = 'Arial') +
  theme(
    legend.position = "none",
    plot.title = element_text(size = 16, hjust = 0.5,face = "bold", color = "black"),
    plot.subtitle = element_text(size = 14, hjust = 0.5, color = "black"),
    axis.title = element_text(size = 14, color = "black"),
    axis.text = element_text(color = "black", size = 14),
    axis.text.x = element_text(size = 14),
    axis.text.y = element_text(size = 14),
    axis.ticks = element_line(color = "black", linewidth = 1.4),
    axis.ticks.length = grid::unit(2, "mm"),
    axis.line = element_line(color = "black", linewidth = 1.2),
    plot.margin = margin(5, 10, 5, 5)
  ) + center_title() + scale_shape_manual(values = custom_shapes) +  
  scale_x_continuous(breaks = scales::breaks_width(10)) 


# Testing significance of difference between slopes and intercepts 
intercept <- 26
emm_age_intercept <- emmeans(model_full, ~ `Glymphatic dysfunction group`, at = list(Age = intercept))
contr_dunnett <- as_tibble(contrast(emm_age_intercept, 
                                    method = "trt.vs.ctrl", 
                                    ref = "CTR",
                                    adjust = "dunnett")) 
contr_dunnett$p.value = reformat_p_vals(contr_dunnett$p.value)
contr_dunnett$test = 'intercept'

emt_age <- emtrends(model_full, ~ `Glymphatic dysfunction group`, var = "Age") 
contr_dunnett_slope <- as_tibble(contrast(emt_age, 
                                          method = "trt.vs.ctrl", 
                                          ref = "CTR",
                                          adjust = "dunnett"))
contr_dunnett_slope$p.value = reformat_p_vals(contr_dunnett_slope$p.value)
contr_dunnett_slope$test = 'slope'
contr_df = bind_rows(contr_dunnett, contr_dunnett_slope) 
contr_df$n_case = rep(c(sum(dr_df$`Glymphatic dysfunction group` == 'SCZ glymph+'), sum(dr_df$`Glymphatic dysfunction group` == 'SCZ glymph-')),2)
contr_df$n_control = sum(dr_df$`Glymphatic dysfunction group` == 'CTR')
write.csv(contr_df, file.path(plots_dir, 'STab_astrocytes_aging_slope_intersect_diff_test.csv'))

#################################
## violin plot for astrocytes
#################################

options(contrasts = c("contr.treatment", "contr.poly"))

dr_df$glymph_group = factor(dr_df$`Glymphatic dysfunction group`, levels = c('CTR', 'SCZ glymph+', 'SCZ glymph-'))
lmodel = lm(`Astrocyte aging signature` ~ glymph_group + Age + Sex + PMI + pH, data = dr_df)

glht_fit <- multcomp::glht(
  lmodel,
  linfct = multcomp::mcp(glymph_group = "Dunnett")
  #alternative = "greater" # uncomment for one-sided tests
)

res_df <- broom::tidy(summary(glht_fit))
res_df$group1 = sapply(strsplit(res_df$contrast, ' - '), '[[', 1)
res_df$group2 = sapply(strsplit(res_df$contrast, ' - '), '[[', 2)
res_df$p_val_adj = reformat_p_vals(res_df$adj.p.value)


amodel <- car::Anova(lmodel, type = 2) 
pvals <- amodel[["Pr(>F)"]]
names(pvals) <- rownames(amodel)
ftest_padj = reformat_p_vals(pvals)

gg_agesig_glymph_group_astro = violin_boxplot(dr_df, 'Glymphatic dysfunction group', 'Astrocyte aging signature', shape = 'Diagnosis', custom_shape = custom_shapes,# title = 'Age distribution', 
                                              custom_cols = man_col_psy(dr_df$`Glymphatic dysfunction group`, return_col_vec = T),
                                              title = 'Astrocyte', subtitle = paste0("F-test (Group): p = ", ftest_padj['glymph_group']), pval_df = res_df) + labs(y = 'Aging signature score') #+ rotate_x_text()


#################################
## age scatter for microglia
#################################

model_null <- lm(
  `Microglia aging signature` ~ Age + Sex + PMI + pH,
  data = dr_df
)
model_full <- lm(
  `Microglia aging signature` ~ `Glymphatic dysfunction group` * Age + Sex + PMI + pH,
  data = dr_df
)
anova_test = anova(model_null, model_full, test = 'LRT')
p_val <- reformat_p_vals(anova_test$`Pr(>Chi)`[2])

gg_age_micro = ggplot(dr_df, aes(x=Age, y = `Microglia aging signature`, colour = `Glymphatic dysfunction group`)) + 
  geom_smooth(method='lm', formula= y~x, se = T, fill = 'grey90') + 
  geom_point(aes(shape = Diagnosis)) + 
  labs(y = 'Aging signature score',  subtitle = paste0("LRT (null vs full): p = ", p_val)) +
  man_col_psy(dr_df$`Glymphatic dysfunction group`)+ #stat_cor(method = 'pearson') + 
  theme_classic(base_size = 13, base_family = 'Arial') +
  theme(
    legend.position = "none",
    plot.title = element_text(size = 16, hjust = 0.5,face = "bold", color = "black"),
    plot.subtitle = element_text(size = 14, hjust = 0.5, color = "black"),
    axis.title = element_text(size = 14, color = "black"),
    axis.text = element_text(color = "black", size = 14),
    axis.text.x = element_text(size = 14),
    axis.text.y = element_text(size = 14),
    axis.ticks = element_line(color = "black", linewidth = 1.4),
    axis.ticks.length = grid::unit(2, "mm"),
    axis.line = element_line(color = "black", linewidth = 1.2),
    plot.margin = margin(5, 10, 5, 5)
  ) + center_title() + scale_shape_manual(values = custom_shapes) + 
  scale_x_continuous(breaks = scales::breaks_width(10)) 



intercept <- 26
emm_age_intercept <- emmeans(model_full, ~ `Glymphatic dysfunction group`, at = list(Age = intercept))
contr_dunnett <- as_tibble(contrast(emm_age_intercept, 
                                    method = "trt.vs.ctrl", 
                                    ref = "CTR",
                                    adjust = "dunnett")) 

contr_dunnett$p.value = reformat_p_vals(contr_dunnett$p.value)
contr_dunnett$test = 'intercept'

emt_age <- emtrends(model_full, ~ `Glymphatic dysfunction group`, var = "Age") 
contr_dunnett_slope <- as_tibble(contrast(emt_age, 
                                          method = "trt.vs.ctrl", 
                                          ref = "CTR",
                                          adjust = "dunnett"))
contr_dunnett_slope$p.value = reformat_p_vals(contr_dunnett_slope$p.value)
contr_dunnett_slope$test = 'slope'
contr_df = bind_rows(contr_dunnett, contr_dunnett_slope) 
contr_df$n_case = rep(c(sum(dr_df$`Glymphatic dysfunction group` == 'SCZ glymph+'), sum(dr_df$`Glymphatic dysfunction group` == 'SCZ glymph-')),2)
contr_df$n_control = sum(dr_df$`Glymphatic dysfunction group` == 'CTR')

write.csv(contr_df, file.path(plots_dir, 'STab_microglia_aging_slope_intersect_diff_test.csv'))

#################################
## violin plot for microglia
#################################

options(contrasts = c("contr.treatment", "contr.poly"))

lmodel = lm(`Microglia aging signature` ~ glymph_group + Age + Sex + PMI + pH, data = dr_df)

glht_fit <- multcomp::glht(
  lmodel,
  linfct = multcomp::mcp(glymph_group = "Dunnett")
)

res_df <- broom::tidy(summary(glht_fit))
res_df$group1 = sapply(strsplit(res_df$contrast, ' - '), '[[', 1)
res_df$group2 = sapply(strsplit(res_df$contrast, ' - '), '[[', 2)
res_df$p_val_adj = reformat_p_vals(res_df$adj.p.value)

amodel <- car::Anova(lmodel, type = 2) 
pvals <- amodel[["Pr(>F)"]]
names(pvals) <- rownames(amodel)
ftest_padj = reformat_p_vals(pvals)

gg_agesig_glymph_group_micro = violin_boxplot(dr_df, 'Glymphatic dysfunction group', 'Microglia aging signature', shape = 'Diagnosis', custom_shape = custom_shapes,# title = 'Age distribution', 
                                              custom_cols = man_col_psy(dr_df$`Glymphatic dysfunction group`, return_col_vec = T),
                                              title = 'Microglia', subtitle = paste0("F-test (Group): p = ", ftest_padj['glymph_group']), pval_df = res_df) + labs(y = 'Aging signature score') #+  rotate_x_text()


svglite(file.path(plots_dir, 'B_Astrocytes_Microglia_aging_signature_glymph_group_plots.svg'),  width = 18, height = 5, fix_text_size = F)
gg_age_astro + gg_agesig_glymph_group_astro  + gg_age_micro + gg_agesig_glymph_group_micro  + plot_layout(nrow = 1)
dev.off()
