

# load libraries and functions --------------------------------------------

library(tidyverse)
library(Seurat)
library(RColorBrewer)
library(ComplexHeatmap)
library(circlize)
library(singscore)
library(patchwork)
library(sva)
library(jj) #devtools::install_github('mathosi/jj')
library(ggpubr)
library(svglite)
library(car)
library(emmeans)
library(lme4)
library(multcomp)
library(readxl)
library(gridExtra)
library(cowplot)

custom_shapes = c('SCZ' = 15, 'CTR' = 17)
pt_size = 3

violin_boxplot = function(df, x, y, custom_cols = NULL, shape = NULL, custom_shape = NULL, title = '', subtitle = '', pval_df = NULL, base_size=13, step.increase = 0.05){
  
  df$group = df[[x]]
  df$value = df[[y]]
  if(!is.null(shape)) df$shapes = df[[shape]]
  
  if(is.null(custom_cols)){
    colfill = scale_fill_brewer(palette = "Set2")  
    colcol = scale_color_brewer(palette = "Set2")
  }else{
    colfill = scale_fill_manual(values = custom_cols) 
    colcol = scale_color_manual(values = custom_cols)
  }
  if(is.null(custom_shape) & !is.null(shape)){
    custom_shape = jj_get_jj_colours(df[[shape]], symbols = T)
  }
  
  summ <- df %>%
    dplyr::group_by(group) %>%
    dplyr::summarise(
      n = n(),
      mean = mean(value),
      se = sd(value) / sqrt(n),
      ci_low = mean - qt(0.975, df = n - 1) * se,
      ci_high = mean + qt(0.975, df = n - 1) * se,
      .groups = "drop"
    )
  
  p <- ggplot(df, aes(x = group, y = value, fill = group)) +
    geom_violin(trim = FALSE, alpha = 0.25, color = NA)
  
  
  if(!is.null(shape)){
    p = p +  geom_jitter(aes(color = group, shape = shapes), width = 0.12, size = 1.8, alpha = 0.7, show.legend = FALSE) + scale_shape_manual(values = custom_shape)
  }else{
    p = p +  geom_jitter(aes(color = group), width = 0.12, size = 1.8, alpha = 0.7, show.legend = FALSE)
  }
  p = p + 
    geom_errorbar(
      data = summ,
      aes(x = group, y = mean, ymin = ci_low, ymax = ci_high),
      width = 0.08,
      inherit.aes = FALSE,
      color = "black",
      linewidth = 0.7
    ) +
    geom_point(
      data = summ,
      aes(x = group, y = mean),
      inherit.aes = FALSE,
      shape = 23,
      size = 3.5,
      fill = "white",
      color = "black"
    ) +
    geom_boxplot(width = 0.18, outlier.shape = NA, alpha = 0.55, color = "grey25") + 
    colfill +
    colcol +
    labs(
      x = NULL,
      y = y,
      title = title,
      subtitle = subtitle
    ) +
    theme_classic(base_size = base_size, base_family = 'Arial') +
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
    )
  
  if(!is.null(pval_df)){
    if(!'ypos' %in% colnames(pval_df)){
      pval_df$ypos = c(max(df$value)+ 1:nrow(pval_df) * (diff(range(df$value))*0.05))
    }
    p = p + ggpubr::stat_pvalue_manual(pval_df, label='p_val_adj', tip.length = 0.01,
                                       y.position = pval_df$ypos, step.increase = step.increase)
  }
  
  p
  # Save high-resolution figure
  # ggsave("example_group_plot.png", p, width = 7.5, height = 5.2, dpi = 300)
}

center_title = function(){
  theme(plot.title = element_text(hjust = 0.5), plot.subtitle = element_text(hjust = 0.5))
}

tidy_model = function(model, adjust_p = TRUE, replace_group_names = FALSE){
  #summary(model)
  #summary(model)$coefficients
  #model_output <- broom::tidy(model)
  model_out <- broom::tidy(model, conf.int = TRUE) # round_df(out_conf, digits=2)
  model_out = model_out[!grepl('Intercept|Residuals', model_out$term), ]  #remove the intercept and residuals
  if(adjust_p){
    model_out$p.value.adjusted = p.adjust(model_out$p.value, method = 'BH')
    model_out$p_round = reformat_p_vals(model_out$p.value.adjusted)
    model_out <- model_out %>%
      dplyr::mutate(
        sig = case_when(
          p.value.adjusted < 0.001 ~ " (***)",
          p.value.adjusted < 0.01  ~ " (**)",
          p.value.adjusted < 0.05  ~ " (*)",
          TRUE ~ ""
        ),
        p_label = paste0(p_round, sig)#,
        #term = factor(term, levels = term[order(estimate)])
      )
    model_out$p_round = NULL
    model_out$sig = NULL
    
  }else{
    model_out$p_round =reformat_p_vals(model_out$p.value)
    model_out <- model_out %>%
      dplyr::mutate(
        sig = case_when(
          p.value < 0.001 ~ " (***)",
          p.value < 0.01  ~ " (**)",
          p.value < 0.05  ~ " (*)",
          TRUE ~ ""
        ),
        p_label = paste0(p_round, sig)#,
        #term = factor(term, levels = term[order(estimate)])
      )
    model_out$p_round = NULL
    model_out$sig = NULL
  }
  
  if(replace_group_names){
    model_out$term = str_replace_all(model_out$term,'Diagnosis','')
    model_out$term = str_replace_all(model_out$term,'Sex','')
    model_out$term = str_replace_all(model_out$term,'Age_rounded','Age')
    model_out$term = str_replace_all(model_out$term,'^_','')
  }
  
  #Remove source from plotting
  #model_out = model_out[!grepl(covar_remove_grep, model_out$term),]
  
  #arrange coefficients by p value
  model_out <- model_out %>% 
    dplyr::arrange(p.value)  %>% 
    dplyr::mutate(
      term = factor(term, levels = term)
    )
  model_out
}

forest_plot = function(model_df, title = '', pval_title = 'FDR'){
  stopifnot(all(c('term','estimate','conf.low','conf.high', 'p_label') %in% colnames(model_df)))
  
  p_forest <- ggplot(
    model_df,
    aes(x = term, y = estimate)
  ) +
    geom_errorbar(
      aes(ymin = conf.low, ymax = conf.high),
      width = 0.1, size = 0.3
    ) +
    geom_point(size = 2) +
    geom_hline(yintercept = 0, linetype = "dashed", size = 0.3) +
    coord_flip() +
    theme_bw(base_size = 18) +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_blank(),
      axis.line = element_line(colour = "black")
    ) +
    ylab("Adjusted regression coefficient") +
    xlab("Variables") + 
    labs(title = title) + center_title()
  
  p_pvals <- ggplot(
    model_df,
    aes(x = term, y = 1)
  ) +
    geom_text(
      aes(label = p_label),
      size = 5,
      hjust = 1
    ) +
    coord_flip() +
    theme_void(base_size = 18) +
    theme(
      plot.margin = margin(5, 15, 5, 5)
    ) +
    labs(title = pval_title)+
    ylab(NULL) +
    xlab(NULL) + center_title()
  gg = p_forest + p_pvals +
    plot_layout(widths = c(2, 1))
  gg
}

custom_heatmap = function(sobj, genes, group_by=NULL, annotation_columns = NULL, custom_colors = NULL, borders = gpar(col = "white", lwd = 0.5), column_split = NULL, column_gap = 0.01,
                          cluster_columns = T, cluster_rows = T, cluster_column_slices = T, cluster_row_slices=T, show_column_names = F, show_row_names = T, title='Gene expression',
                          fontsize=14,title_fontsize=18, label_subset = NULL, ...){
  
  genes_test = ifelse(class(genes) == 'list', unlist(genes), genes)
  if(!all(genes_test %in% rownames(sobj))){
    stop(sprintf('%s not in sobj', genes_test[!genes_test %in% rownames(sobj)]))
  }
  if(is.list(genes)){
    genes_l = genes
    genes = unlist(genes)
    
    ra = rowAnnotation(Role = rep(names(genes_l), sapply(genes_l, length)), 
                       col = list(Role = structure(rev(brewer.pal(8, name = 'Set3'))[1:length(genes_l)], names = names(genes_l))),
                       annotation_name_gp = gpar(fontsize = fontsize),
                       annotation_legend_param = list(
                         title_gp = gpar(fontsize = fontsize, fontface = "bold"),
                         labels_gp = gpar(fontsize = fontsize)
                       ))
    rsplit = rep(names(genes_l), sapply(genes_l, length))
  }else{
    ra = NULL
    rsplit = NULL
  }
  if(is.null(group_by)){
    if(ncol(sobj) > 1000) stop(sprintf('group_by is not specified to combine samples and sample number is very high: %s', ncol(sobj)))
    sobj$group = 'All'
    group_by = 'group'
  }
  sobj = ScaleData(sobj, features = genes)
  p <- DoHeatmap(sobj,features = genes, group.by = group_by) + theme_minimal()
  
  heatmap_data <- p$data
  ordered_cells <- levels(heatmap_data$Cell)
  ordered_cells = ordered_cells[ordered_cells %in% rownames(sobj@meta.data)]
  data = as.data.frame(GetAssayData(sobj, layer = 'scale.data')[genes,ordered_cells])
  
  if(!is.null(label_subset)){
    ra = rowAnnotation(foo = anno_mark(at = match(label_subset, rownames(data)), 
                                       labels = label_subset))
  }
  
  ha_list <- vector("list", length(c(group_by, annotation_columns)))
  names(ha_list) <- c(group_by, annotation_columns)
  
  for (nm in c(group_by, annotation_columns)) {
    
    # choose colors: custom override or default
    col_vec <- if (!is.null(custom_colors) && nm %in% names(custom_colors)) {
      custom_colors[[nm]]
    } else {
      jj_get_jj_colours(sobj@meta.data[[nm]])
    }
    
    ha_list[[nm]] <- HeatmapAnnotation(
      df = setNames(
        data.frame(sobj@meta.data[ordered_cells, ][[nm]]),
        nm
      ),
      col = setNames(list(col_vec), nm),
      annotation_name_gp = gpar(fontsize = fontsize),
      annotation_legend_param = list(
        title_gp = gpar(fontsize = fontsize, fontface = "bold"),
        labels_gp = gpar(fontsize = fontsize)
      )
    )
  }
  
  ha <- Reduce(c, ha_list)
  
  
  if(!is.null(column_split)){
    if(column_split[1] == TRUE){
      column_split = factor(sobj@meta.data[ordered_cells,][[group_by]],levels=gtools::mixedsort(unique(sobj@meta.data[[group_by]])))
    }else if(column_split[1] == FALSE){
      column_split = NULL
    }else{
      column_split = factor(sobj@meta.data[ordered_cells,][[column_split]],levels=gtools::mixedsort(unique(sobj@meta.data[[column_split]])))
    }
  }
  
  
  abs_max = 2
  cmap = colorRamp2(seq(-abs_max, abs_max, length = 3), c("dodgerblue3", "gray99", "firebrick3"))
  
  ht = Heatmap(data,name = "Expression", col = cmap, cluster_rows = cluster_rows, cluster_columns = cluster_columns, 
               cluster_column_slices = cluster_column_slices, cluster_row_slices=cluster_row_slices, show_heatmap_legend = T,
               show_column_names=show_column_names, show_row_names = show_row_names, 
               row_names_gp = gpar(fontsize = fontsize), column_names_gp = gpar(fontsize = fontsize),
               row_names_max_width = max_text_width(rownames(data), gp = gpar(fontsize = fontsize)), row_split = rsplit,
               heatmap_legend_param = list(x = unit(1, "npc"), y = unit(1, "npc"), just = c("right", "bottom"), title_gp = gpar(fontsize = fontsize, fontface = "bold"), labels_gp = gpar(fontsize = fontsize)),
               column_title = title,column_title_gp = gpar(fontsize = title_fontsize), right_annotation = ra,
               column_gap = unit(column_gap, "npc"),
               rect_gp = borders,
               column_split=column_split,
               top_annotation = ha,
               use_raster = F,...)
  ht
}

custom_heatmap2 = function(sobj, genes, group_by=NULL, annotation_columns = NULL, custom_colors = NULL, borders = gpar(col = "white", lwd = 0.5), column_split = NULL, column_gap = 0.01,
                           cluster_columns = T, cluster_rows = T, cluster_column_slices = T, cluster_row_slices=T, show_column_names = F, show_row_names = T, title='Gene expression',
                           cell_order=NULL,fontsize=14,title_fontsize=18,row_labels=NULL, label_subset = NULL){
  
  ## Option to pass custom colors, e.g.
  # custom_cols = list(
  #   Infl_group_all = man_col_psy(sobj$Infl_group_all, return_col_vec = T),
  #   Sex = man_col_psy(sobj$Sex, return_col_vec = T),
  #   neuropsych_diagnosis = c(CTR = 'LIGHTGRAY',SCZ='MEDIUMORCHID'),
  #   Age = circlize::colorRamp2(range(sobj$Age),colors = c('white','darkgreen'))
  # )
  
  genes_test = ifelse(class(genes) == 'list', unlist(genes), genes)
  if(!all(genes_test %in% rownames(sobj))){
    stop(sprintf('%s not in sobj', genes_test[!genes_test %in% rownames(sobj)]))
  }
  if(is.list(genes)){
    genes_l = genes
    genes = unlist(genes)
    ra = rowAnnotation(Role = rep(names(genes_l), sapply(genes_l, length)), 
                       col = list(Role = structure(rev(brewer.pal(8, name = 'Set3'))[1:length(genes_l)], names = names(genes_l))),
                       annotation_name_gp = gpar(fontsize = fontsize),
                       annotation_legend_param = list(
                         title_gp = gpar(fontsize = fontsize, fontface = "bold"),
                         labels_gp = gpar(fontsize = fontsize)
                       ))
    rsplit = rep(names(genes_l), sapply(genes_l, length))
  }else{
    ra = NULL
    rsplit = NULL
  }
  if(is.null(group_by)){
    if(ncol(sobj) > 1000) stop(sprintf('group_by is not specified to combine samples and sample number is very high: %s', ncol(sobj)))
    sobj$group = 'All'
    group_by = 'group'
  }
  sobj = ScaleData(sobj, features = genes)
  p <- DoHeatmap(sobj,features = genes, group.by = group_by) + theme_minimal()
  
  heatmap_data <- p$data
  ordered_cells <- levels(heatmap_data$Cell)
  ordered_cells = ordered_cells[ordered_cells %in% rownames(sobj@meta.data)]
  
  if (!is.null(cell_order)) {
    ordered_cells = cell_order
  }
  data = as.data.frame(GetAssayData(sobj, layer = 'scale.data')[genes,ordered_cells])
  
  if (group_by != 'group') {
    ha_list <- vector("list", length(c(group_by, annotation_columns)))
    names(ha_list) <- c(group_by, annotation_columns)
  } else {
    ha_list <- vector("list", length(annotation_columns))
    names(ha_list) <- annotation_columns
  }
  for (nm in c(group_by, annotation_columns)) {
    
    if (nm == 'group') {next}
    # choose colors: custom override or default
    col_vec <- if (!is.null(custom_colors) && nm %in% names(custom_colors)) {
      custom_colors[[nm]]
    } else {
      jj_get_jj_colours(sobj@meta.data[[nm]])
    }
    
    ha_list[[nm]] <- HeatmapAnnotation(
      df = setNames(
        data.frame(sobj@meta.data[ordered_cells, ][[nm]]),
        nm
      ),
      col = setNames(list(col_vec), nm),
      annotation_name_gp = gpar(fontsize = fontsize),
      annotation_legend_param = list(
        title_gp = gpar(fontsize = fontsize, fontface = "bold"),
        labels_gp = gpar(fontsize = fontsize)
      )
    )
  }
  
  ha <- Reduce(c, ha_list)
  
  if(!is.null(column_split)){
    if(column_split[1] == TRUE){
      column_split = factor(sobj@meta.data[ordered_cells,][[group_by]],levels=gtools::mixedsort(unique(sobj@meta.data[[group_by]])))
    }else if(column_split[1] == FALSE){
      column_split = NULL
    }else{
      column_split = factor(sobj@meta.data[ordered_cells,][[column_split]],levels=gtools::mixedsort(unique(sobj@meta.data[[column_split]])))
    }
  }
  
  if (is.null(row_labels)) {
    row_labels = genes
  }
  
  if(!is.null(label_subset)){
    if(is.null(ra)){
      ra = rowAnnotation(foo = anno_mark(at = match(label_subset, rownames(data)), 
                                         labels = label_subset))
    }else{
      ra = rowAnnotation(Role = rep(names(genes_l), sapply(genes_l, length)), 
                         foo = anno_mark(at = match(label_subset, rownames(data)), labels = label_subset),
                         col = list(Role = structure(rev(brewer.pal(8, name = 'Set3'))[1:length(genes_l)], names = names(genes_l))),
                         annotation_name_gp = gpar(fontsize = fontsize),
                         annotation_legend_param = list(
                           title_gp = gpar(fontsize = fontsize, fontface = "bold"),
                           labels_gp = gpar(fontsize = fontsize)
                         ))
    }
    show_row_names = FALSE
  }
  
  abs_max = 2
  cmap = colorRamp2(seq(-abs_max, abs_max, length = 3), c("dodgerblue3", "gray99", "firebrick3")) #c('blue','white','red'))#c('royalblue3','white','firebrick3'))#c("red", "black", "green"))7
  #cmap = colorRamp2(seq(-abs_max, abs_max, length = 3), c("red", "black", "green"))#c('royalblue3','white','firebrick3'))#c("red", "black", "green"))7
  #cmap = colorRamp2(breaks = seq(-abs_max, abs_max, length = 3), hcl_palette = 'RdBu',reverse=TRUE)
  ht = Heatmap(data,name = "Expression", col = cmap, cluster_rows = cluster_rows, cluster_columns = cluster_columns, 
               cluster_column_slices = cluster_column_slices, cluster_row_slices=cluster_row_slices, show_heatmap_legend = T,
               show_column_names=show_column_names, show_row_names = show_row_names, 
               row_names_gp = gpar(fontsize = fontsize), column_names_gp = gpar(fontsize = fontsize),
               row_names_max_width = max_text_width(rownames(data), gp = gpar(fontsize = fontsize)), row_split = rsplit,
               heatmap_legend_param = list(x = unit(1, "npc"), y = unit(1, "npc"), just = c("right", "bottom"), title_gp = gpar(fontsize = fontsize, fontface = "bold"), labels_gp = gpar(fontsize = fontsize)),
               column_title = title,column_title_gp = gpar(fontsize = title_fontsize), right_annotation = ra,
               column_gap = unit(column_gap, "npc"),
               rect_gp = borders,
               column_split=column_split,
               top_annotation = ha,
               use_raster = F,
               row_labels = row_labels)
  ht
}

man_col_psy = function(vec=NULL, show_colors = FALSE, return_col_vec = FALSE, fill = FALSE){
  colmap = './colour_map.csv'
  if(show_colors) return(jj_get_colours(plot_colours = T, colour_csv = colmap))
  if(return_col_vec) return(jj_get_colours(vec, colour_csv = colmap))
  if(!is.null(vec)){ 
    if(fill){
      scale_fill_manual(values = jj_get_colours(vec, colour_csv = colmap))  
    }else{
      scale_color_manual(values = jj_get_colours(vec, colour_csv = colmap))  
    }
  }
}

reformat_p_vals = function(pvec){
  pnew = ifelse(pvec == 1, 1, ifelse(pvec >= 0.001, sprintf("%.3f", pvec), format(pvec, scientific = TRUE, digits = 1)))
}

cor_pmat <- function(expr_mat) {
  #nsamples * m ngenes
  
  # correlation matrix
  r <- cor(expr_mat, method = "pearson")
  
  # number of samples
  n <- nrow(expr_mat)
  
  # t statistic
  t_stat <- r * sqrt((n - 2) / (1 - r^2))
  
  # two-sided p-values
  p <- 2 * pt(-abs(t_stat), df = n - 2)
  
  diag(p) <- 0
  
  return(list(
    cor = r,
    p = p,
    t = t_stat
  ))
}

add_gene_ensembl_id_to_table = function(df) {
  gene_ensembl_map = read.csv('./ensembl_gene_map.csv',row.names = 1)
  rownames(gene_ensembl_map) = gene_ensembl_map$GeneSymbol
  df$GeneSymbol = rownames(df)
  merged_df = merge(df,gene_ensembl_map,by='GeneSymbol')
  merged_df
  merged_df[order(merged_df$pcorr),]
  return(merged_df)
}

from_to = function (vec, old_new_map_vec){
  new_annot = plyr::mapvalues(vec, from = names(old_new_map_vec), 
                              to = old_new_map_vec)
  return(new_annot)
}
