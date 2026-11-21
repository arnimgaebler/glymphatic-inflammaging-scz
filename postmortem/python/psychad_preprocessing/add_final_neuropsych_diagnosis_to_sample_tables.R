library(readxl)
library(ggplot2)
library(dplyr)
library(tidyr)

sample_table_fn <- '<data_dir>/shared/sampleTable.d/sampleTable_PseudoBulk_PB_allcells_PsychAD.xlsx'
metadata_full <- read_excel(sample_table_fn)
metadata = metadata_full

diags_list = colnames(metadata)[16:93]
diags_list = diags_list[!(diags_list %in% c('Aging','individualID','anonymized_id','n_cells_in_pseudobulk','Brain_bank',
                                            'Age','Sex','Sex_chr_aneuploidy','Ethnicity','pH','PMI','CERAD',
                                            'BRAAK_AD','BRAAK_PD','CDRScore','Plq_Mn','ApoE_gt','Control','sum_dx','cogdx',
                                            'AD_status','DLBD_status','FTD_status','Tauopathy_status',
                                            'Vascular_status','ASHCVD_status','Schizophrenia','Bipolar_Disorder',
                                            'Parkinson_disease','Tardive_dyskinesia','SubID_export_synapse','Source'))]
diags_list

metadata = metadata[,c('individualID','Brain_bank','Age',"CERAD","BRAAK_AD","BRAAK_PD","CDRScore",diags_list)]

metadata_piv = pivot_longer(metadata,cols=diags_list)

table(metadata_piv$individualID)

metadata_piv_sub = metadata_piv[metadata_piv$value == 'Yes',]

diags = list()
for (indiv in unique(metadata_piv_sub$individualID)) {
  metadata_piv_sub_indiv = metadata_piv_sub[metadata_piv_sub$individualID == indiv,]
  diags[[indiv]] = paste(sort(metadata_piv_sub_indiv$name),collapse=';')
}

diag_append = c()
for (indiv in metadata$individualID) {
  if (indiv %in% names(diags)) {
    diag_append = c(diag_append,diags[[indiv]])
  } else {
    diag_append = c(diag_append,'None')
  }
}

metadata$diagnosis_all = diag_append

metadata$diagnosis_all

############

#### SCZ ####
metadata$neuropsych_diagnosis = 'other'
sort(table(metadata$diagnosis_all[grepl('SCZ',metadata$diagnosis_all)]),decreasing = T)
metadata$neuropsych_diagnosis[metadata$diagnosis_all %in% c('SCZ','SCZ;Tardive_Dyskinesia_Neuroleptic_induced','ASHCVD;SCZ','SCZ;TD_ALL;TD_I',
                                                            'SCZ;TD_ALL;TD_II','ASHCVD;SCZ;TD_ALL;TD_I','Diabetes_mellitus_unspecified;SCZ;Tardive_Dyskinesia_Neuroleptic_induced;TD_ALL',
                                                            'SCZ;Tardive_Dyskinesia_Neuroleptic_induced;TD_ALL;TD_I')] = 'SCZ'
#### correct BRAAK_AD and CERAD
metadata$neuropsych_diagnosis[metadata$neuropsych_diagnosis == 'SCZ' & !(metadata$BRAAK_AD %in% c('0','1','2','3','Not Measured'))] = 'other'
metadata$neuropsych_diagnosis[metadata$neuropsych_diagnosis == 'SCZ' & !(metadata$CERAD %in% c('0','1','2','Not Measured'))] = 'other'
sort(table(metadata[grepl('SCZ',metadata$diagnosis_all) & metadata$neuropsych_diagnosis == 'SCZ',]$diagnosis_all),decreasing=T)
sort(table(metadata[grepl('SCZ',metadata$diagnosis_all) & metadata$neuropsych_diagnosis == 'other',]$diagnosis_all),decreasing=T)

#### BD_ALL ####
sort(table(metadata$diagnosis_all[grepl('BD_ALL',metadata$diagnosis_all)]),decreasing = T)
metadata$neuropsych_diagnosis[metadata$diagnosis_all %in% c('BD_ALL;BD_I','ASHCVD;BD_ALL;BD_I','BD_ALL;BD_II','Anorexia;BD_ALL;BD_I','BD_ALL;BD_I;OCD',
                                                            'BD_ALL;BD_I;Bulimia','BD_ALL;BD_I;TD_ALL;TD_I','BD_ALL;BD_unspecific','BD_ALL;BD_unspecific;Schizoaffective_bipolar',
                                                            'ADHD;BD_ALL;BD_I','ADHD;BD_ALL;BD_unspecific','Anorexia;BD_ALL;BD_I;OCD',
                                                            'ASHCVD;BD_ALL;Schizoaffective_bipolar;Tardive_Dyskinesia_Neuroleptic_induced',
                                                            'BD_ALL;BD_I;Bulimia;OCD','BD_ALL;BD_I;PTSD','BD_ALL;BD_I;TD_ALL;TD_II',
                                                            'BD_ALL;BD_II;TD_ALL;TD_I','BD_ALL;BD_II;TD_ALL;TD_II',
                                                            'BD_ALL;BD_unspecific;Schizoaffective_bipolar;TD_ALL;TD_II')] = 'Bipolar'
#### correct BRAAK_AD and CERAD
metadata$neuropsych_diagnosis[metadata$neuropsych_diagnosis == 'Bipolar' & !(metadata$BRAAK_AD %in% c('0','1','2','3','Not Measured'))] = 'other'
metadata$neuropsych_diagnosis[metadata$neuropsych_diagnosis == 'Bipolar' & !(metadata$CERAD %in% c('0','1','2','Not Measured'))] = 'other'
sort(table(metadata[grepl('BD_ALL',metadata$diagnosis_all) & metadata$neuropsych_diagnosis == 'Bipolar',]$diagnosis_all),decreasing=T)
sort(table(metadata[grepl('BD_ALL',metadata$diagnosis_all) & metadata$neuropsych_diagnosis == 'other',]$diagnosis_all),decreasing=T)

#### CTR ####
sort(table(metadata$diagnosis_all[(!grepl('SCZ',metadata$diagnosis_all)) & (!(grepl('BD_ALL',metadata$diagnosis_all)))]),decreasing = T)
metadata$neuropsych_diagnosis[metadata$diagnosis_all %in% c('None','ASHCVD','Vascular')] = 'CTR'
metadata$neuropsych_diagnosis[metadata$neuropsych_diagnosis == 'CTR' & !(metadata$BRAAK_AD %in% c('0','1','2','3','Not Measured'))] = 'other'
metadata$neuropsych_diagnosis[metadata$neuropsych_diagnosis == 'CTR' & !(metadata$CERAD %in% c('0','1','2','Not Measured'))] = 'other'

rownames(metadata) = metadata$individualID

################## overwritesample tables ################## 

sample_table_fn <- '<data_dir>/shared/sampleTable.d/sampleTable_PseudoBulk_PB_allcells_PsychAD.xlsx'
samp_table <- read_excel(sample_table_fn)
samp_table$diagnosis_all = metadata[samp_table$individualID,]$diagnosis_all
samp_table$neuropsych_diagnosis = metadata[samp_table$individualID,]$neuropsych_diagnosis

table(samp_table[samp_table$Age_min_30 == 'Yes',][,c('Brain_bank','neuropsych_diagnosis')])

#write to excel table
wb <- createWorkbook()
addWorksheet(wb, sheetName='Samples', gridLines=TRUE)
writeDataTable(wb=wb, sheet=1, x=samp_table)
saveWorkbook(wb,sample_table_fn,overwrite=TRUE)



sample_table_fn <- '<data_dir>/shared/sampleTable.d/sampleTable_PseudoBulk_PB_subclass_PsychAD.xlsx'
samp_table <- read_excel(sample_table_fn)
samp_table$diagnosis_all = metadata[samp_table$individualID,]$diagnosis_all
samp_table$neuropsych_diagnosis = metadata[samp_table$individualID,]$neuropsych_diagnosis

table(samp_table[samp_table$Age_min_30 == 'Yes',][,c('Brain_bank','neuropsych_diagnosis')])

#write to excel table
wb <- createWorkbook()
addWorksheet(wb, sheetName='Samples', gridLines=TRUE)
writeDataTable(wb=wb, sheet=1, x=samp_table)
saveWorkbook(wb,sample_table_fn,overwrite=TRUE)
