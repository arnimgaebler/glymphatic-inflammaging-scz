# -----------------------------------------------------------------------------
# prs/prs_03_go_mapping.R
# Purpose : Gene Ontology (GO) terms of all genes mapped to the genotyped GWAS
#           loci (PRS pipeline, step 3; Section 4.6). Queries Ensembl via
#           biomaRt and keeps GO terms whose name contains one of the strings
#           below.
# Input   : <prs_dir>/GWAS_findings_singleGene.csv (step 2)
# Output  : <prs_dir>/GOterms_glymphatic.csv
# Usage   : Rscript prs/prs_03_go_mapping.R <prs_dir> [<ensembl_version>]
# Requires: biomaRt, readr; internet access to Ensembl
# Note    : Ensembl/GO annotations change between releases. Without a fixed
#           <ensembl_version> the current release is queried and the result can
#           differ from the one used for the preprint - keep the original
#           GO term table (GOterms_glymphatic_threshold_snp_callrate_1.csv) to
#           reproduce the published PRS; prs_04 accepts that file name as well.
# -----------------------------------------------------------------------------

library(biomaRt)
library(readr)

args <- commandArgs(trailingOnly = TRUE)
prs_dir <- if (length(args) >= 1) args[1] else file.path("results", "prs")
ensembl_version <- if (length(args) >= 2) as.integer(args[2]) else NULL

# GO term name fragments requested. Only the immune, senescence, reactive
# oxygen and genome maintenance terms define the pathways of the paper;
# "cerebrospinal fluid" and "proteostasis" were requested as well (see README).
go_patterns <- c("cerebrospinal fluid", "reactive oxygen", "senescence", "proteostasis",
                 "genome maintenance", "immune system", "immune response")

ensembl <- if (is.null(ensembl_version)) {
  useMart("ensembl", dataset = "hsapiens_gene_ensembl")
} else {
  useEnsembl("ensembl", dataset = "hsapiens_gene_ensembl", version = ensembl_version)
}

gene_table <- read_csv(file.path(prs_dir, "GWAS_findings_singleGene.csv"), show_col_types = FALSE)
result_go <- getBM(
  attributes = c("hgnc_symbol", "entrezgene_id", "go_id", "name_1006"),
  filters = "hgnc_symbol",
  values = gene_table$singleGene,
  mart = ensembl
)
# One block per pattern, in this order (a GO term matching two patterns appears twice)
filtered <- do.call(rbind, lapply(go_patterns, function(p) result_go[grep(p, result_go$name_1006), ]))
write.csv(filtered, file.path(prs_dir, "GOterms_glymphatic.csv"))
