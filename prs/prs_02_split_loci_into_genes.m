function prs_02_split_loci_into_genes(cfg)
%PRS_02_SPLIT_LOCI_INTO_GENES One row per gene mapped to a GWAS locus.
%   PRS_02_SPLIT_LOCI_INTO_GENES(CFG) splits the comma-separated gene list
%   (column genes_all) of every locus in GWAS_findings_genotyped.csv (step 1)
%   into one row per gene (new first column singleGene; a locus with k genes
%   gives k rows) and writes GWAS_findings_singleGene.csv.

gwasGenotyped = readtable(fullfile(cfg.outputDir, "GWAS_findings_genotyped.csv"));
geneLists = cellfun(@(x) strtrim(strsplit(x, ',')), cellstr(gwasGenotyped.genes_all), ...
    'UniformOutput', false);

singleGene = string([]);
for i = 1:numel(geneLists)
    singleGene = [singleGene; string(geneLists{i}(:))]; %#ok<AGROW>
end
rowIndex = repelem((1:height(gwasGenotyped))', cellfun(@numel, geneLists));

gwasSingleGene = [array2table(singleGene), gwasGenotyped(rowIndex, :)];
writetable(gwasSingleGene, fullfile(cfg.outputDir, "GWAS_findings_singleGene.csv"));
end
