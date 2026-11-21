function generes = read_gwas_table(cfg)
%READ_GWAS_TABLE Index SNPs of the 287 schizophrenia GWAS loci (Trubetskoy et al. 2022).
%   GENERES = READ_GWAS_TABLE(CFG) reads Supplementary Table 3 of the GWAS
%   (sheet cfg.gwasSheet, range cfg.gwasRange) and adds a first column ID =
%   "<chromosome>:<position>" used to match the genotyped SNPs.
%
%   Columns: ID, Chromosome, topindex, toppos, topalleles, topfreq, topinfo,
%   topP, topOR, topSE, mergeLEFT, mergeRIGHT, indices, Ngenes, genes, genes_all.

opts = spreadsheetImportOptions("NumVariables", 15);
opts.Sheet = cfg.gwasSheet;
opts.DataRange = cfg.gwasRange;
opts.VariableNames = ["Chromosome", "topindex", "toppos", "topalleles", "topfreq", "topinfo", ...
    "topP", "topOR", "topSE", "mergeLEFT", "mergeRIGHT", "indices", "Ngenes", "genes", "genes_all"];
opts.VariableTypes = ["double", "string", "double", "categorical", "double", "double", "double", ...
    "double", "double", "double", "double", "string", "double", "string", "string"];
opts = setvaropts(opts, ["topindex", "indices", "genes", "genes_all"], "WhitespaceRule", "preserve");
opts = setvaropts(opts, ["topindex", "topalleles", "indices", "genes", "genes_all"], "EmptyFieldRule", "auto");

generes = readtable(fullfile(cfg.inputDir, cfg.gwasTableFile), opts, "UseExcel", false);
ID = append(string(generes.Chromosome), ":", string(generes.toppos));
generes = [array2table(ID, "VariableNames", "ID"), generes];
end
