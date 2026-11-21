function snpTableFix = read_snp_positions(cfg)
%READ_SNP_POSITIONS Fixed (per-SNP) fields of the genotyped GWAS index SNPs.
%   SNPTABLEFIX = READ_SNP_POSITIONS(CFG) reads cfg.snpPositionsFile (exported
%   from the VCF of the genotyping array; 9 columns, header line) and returns
%   CHROM, POS, ID ("<chromosome>:<position>"), REF and ALT. Row order is the
%   same as in the genotype table (READ_SNP_GENOTYPES).

opts = delimitedTextImportOptions("NumVariables", 9);
opts.DataLines = [2, Inf];
opts.Delimiter = ",";
opts.VariableNames = ["Var1", "CHROM", "POS", "ID", "REF", "ALT", "Var7", "Var8", "Var9"];
opts.SelectedVariableNames = ["CHROM", "POS", "ID", "REF", "ALT"];
opts.VariableTypes = ["string", "double", "double", "string", "categorical", "categorical", ...
    "string", "string", "string"];
opts.ExtraColumnsRule = "ignore";
opts.EmptyLineRule = "read";
opts = setvaropts(opts, ["Var1", "ID", "Var7", "Var8", "Var9"], "WhitespaceRule", "preserve");
opts = setvaropts(opts, ["Var1", "ID", "REF", "ALT", "Var7", "Var8", "Var9"], "EmptyFieldRule", "auto");

snpTableFix = readtable(fullfile(cfg.inputDir, cfg.snpPositionsFile), opts);
end
