function snpTableGt = read_snp_genotypes(cfg)
%READ_SNP_GENOTYPES Genotypes of the GWAS index SNPs, one column per sample.
%   SNPTABLEGT = READ_SNP_GENOTYPES(CFG) reads cfg.snpGenotypesFile: a header
%   line with two leading columns (row index, SNP) followed by one column per
%   sample (sample IDs as column names); genotype entries are VCF-style strings
%   "0/0", "0/1", "1/1" (missing: "NA" or empty). Every sample column is
%   returned as a categorical variable; the two leading columns are dropped.
%
%   The sample columns are taken from the header of the file (the original
%   import script listed the sample IDs explicitly; the result is the same).

file = fullfile(cfg.inputDir, cfg.snpGenotypesFile);
fid = fopen(file, 'r');
if fid < 0
    error('read_snp_genotypes:fileNotFound', 'Cannot open %s', file);
end
header = fgetl(fid);
fclose(fid);
names = strtrim(strrep(string(strsplit(header, ',')), '"', ''));
nVars = numel(names);
names(1:2) = ["Var1", "Var2"];

opts = delimitedTextImportOptions("NumVariables", nVars);
opts.DataLines = [2, Inf];
opts.Delimiter = ",";
opts.VariableNames = names;
opts.SelectedVariableNames = names(3:end);
opts.VariableTypes = ["string", "string", repmat("categorical", 1, nVars - 2)];
opts.ExtraColumnsRule = "ignore";
opts.EmptyLineRule = "read";
opts = setvaropts(opts, ["Var1", "Var2"], "WhitespaceRule", "preserve");
opts = setvaropts(opts, names, "EmptyFieldRule", "auto");

snpTableGt = readtable(file, opts);
end
