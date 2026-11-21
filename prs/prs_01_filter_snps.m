function prs_01_filter_snps(cfg)
%PRS_01_FILTER_SNPS Genotyped GWAS index SNPs and allele dosages.
%   PRS_01_FILTER_SNPS(CFG) converts genotypes to allele dosages (0/1/2 copies
%   of the ALT allele; alleles were harmonised to the risk allele when the
%   genotype table was built), restricts the GWAS table to the genotyped index
%   SNPs and writes
%     GWAS_findings_genotyped.csv   - GWAS statistics of the genotyped index SNPs
%     SNP_table_fix_genotyped.csv   - positions/alleles, same row order
%     SNP_table_gt_genotyped.csv    - genotypes, same row order
%     SNP_table_genedose.csv        - dosages (NaN = missing genotype)
%   No SNP or sample missingness filter is applied (as for the preprint).
%
%   Inputs : cfg.inputDir/{Supplementary Table 3.xls, SNP_table_fix.csv, SNP_table_gt.csv}
%   Requires: CStrAinBP

generes = read_gwas_table(cfg);
snpTableFix = read_snp_positions(cfg);
snpTableGt = read_snp_genotypes(cfg);

% Genotype -> dosage. The categorical codes 1,2,3 of "0/0","0/1","1/1" become
% 0,1,2; code 4 ("NA") becomes NaN. This relies on the alphabetical category
% order of the genotype strings - checked (message only) below.
cats = categories(snpTableGt.(1));
fprintf('Genotype categories (order defines the dosage coding 0,1,2,NaN): %s\n', strjoin(cats', ', '));
if numel(cats) >= 3 && ~isequal(cats(1:3)', {'0/0', '0/1', '1/1'})
    warning('prs_01_filter_snps:genotypeCoding', ...
        'Genotype categories are not ordered 0/0, 0/1, 1/1 - the dosage coding would be wrong.');
end
snpTableGenedose = double(table2array(snpTableGt)) - 1;
snpTableGenedose(ismember(snpTableGenedose, 3)) = nan;
snpTableGenedose = array2table(snpTableGenedose, "VariableNames", snpTableGt.Properties.VariableNames);

% Restrict the GWAS table to the genotyped SNPs (same row order as the SNP tables)
[idSnpTable, idGwas] = CStrAinBP(snpTableFix.ID, generes.ID);
if ~isequal(idSnpTable(:), (1:height(snpTableFix))')
    warning('prs_01_filter_snps:alignment', ...
        ['Not every genotyped SNP was found in the GWAS table - the GWAS rows are then ' ...
         'not aligned with the SNP table rows used below.']);
end
generes = generes(idGwas, :);

% Information only: SNPs / samples without any called genotype contribute
% nothing to the PRS (SNPs) or get a missing PRS (samples).
dose = table2array(snpTableGenedose);
fprintf('%d SNPs without any called genotype, %d samples without any called genotype.\n', ...
    sum(all(isnan(dose), 2)), sum(all(isnan(dose), 1)));

writetable(generes, fullfile(cfg.outputDir, "GWAS_findings_genotyped.csv"));
writetable(snpTableFix, fullfile(cfg.outputDir, "SNP_table_fix_genotyped.csv"));
writetable(snpTableGt, fullfile(cfg.outputDir, "SNP_table_gt_genotyped.csv"));
writetable(snpTableGenedose, fullfile(cfg.outputDir, "SNP_table_genedose.csv"));
end
