function prs_01_filter_snps(cfg)
%PRS_01_FILTER_SNPS Genotyped GWAS index SNPs and allele dosages.
%   PRS_01_FILTER_SNPS(CFG) converts genotypes to allele dosages, restricts
%   the GWAS table to the genotyped index SNPs and writes
%     GWAS_findings_genotyped.csv   - GWAS statistics of the genotyped index SNPs
%     SNP_table_fix_genotyped.csv   - positions/alleles, same row order
%     SNP_table_gt_genotyped.csv    - genotypes, same row order
%     SNP_table_genedose.csv        - dosages of the ALT allele (NaN = missing)
%     SNP_table_riskdose.csv        - dosages of the RISK allele (NaN = missing
%                                     or SNP alleles not matching the GWAS)
%     SNP_allele_orientation.csv    - per SNP: REF/ALT, GWAS A1/A2/OR, risk
%                                     allele, orientation
%   SNPs and samples with a share of missing genotypes >= cfg.maxSnpMissingRate /
%   cfg.maxSampleMissingRate (default 0.1 / 0.1, CHANGES.md Nr. 11) are removed;
%   Inf / Inf = no filter, as for the preprint PRS.
%
%   Allele orientation (CHANGES.md): the genotype table is NOT harmonised to
%   the risk allele - REF is the GWAS allele A1 (the allele the OR refers to),
%   ALT = A2. The risk allele is A1 if OR > 1, else A2. The risk-allele dosage
%   is the ALT dosage if ALT = risk allele and 2 - ALT dosage if REF = risk
%   allele. SNPs whose REF/ALT do not match A1/A2 (e.g. the second ALT allele
%   of a multi-allelic site) are set to NaN. The preprint used the ALT dosage
%   for every SNP (cfg.alignToRiskAllele = false reproduces this).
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

% Missingness filter (default 0.1 / 0.1; Inf / Inf = none, as for the preprint).
% As in the original filterSNPs.mlx: both missing rates are computed on the
% unfiltered table; SNPs / samples are kept if their rate is BELOW the threshold.
snpMissing = mean(isnan(dose), 2);
sampleMissing = mean(isnan(dose), 1);
keepSnp = snpMissing < cfg.maxSnpMissingRate;
keepSample = sampleMissing < cfg.maxSampleMissingRate;
if isfinite(cfg.maxSnpMissingRate) || isfinite(cfg.maxSampleMissingRate)
    fprintf(['Missingness filter: SNP missing rate < %g keeps %d of %d SNPs; ' ...
             'sample missing rate < %g keeps %d of %d samples.\n'], ...
        cfg.maxSnpMissingRate, sum(keepSnp), numel(keepSnp), ...
        cfg.maxSampleMissingRate, sum(keepSample), numel(keepSample));
    snpTableFix = snpTableFix(keepSnp, :);
    snpTableGt = snpTableGt(keepSnp, keepSample);
    snpTableGenedose = snpTableGenedose(keepSnp, keepSample);
    generes = generes(keepSnp, :);
    dose = dose(keepSnp, keepSample);
end

% Risk-allele dosage (see header). A1/A2 from "topalleles" ("A1/A2"); the
% OR refers to A1.
alleles = split(string(generes.topalleles), "/");
assert(size(alleles, 2) == 2, 'prs_01_filter_snps:alleles', 'topalleles must have the form "A1/A2"');
a1 = upper(strtrim(alleles(:, 1))); a2 = upper(strtrim(alleles(:, 2)));
ref = upper(string(snpTableFix.REF)); alt = upper(string(snpTableFix.ALT));
oddsRatio = generes.topOR;
riskAllele = a1; riskAllele(oddsRatio < 1) = a2(oddsRatio < 1);
otherAllele = a2; otherAllele(oddsRatio < 1) = a1(oddsRatio < 1);
altIsRisk = alt == riskAllele & ref == otherAllele;
refIsRisk = ref == riskAllele & alt == otherAllele;
orientation = repmat("alleles do not match GWAS - excluded", numel(ref), 1);
orientation(altIsRisk) = "ALT = risk allele";
orientation(refIsRisk) = "REF = risk allele (dosage flipped)";
riskDose = nan(size(dose));
riskDose(altIsRisk, :) = dose(altIsRisk, :);
riskDose(refIsRisk, :) = 2 - dose(refIsRisk, :);
fprintf(['Allele orientation: %d SNPs ALT = risk allele, %d SNPs REF = risk allele (flipped), ' ...
         '%d SNPs excluded (alleles do not match the GWAS).\n'], sum(altIsRisk), sum(refIsRisk), ...
         sum(~altIsRisk & ~refIsRisk));
fprintf('REF = GWAS A1 for %d of %d SNPs.\n', sum(ref == a1), numel(ref));
if any(~altIsRisk & ~refIsRisk)
    fprintf('  excluded: %s\n', strjoin(string(snpTableFix.ID(~altIsRisk & ~refIsRisk))' + " " + ...
        ref(~altIsRisk & ~refIsRisk)' + ">" + alt(~altIsRisk & ~refIsRisk)', ", "));
end
orientationTable = table(string(snpTableFix.ID), ref, alt, a1, a2, oddsRatio, riskAllele, orientation, ...
    'VariableNames', ["ID", "REF", "ALT", "GWAS_A1", "GWAS_A2", "GWAS_OR_A1", "risk_allele", "orientation"]);

writetable(generes, fullfile(cfg.outputDir, "GWAS_findings_genotyped.csv"));
writetable(orientationTable, fullfile(cfg.outputDir, "SNP_allele_orientation.csv"));
writetable(array2table(riskDose, "VariableNames", snpTableGenedose.Properties.VariableNames), ...
    fullfile(cfg.outputDir, "SNP_table_riskdose.csv"));
writetable(snpTableFix, fullfile(cfg.outputDir, "SNP_table_fix_genotyped.csv"));
writetable(snpTableGt, fullfile(cfg.outputDir, "SNP_table_gt_genotyped.csv"));
writetable(snpTableGenedose, fullfile(cfg.outputDir, "SNP_table_genedose.csv"));
end
