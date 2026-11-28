function prs_05_compute_prs(cfg)
%PRS_05_COMPUTE_PRS Pathway-specific top-hit polygenic risk scores.
%   PRS_05_COMPUTE_PRS(CFG) computes, for every sample, a PRS for the pathways
%   immune, senescence, reactiveOxygen, genomeMaintenance, aging (loci from
%   step 4) and for the "rest" (all genotyped index SNPs that are in none of
%   the four reported pathways):
%
%       PRS = sum_k log(OR_k) * G_k  /  (number of non-missing SNPs)
%
%   G_k = dosage (0/1/2) of the RISK allele of SNP k (SNP_table_riskdose.csv
%   of step 1; cfg.alignToRiskAllele = false: ALT allele as in the preprint,
%   see CHANGES.md), OR_k = GWAS odds ratio of the index SNP (topOR); an
%   OR < 1 is replaced by 1/OR, i.e. the OR of the risk allele. Missing
%   genotypes are skipped; the sum is divided by the number of non-missing
%   SNPs of the sample (Section 4.6 writes the plain sum).
%
%   Output: prs_matrix.csv (rows = immune, senescence, reactiveOxygen,
%           genomeMaintenance, aging, rest; columns = samples)
%   Requires: CStrAinBP

out = @(name) fullfile(cfg.outputDir, name);

gwasTableGoUnique = readtable(out("GWAS_table_GO_unique.csv"));
gwasTableGenotyped = readtable(out("GWAS_findings_genotyped.csv"));

fprintf('%d of %d index SNPs have OR < 1 (replaced by 1/OR).\n', ...
    sum(gwasTableGenotyped.topOR < 1), height(gwasTableGenotyped));
gwasTableGoUnique.topOR(gwasTableGoUnique.topOR < 1) = ...
    ones(size(gwasTableGoUnique.topOR(gwasTableGoUnique.topOR < 1), 1), 1) ./ gwasTableGoUnique.topOR(gwasTableGoUnique.topOR < 1);
gwasTableGenotyped.topOR(gwasTableGenotyped.topOR < 1) = ...
    ones(size(gwasTableGenotyped.topOR(gwasTableGenotyped.topOR < 1), 1), 1) ./ gwasTableGenotyped.topOR(gwasTableGenotyped.topOR < 1);

if ~isfield(cfg, 'alignToRiskAllele') || cfg.alignToRiskAllele
    snpTableGenedose = readtable(out("SNP_table_riskdose.csv"));
    fprintf('PRS from risk-allele dosages.\n');
else
    snpTableGenedose = readtable(out("SNP_table_genedose.csv"));
    fprintf('PRS from ALT-allele dosages (as in the preprint; alignToRiskAllele = false).\n');
end
snpTableFix = readtable(out("SNP_table_fix_genotyped.csv"));

% SNPs of loci with GO terms of interest (rows of the SNP tables, in the row
% order of the GO table)
[~, snpRowsOfInterest] = CStrAinBP(gwasTableGoUnique.ID, snpTableFix.ID);
genedoseOfInterest = snpTableGenedose(snpRowsOfInterest, :);
nSubjects = size(snpTableGenedose, 2);
pathwaysGeneral = ["immune", "senescence", "reactiveOxygen", "genomeMaintenance", "aging"];

prsMatrix = zeros(numel(pathwaysGeneral), nSubjects);
for ppp = 1:numel(pathwaysGeneral)
    inPathway = logical(table2array(gwasTableGoUnique(:, ...
        contains(gwasTableGoUnique.Properties.VariableNames, pathwaysGeneral(ppp)))));
    dosage = table2array(genedoseOfInterest(inPathway, :));
    logOr = repmat(log(gwasTableGoUnique.topOR(inPathway)), 1, nSubjects);
    prsMatrix(ppp, :) = sum(dosage .* logOr, 1, "omitnan") ./ sum(~isnan(dosage), 1);
end

% FIX (2026-10): "rest" = all genotyped SNPs that are in none of the reported
% pathways (immune, senescence, reactive oxygen, genome maintenance), as
% defined in the paper (p. 10). The code used for the preprint excluded every
% locus with ANY GO term of interest, so loci with only "cerebrospinal fluid"
% and/or "proteostasis" terms were in no PRS at all - see CHANGES.md.
reportedColumns = contains(gwasTableGoUnique.Properties.VariableNames, ...
    ["immune", "senescence", "reactiveOxygen", "genomeMaintenance"]);
inReportedPathway = any(logical(table2array(gwasTableGoUnique(:, reportedColumns))), 2);
isRest = ~ismember(string(snpTableFix.ID), string(gwasTableGoUnique.ID(inReportedPathway)));
[foundInGwas, gwasRowsRest] = ismember(string(snpTableFix.ID(isRest)), string(gwasTableGenotyped.ID));
if ~all(foundInGwas)
    warning('prs_05:restNotInGwas', '%d rest SNPs not found in the GWAS table - dropped.', sum(~foundInGwas));
end
genedoseRest = table2array(snpTableGenedose(isRest, :));
genedoseRest = genedoseRest(foundInGwas, :);
logOrRest = repmat(log(gwasTableGenotyped.topOR(gwasRowsRest(foundInGwas))), 1, nSubjects);
prsRest = sum(genedoseRest .* logOrRest, 1, "omitnan") ./ sum(~isnan(genedoseRest), 1);
fprintf('rest PRS: %d SNPs (%d of them from loci with only non-reported GO terms).\n', ...
    sum(isRest), sum(isRest & ismember(string(snpTableFix.ID), string(gwasTableGoUnique.ID))));

prsMatrixCorrected = prsMatrix(any(~isnan(prsMatrix), 2), :);
prsMatrixCorrected = [prsMatrixCorrected; prsRest];
pathwaysFinal = [pathwaysGeneral, "rest"];
prsTable = array2table(prsMatrixCorrected, "RowNames", pathwaysFinal, ...
    "VariableNames", snpTableGenedose.Properties.VariableNames);
writetable(prsTable, out("prs_matrix.csv"), "WriteRowNames", true);
end
