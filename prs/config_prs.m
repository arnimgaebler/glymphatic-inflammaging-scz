function cfg = config_prs(overrides)
%CONFIG_PRS Paths and parameters of the pathway-specific PRS pipeline.
%   CFG = CONFIG_PRS() returns the default configuration. Paths are relative
%   to the repository root unless given as absolute paths.
%   CFG = CONFIG_PRS(OVERRIDES) replaces fields with those of the struct
%   OVERRIDES, e.g. config_prs(struct('outputDir', 'D:\prs_new')).
%
%   Fields:
%     inputDir      - folder with the raw inputs:
%                       Supplementary Table 3.xls (Trubetskoy et al. 2022, sheet
%                       "ST3 -  discovery + replication": 287 index SNPs),
%                       SNP_table_fix.csv (CHROM/POS/ID/REF/ALT of the genotyped index SNPs),
%                       SNP_table_gt.csv (genotypes "0/0", "0/1", "1/1", one column per sample)
%     outputDir     - folder for all intermediate and final CSV files
%     goTermsDir    - folder with the GO term table written by prs_03_go_mapping.R
%                     (default = outputDir)
%     goTermsFile   - name of that table. If it does not exist, the file name used
%                     during manuscript preparation
%                     (GOterms_glymphatic_threshold_snp_callrate_1.csv) is accepted as well.
%
%     alignToRiskAllele - true (default): PRS from the dosage of the risk allele
%                     (CHANGES.md). false: ALT-allele dosage for every SNP, as in
%                     the preprint (used only by the equivalence check).
%
%     maxSnpMissingRate, maxSampleMissingRate - missingness filter: keep SNPs /
%                     samples whose share of missing genotypes is below the
%                     value. Default 0.1 / 0.1 (CHANGES.md Nr. 11). Inf / Inf = no
%                     filter, as for the preprint PRS (equivalence check).
%
%   The PRS of the preprint (no filter)
%   were computed from all genotyped index SNPs and all samples (missing
%   genotypes are skipped when the PRS is averaged, see prs_05_compute_prs).
%
%   Requires: CStrAinBP (MATLAB File Exchange, Jan Simon) on the MATLAB path.

repoRoot = fileparts(fileparts(mfilename('fullpath')));

cfg.inputDir   = fullfile(repoRoot, 'data', 'prs');
cfg.outputDir  = fullfile(repoRoot, 'results', 'prs');
cfg.goTermsDir = '';                           % '' = use outputDir
cfg.goTermsFile = 'GOterms_glymphatic.csv';

cfg.gwasTableFile     = 'Supplementary Table 3.xls';
cfg.gwasSheet         = "ST3 -  discovery + replication";
cfg.gwasRange         = "A2:O288";             % 287 genome-wide significant loci
cfg.snpPositionsFile  = 'SNP_table_fix.csv';
cfg.snpGenotypesFile  = 'SNP_table_gt.csv';
cfg.alignToRiskAllele = true;
cfg.maxSnpMissingRate = 0.1;
cfg.maxSampleMissingRate = 0.1;

if nargin > 0
    names = fieldnames(overrides);
    for k = 1:numel(names)
        cfg.(names{k}) = overrides.(names{k});
    end
end
if isempty(cfg.goTermsDir)
    cfg.goTermsDir = cfg.outputDir;
end
end
