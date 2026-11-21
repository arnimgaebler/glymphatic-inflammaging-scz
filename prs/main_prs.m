function main_prs(cfg)
%MAIN_PRS Pathway-specific top-hit polygenic risk scores (Section 4.6, Figure 3).
%   MAIN_PRS() runs the pipeline with the configuration of CONFIG_PRS.
%   MAIN_PRS(CFG) uses the given configuration struct.
%
%   Steps (all files are written to cfg.outputDir):
%     1  prs_01_filter_snps            - genotyped index SNPs, allele dosages
%     2  prs_02_split_loci_into_genes  - one row per gene mapped to a locus
%     3  prs_03_go_mapping.R  (R)      - GO terms of these genes (biomaRt/Ensembl);
%                                        NOT run here: run it in R, or reuse an
%                                        existing GO term table via cfg.goTermsDir
%     4  prs_04_assign_loci_to_pathways - loci -> immune / senescence / ROS /
%                                        genome maintenance / aging
%     5  prs_05_compute_prs            - weighted PRS per pathway and "rest"
%
%   Example (from the repository root):
%     addpath('prs'); main_prs(config_prs(struct('inputDir', 'D:\data\prs', ...
%                                                'outputDir', 'D:\results\prs')))
%
%   Requires: MATLAB R2020b or newer, CStrAinBP (MATLAB File Exchange).

if nargin < 1
    cfg = config_prs();
end
if ~exist('CStrAinBP', 'file')
    error('main_prs:missingDependency', ...
        'CStrAinBP (MATLAB File Exchange, Jan Simon) must be on the MATLAB path.');
end
if ~exist(cfg.outputDir, 'dir')
    mkdir(cfg.outputDir);
end

prs_01_filter_snps(cfg);
prs_02_split_loci_into_genes(cfg);

if isempty(go_terms_file(cfg))
    fprintf(['\nStep 3 (GO mapping) has to be run in R before continuing:\n' ...
             '  Rscript prs/prs_03_go_mapping.R "%s"\n' ...
             'Then call main_prs again (steps 1-2 are repeated quickly).\n'], cfg.outputDir);
    return
end

prs_04_assign_loci_to_pathways(cfg);
prs_05_compute_prs(cfg);
fprintf('PRS pipeline finished. Results in %s\n', cfg.outputDir);
end
