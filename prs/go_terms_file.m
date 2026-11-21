function file = go_terms_file(cfg)
%GO_TERMS_FILE Path of the GO term table written by prs_03_go_mapping.R.
%   FILE = GO_TERMS_FILE(CFG) returns cfg.goTermsDir/cfg.goTermsFile if it
%   exists. Otherwise the file name used during manuscript preparation,
%   GOterms_glymphatic_threshold_snp_callrate_1.csv, is accepted (so that the
%   original biomaRt result can be reused; Ensembl annotations change between
%   releases). Returns '' if neither exists.

file = fullfile(cfg.goTermsDir, cfg.goTermsFile);
if isfile(file)
    return
end
legacyFile = fullfile(cfg.goTermsDir, 'GOterms_glymphatic_threshold_snp_callrate_1.csv');
if isfile(legacyFile)
    fprintf('Using GO term table %s\n', legacyFile);
    file = legacyFile;
else
    file = '';
end
end
