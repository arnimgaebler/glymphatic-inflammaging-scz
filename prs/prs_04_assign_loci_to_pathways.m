function prs_04_assign_loci_to_pathways(cfg)
%PRS_04_ASSIGN_LOCI_TO_PATHWAYS Assign GWAS loci to biological pathways via GO terms.
%   PRS_04_ASSIGN_LOCI_TO_PATHWAYS(CFG) combines the gene-level GWAS table
%   (step 2) with the GO terms of the genes (step 3, R/biomaRt). A gene belongs
%   to a pathway if any of its GO term names contains the pathway string
%     "cerebrospinal fluid", "immune", "senescence", "reactive oxygen",
%     "genome maintenance";
%   a locus belongs to a pathway if any of its genes does. "aging" =
%   senescence OR reactive oxygen OR genome maintenance. Writes
%     GWAS_table_GO.csv         (one row per gene with GO terms of interest)
%     GWAS_table_GO_unique.csv  (one row per locus with pathway indicators)
%
%   Note: loci whose genes only matched GO terms containing "cerebrospinal
%   fluid" or "proteostasis" (both requested in step 3) are part of these
%   tables but of none of the reported pathways; prs_05 counts them as "rest".
%   Requires: CStrAinBP

pathwaysGeneral = ["cerebrospinal fluid", "immune", "senescence", "reactive oxygen", "genome maintenance"];
nPathways = numel(pathwaysGeneral);

gwasSingleGene = readtable(fullfile(cfg.outputDir, "GWAS_findings_singleGene.csv"));
goFile = go_terms_file(cfg);
if isempty(goFile)
    error('prs_04:missingGoTerms', 'GO term table %s not found (run prs_03_go_mapping.R).', ...
        fullfile(cfg.goTermsDir, cfg.goTermsFile));
end
goTerms = readtable(goFile);

% Only genes of the loci in this run. The GO table may cover more loci (e.g. the
% table of all genotyped loci used with a SNP missingness filter in prs_01);
% without a filter every GO gene is present and nothing is dropped.
inRun = ismember(string(goTerms.hgnc_symbol), string(gwasSingleGene.singleGene));
if ~all(inRun)
    fprintf('GO table: %d of %d genes are not on a locus of this run (filtered SNPs) - ignored.\n', ...
        numel(unique(goTerms.hgnc_symbol(~inRun))), numel(unique(goTerms.hgnc_symbol)));
    goTerms = goTerms(inRun, :);
end

% Gene x GO-term matrix (one row per gene, one column per GO term of that gene)
[genesFromGoList, ia, ic] = unique(goTerms.hgnc_symbol);
genesFromGoList = string(genesFromGoList);
occurrence = zeros(size(ic));
for i = 1:numel(ic)
    occurrence(i) = sum(ic(1:i) == ic(i));      % running count of each gene
end
maxOccurrence = max(occurrence);
goTermsPerGene = strings(numel(ia), maxOccurrence);
goTermsPerGene(sub2ind(size(goTermsPerGene), ic, occurrence)) = goTerms.name_1006;
goTermsPerGeneTable = [array2table(genesFromGoList, "VariableNames", "genesFromGOlist"), ...
    array2table(goTermsPerGene, "VariableNames", append("GO_Term_nr_", string(1:maxOccurrence)))];

% Position of each gene in the gene-level GWAS table
[~, seq] = CStrAinBP(goTermsPerGeneTable.genesFromGOlist, gwasSingleGene.singleGene);

pathway = strings(size(goTermsPerGene, 1), nPathways);
pathwayIds = nan(size(goTermsPerGene, 1), nPathways);
for pp = 1:nPathways
    pathwayIds(:, pp) = any(contains(goTermsPerGene(:, 1:maxOccurrence), pathwaysGeneral(pp)), 2);
    pathway(logical(pathwayIds(:, pp)), pp) = pathwaysGeneral(pp);
end

goTermsCombined = arrayfun(@(k) join(goTermsPerGene(k, goTermsPerGene(k, :) ~= ""), ","), ...
    (1:size(goTermsPerGene, 1))', 'UniformOutput', false);
goTermsCombined = append(gwasSingleGene.singleGene(seq), ": ", string(goTermsCombined));
pathwayPerGene = arrayfun(@(k) join(pathway(k, pathway(k, :) ~= ""), ","), ...
    (1:size(pathway, 1))', 'UniformOutput', false);
pathwayPerGene = append(gwasSingleGene.singleGene(seq), ": ", string(pathwayPerGene));

gwasTableGo = [gwasSingleGene(seq, :), array2table(pathwayIds, "VariableNames", pathwaysGeneral)];
pathwayColumns = find(contains(string(gwasTableGo.Properties.VariableNames), pathwaysGeneral));

% Collapse to one row per locus (index SNP)
[lociUnique, ia2] = unique(gwasTableGo.topindex);
nLoci = numel(lociUnique);
genesPerLocus = strings(nLoci, 1);
goTermsPerLocus = strings(nLoci, 1);
pathwayNamesPerLocus = strings(nLoci, 1);
pathwaysPerLocus = zeros(nLoci, nPathways);
for gg = 1:nLoci
    rows = find(strcmp(gwasTableGo.topindex, lociUnique(gg)));
    genesPerLocus(gg) = join(gwasTableGo.singleGene(rows), ",");
    goTermsPerLocus(gg) = join(goTermsCombined(rows), ";");
    pathwayNamesPerLocus(gg) = join(pathwayPerGene(rows), ";");
    pathwaysPerLocus(gg, :) = any(logical(table2array(gwasTableGo(rows, pathwayColumns))), 1);
end

gwasTableGoUnique = gwasTableGo(ia2, setdiff(1:size(gwasTableGo, 2), pathwayColumns));
pathwaysPerLocus = array2table(pathwaysPerLocus, "VariableNames", pathwaysGeneral);
pathway_aging = pathwaysPerLocus.senescence | pathwaysPerLocus.("reactive oxygen") | ...
    pathwaysPerLocus.("genome maintenance");
genes_each_position = genesPerLocus;
GO_terms_each_position = goTermsPerLocus;
pathway_names_included_each_position = pathwayNamesPerLocus;
pathwaysPerLocus = [array2table(genes_each_position), array2table(GO_terms_each_position), ...
    array2table(pathway_names_included_each_position), pathwaysPerLocus, array2table(pathway_aging)];
gwasTableGoUnique = [gwasTableGoUnique(:, 2:end), pathwaysPerLocus];   % drop singleGene

writetable(gwasTableGo, fullfile(cfg.outputDir, "GWAS_table_GO.csv"));
writetable(gwasTableGoUnique, fullfile(cfg.outputDir, "GWAS_table_GO_unique.csv"));
end
