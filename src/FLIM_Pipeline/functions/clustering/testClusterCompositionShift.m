function result = testClusterCompositionShift(clusterLabels, cellInfo, config)
%TESTCLUSTERCOMPOSITIONSHIFT Does cluster (phenotype) composition differ
%between experimental groups? Tier A of the clustering plan.
%
%   RESULT = TESTCLUSTERCOMPOSITIONSHIFT(CLUSTERLABELS, CELLINFO, CONFIG)
%
%   Computes TWO tests, both returned and both explicitly labeled:
%     - result.cellLevel  - EXPLORATORY ONLY, pseudoreplicated (treats
%                            every cell as an independent observation,
%                            pooled across all of a group's images) - a
%                            chi-square test of independence on the
%                            cluster x group contingency table. Flagged in
%                            both the returned struct (.warning) and via a
%                            logged pipeline warning, matching this
%                            engagement's existing disclosure standard for
%                            cell-level statistics (see
%                            getDefaultConfig.m's config.stats.statisticalUnit
%                            doc).
%     - result.imageLevel - THE VALID TEST. For each cluster k, the
%                            per-IMAGE proportion of that image's cells
%                            falling in cluster k is computed (one value
%                            per image), then every cluster's per-image
%                            proportion "variable" is run through
%                            RUNSTATISTICALANALYSIS.m (which itself calls
%                            the validated RUNGROUPCOMPARISON.m decision
%                            tree per (cluster, condition-pair) plus
%                            multiple-comparison correction across all
%                            clusters together) - reused, not
%                            reimplemented.
%
%   INPUTS
%       clusterLabels - nCells x 1, from CLUSTERCELLPHENOTYPES (labels
%                       1..k, contiguous).
%       cellInfo      - table aligned row-for-row with clusterLabels (see
%                       BUILDMETRICMATRIX): ImageLabel, CellID, GroupID.
%       config        - full pipeline config struct (uses config.stats.*
%                       via runStatisticalAnalysis/runGroupComparison,
%                       and config.output.verbose via logMessage).
%
%   See also CLUSTERCELLPHENOTYPES, RUNSTATISTICALANALYSIS,
%   RUNGROUPCOMPARISON, CALCULATEGROUPMEANS.

imageLabels = cellstr(cellInfo.ImageLabel);
groupIDs = cellstr(cellInfo.GroupID);
kClusters = max(clusterLabels);

%% --- Cell-level (exploratory, pseudoreplicated) chi-square test ---------
logMessage(config, 'warning', 'testClusterCompositionShift:PseudoreplicatedCellLevelTest', ...
    ['The cell-level cluster-composition chi-square test pools every cell as an ' ...
     'independent observation across all of a group''s images (pseudoreplicated) - ' ...
     'exploratory only, NOT valid for a confirmatory claim. Use result.imageLevel instead.']);

[uClusters, ~, cIdx] = unique(clusterLabels);
[uGroupsAll, ~, gIdx] = unique(groupIDs);
counts = accumarray([cIdx, gIdx], 1, [numel(uClusters), numel(uGroupsAll)]);
rowSums = sum(counts, 2);
colSums = sum(counts, 1);
total = sum(counts(:));
expected = rowSums * colSums / max(total, 1);
df = (numel(uClusters) - 1) * (numel(uGroupsAll) - 1);
nonZeroExpected = expected(:) > 0;
chi2stat = sum((counts(nonZeroExpected) - expected(nonZeroExpected)).^2 ./ expected(nonZeroExpected));
if df > 0 && total > 0
    pValue = 1 - chi2cdf(chi2stat, df);
else
    pValue = NaN;
end

cellLevel = struct();
cellLevel.contingencyTable = array2table(counts, ...
    'RowNames', arrayfun(@(c) sprintf('Cluster%d', c), uClusters, 'UniformOutput', false), ...
    'VariableNames', matlab.lang.makeValidName(uGroupsAll));
cellLevel.chi2stat = chi2stat;
cellLevel.df = df;
cellLevel.pValue = pValue;
cellLevel.warning = ['EXPLORATORY ONLY - pseudoreplicated (cells are not independent ' ...
    'observations within an image). Do not use for a confirmatory claim; see imageLevel.'];

%% --- Image-level (valid) per-cluster proportion test ---------------------
[uImages, ~, imgIdx] = unique(imageLabels, 'stable');
nImages = numel(uImages);
clusterVarNames = arrayfun(@(c) sprintf('Cluster%d_Proportion', c), (1:kClusters)', 'UniformOutput', false);

proportions = zeros(nImages, kClusters);
imageGroup = cell(nImages, 1);
for im = 1:nImages
    rowsHere = (imgIdx == im);
    imageGroup{im} = groupIDs{find(rowsHere, 1)};
    nHere = sum(rowsHere);
    labelsHere = clusterLabels(rowsHere);
    for c = 1:kClusters
        proportions(im, c) = sum(labelsHere == c) / nHere;
    end
end

propTable = array2table(proportions, 'VariableNames', clusterVarNames);
[propGroupedTable, ~] = calculateGroupMeans(propTable, imageGroup, {});

if height(propGroupedTable) >= 2
    imageLevel = runStatisticalAnalysis(propGroupedTable, clusterVarNames, config);
else
    imageLevel = struct('meta', struct('note', ...
        'Fewer than 2 condition groups available at the image level - composition-shift test skipped.'));
end
imageLevel.clusterVarNames = clusterVarNames;
imageLevel.imageLabels = uImages;
imageLevel.proportions = proportions;

result = struct();
result.cellLevel = cellLevel;
result.imageLevel = imageLevel;

end
