function result = testModuleGroupDifferences(moduleEigenscores, cellInfo, config)
%TESTMODULEGROUPDIFFERENCES Do metric-module eigenscores differ between
%experimental groups? Tier B of the clustering plan.
%
%   RESULT = TESTMODULEGROUPDIFFERENCES(MODULEEIGENSCORES, CELLINFO, CONFIG)
%
%   Aggregates each module's per-cell eigenscore to one value per IMAGE
%   (mean of that image's own cells - the same non-pseudoreplication
%   pattern already used elsewhere in this pipeline, e.g.
%   run_flim_analysis.m's selectable statistical-unit path),
%   then runs every module's per-image vector through
%   RUNSTATISTICALANALYSIS.m (reused, not reimplemented) treating each
%   module's eigenscore as an ordinary metric - same validated
%   Shapiro-Wilk/Levene/Welch-or-Mann-Whitney decision tree and the same
%   BH-FDR (or configured) multiple-comparison correction applied jointly
%   across every module.
%
%   INPUTS
%       moduleEigenscores - nCells x nReportableModules, from
%                           COMPUTEMETRICMODULES.
%       cellInfo          - table aligned row-for-row with
%                           moduleEigenscores (see BUILDMETRICMATRIX):
%                           ImageLabel, CellID, GroupID.
%       config             - full pipeline config struct (uses
%                           config.stats.* via runStatisticalAnalysis).
%
%   OUTPUT (RESULT struct)
%       Same shape RUNSTATISTICALANALYSIS.m itself produces (one field
%       per module name, results.(module).(conditionPair) = stats; plus
%       results.meta), so it can be reported identically, PLUS:
%       moduleNames   - the module-name -> field-name mapping used
%                       ('Module1'..'ModuleN', in moduleEigenscores column
%                       order - see COMPUTEMETRICMODULES's
%                       moduleEigenscoreIDs for the corresponding real
%                       ModuleID).
%       perImageTable - the per-image (pre-condition-grouping) module
%                       eigenscore table, for inspection/plotting.
%
%   See also COMPUTEMETRICMODULES, RUNSTATISTICALANALYSIS,
%   CALCULATEGROUPMEANS.

nModules = size(moduleEigenscores, 2);
moduleNames = arrayfun(@(m) sprintf('Module%d', m), 1:nModules, 'UniformOutput', false);

eigenTable = array2table(moduleEigenscores, 'VariableNames', moduleNames);
imageLabels = cellstr(cellInfo.ImageLabel);

% Step 1: per-cell -> per-image (mean of that image's own cells).
[~, perImageTable] = calculateGroupMeans(eigenTable, imageLabels, {});

% Step 2: per-image -> per-condition-group, via a label->group map built
% from ANY one representative cell per image (every cell of a given image
% shares the same GroupID by construction - see BUILDMETRICMATRIX).
[uniqueLabels, ia] = unique(imageLabels, 'stable');
uniqueGroups = cellInfo.GroupID(ia);
labelToGroup = containers.Map(uniqueLabels, uniqueGroups);
perImageGroupIDs = cellfun(@(lbl) labelToGroup(lbl), perImageTable.Properties.RowNames, 'UniformOutput', false);

[statsGroupedTable, ~] = calculateGroupMeans(perImageTable, perImageGroupIDs, {});

if height(statsGroupedTable) >= 2 && nModules > 0
    result = runStatisticalAnalysis(statsGroupedTable, moduleNames, config);
else
    result = struct('meta', struct('note', ...
        'Fewer than 2 condition groups (or no reportable modules) available - module group-difference test skipped.'));
end
result.moduleNames = moduleNames;
result.perImageTable = perImageTable;

end
