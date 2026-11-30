function runCellPhenotypeClustering(dataTable, tableKind, groupIDs, config, outputRoot)
%RUNCELLPHENOTYPECLUSTERING Orchestrator: cell-phenotype clustering +
%metric-modularity analysis + MANOVA, wired into RUN_FLIM_ANALYSIS.m.
%
%   RUNCELLPHENOTYPECLUSTERING(DATATABLE, TABLEKIND, GROUPIDS, CONFIG, OUTPUTROOT)
%
%   Ties functions/clustering/'s pieces together in sequence
%   (BUILDMETRICMATRIX -> CLUSTERCELLPHENOTYPES + TESTCLUSTERCOMPOSITIONSHIFT
%   -> COMPUTEMETRICMODULES + TESTMODULEGROUPDIFFERENCES ->
%   RUNMULTIVARIATEGROUPTEST -> the two visualization functions), then
%   saves every artifact under OUTPUTROOT. Mirrors the existing pattern of
%   RUN_FLIM_ANALYSIS.m calling high-level orchestrators
%   (CALCULATEGROUPMEANS, RUNSTATISTICALANALYSIS) rather than wiring every
%   low-level function directly into the script.
%
%   Gated entirely behind config.clustering.enabled (default false) by
%   the caller - this function itself does not check that flag, so it can
%   also be called directly/standalone (e.g. from a saved
%   CellNetworkTable.mat/MainTable.mat, outside a full pipeline run).
%
%   INPUTS
%       dataTable  - 'highres': cellNetworkTable. 'lowres': mainTable.
%       tableKind  - 'highres' | 'lowres'.
%       groupIDs   - cellstr, aligned row-for-row with dataTable (see
%                    BUILDMETRICMATRIX's contract).
%       config     - full pipeline config struct (config.clustering.*,
%                    plus everything BUILDMETRICMATRIX/
%                    CLUSTERCELLPHENOTYPES/... themselves use).
%       outputRoot - folder to save artifacts into (created if missing).
%
%   OUTPUTS (written to outputRoot; nothing returned)
%       ClusterAssignments.mat - cellInfo, clusterResult, compositionResult,
%                                exclusionReport.
%       MetricModules.mat      - moduleResult, moduleGroupResult, manovaResult.
%       ClusteringReport.xlsx  - sheets: ClusterProfiles, ModuleTable,
%                                CompositionShift, ModuleGroupDifferences,
%                                MANOVA(_CanonicalLoadings).
%       ClusterScatter_<tableKind>.tiff - PLOTCELLPHENOTYPECLUSTERS figure
%                                (only if config.output.saveFigures).
%       ModuleNetwork_<tableKind>.tiff  - PLOTMETRICMODULENETWORK figure
%                                (only if config.output.saveFigures).
%
%   See also BUILDMETRICMATRIX, CLUSTERCELLPHENOTYPES,
%   TESTCLUSTERCOMPOSITIONSHIFT, COMPUTEMETRICMODULES,
%   TESTMODULEGROUPDIFFERENCES, RUNMULTIVARIATEGROUPTEST,
%   PLOTCELLPHENOTYPECLUSTERS, PLOTMETRICMODULENETWORK, GETDEFAULTCONFIG.

logMessage(config, 'info', 'Cell phenotype clustering (%s branch): building metric matrix...', tableKind);
[X, Xoriginal, metricNames, cellInfo, exclusionReport] = buildMetricMatrix(dataTable, tableKind, groupIDs, config);
logMessage(config, 'info', ...
    'Cell phenotype clustering: %d/%d cells retained after complete-case filtering (%.1f%% excluded).', ...
    exclusionReport.nTotalRows - exclusionReport.nExcludedRows, exclusionReport.nTotalRows, exclusionReport.percentExcluded);

if size(X, 1) < max(config.clustering.kRange(1) * 2, 4)
    logMessage(config, 'warning', 'runCellPhenotypeClustering:TooFewCells', ...
        ['Only %d cell(s) survived complete-case filtering for the %s branch - too few for a ' ...
         'meaningful clustering/modularity analysis. Skipping.'], size(X, 1), tableKind);
    return;
end

logMessage(config, 'info', 'Cell phenotype clustering: clustering %d cells across %d metrics...', size(X, 1), numel(metricNames));
clusterResult = clusterCellPhenotypes(X, Xoriginal, metricNames, config);
logMessage(config, 'info', 'Cell phenotype clustering: selected k=%d clusters.', clusterResult.k);
compositionResult = testClusterCompositionShift(clusterResult.labels, cellInfo, config);

logMessage(config, 'info', 'Metric modularity: computing metric-correlation modules...');
moduleResult = computeMetricModules(X, metricNames, config);
logMessage(config, 'info', 'Metric modularity: found %d module(s) (Q=%.3f).', max(moduleResult.communities), moduleResult.Q);
moduleGroupResult = testModuleGroupDifferences(moduleResult.moduleEigenscores, cellInfo, config);

logMessage(config, 'info', 'Running whole-panel MANOVA...');
manovaResult = runMultivariateGroupTest(X, cellInfo, config);

if ~isfolder(outputRoot)
    mkdir(outputRoot);
end

saveResults(outputRoot, 'ClusterAssignments.mat', struct( ...
    'cellInfo', cellInfo, 'clusterResult', clusterResult, 'compositionResult', compositionResult, ...
    'exclusionReport', exclusionReport));
saveResults(outputRoot, 'MetricModules.mat', struct( ...
    'moduleResult', moduleResult, 'moduleGroupResult', moduleGroupResult, 'manovaResult', manovaResult));

writeClusteringReport(outputRoot, clusterResult, moduleResult, compositionResult, moduleGroupResult, manovaResult, metricNames);

if config.output.saveFigures
    clusterFig = plotCellPhenotypeClusters(clusterResult.embedding2D, clusterResult.labels, cellInfo.GroupID);
    exportFlimFigure(clusterFig, fullfile(outputRoot, sprintf('ClusterScatter_%s.tiff', tableKind)));
    close(clusterFig);

    moduleFig = plotMetricModuleNetwork(moduleResult.A, moduleResult.communities, metricNames);
    exportFlimFigure(moduleFig, fullfile(outputRoot, sprintf('ModuleNetwork_%s.tiff', tableKind)));
    close(moduleFig);
end

logMessage(config, 'info', 'Cell phenotype clustering (%s branch) complete.', tableKind);

end

function writeClusteringReport(outputRoot, clusterResult, moduleResult, compositionResult, moduleGroupResult, manovaResult, metricNames)
%WRITECLUSTERINGREPORT Local helper: flatten every result struct above
%into human-readable sheets of ClusteringReport.xlsx, via EXPORTTABLES
%(same convention as EXPORTSTATISTICALRESULTS.m).

sheets = struct();
sheets.ClusterProfiles = clusterResult.clusterProfiles;
sheets.ModuleTable = moduleResult.moduleTable;
sheets.CompositionShift = flattenStatsResultToTable(compositionResult.imageLevel);
sheets.ModuleGroupDifferences = flattenStatsResultToTable(moduleGroupResult);

if manovaResult.testsPerformed
    nDim = numel(manovaResult.pValue);
    manovaRows = struct('Dimension', {}, 'PValue', {}, 'WilksLambda', {}, 'EigenValue', {});
    for i = 1:nDim
        manovaRows(end+1) = struct('Dimension', i, 'PValue', manovaResult.pValue(i), ...
            'WilksLambda', manovaResult.wilksLambda(i), 'EigenValue', manovaResult.eigenvalues(i)); %#ok<AGROW>
    end
    sheets.MANOVA = struct2table(manovaRows);

    nCanon = size(manovaResult.canonicalLoadings, 2);
    sheets.MANOVA_CanonicalLoadings = array2table(manovaResult.canonicalLoadings, ...
        'RowNames', metricNames, ...
        'VariableNames', arrayfun(@(c) sprintf('Canonical%d', c), 1:nCanon, 'UniformOutput', false));
else
    sheets.MANOVA = table(string(manovaResult.note), 'VariableNames', {'Note'});
end

exportTables(outputRoot, 'ClusteringReport.xlsx', sheets);

end

function summaryTable = flattenStatsResultToTable(statsResult)
%FLATTENSTATSRESULTTOTABLE Local helper: same flattening
%EXPORTSTATISTICALRESULTS.m applies to a RUNSTATISTICALANALYSIS.m-shaped
%result struct, reused here for the cluster-composition and
%module-group-difference reports (both ARE runStatisticalAnalysis output -
%see TESTCLUSTERCOMPOSITIONSHIFT.m / TESTMODULEGROUPDIFFERENCES.m).

nonVariableFields = {'meta', 'moduleNames', 'clusterVarNames', 'imageLabels', 'proportions', 'perImageTable'};

hasSkipNote = isfield(statsResult, 'meta') && isstruct(statsResult.meta) && isfield(statsResult.meta, 'note');
if hasSkipNote
    varNames = {};
else
    varNames = setdiff(fieldnames(statsResult), nonVariableFields);
end

rows = struct('Variable', {}, 'ConditionPair', {}, 'TestsPerformed', {}, 'PValue', {}, ...
    'PValueAdjusted', {}, 'IsSignificant', {}, 'EffectSize', {});
for i = 1:numel(varNames)
    if ~isstruct(statsResult.(varNames{i}))
        continue;
    end
    pairNames = fieldnames(statsResult.(varNames{i}));
    for j = 1:numel(pairNames)
        s = statsResult.(varNames{i}).(pairNames{j});
        rows(end+1) = struct('Variable', varNames{i}, 'ConditionPair', pairNames{j}, ...
            'TestsPerformed', getf(s, 'testsPerformed', false), 'PValue', getf(s, 'pValue', NaN), ...
            'PValueAdjusted', getf(s, 'pValueAdjusted', NaN), 'IsSignificant', getf(s, 'isSignificant', false), ...
            'EffectSize', getf(s, 'effectSize', NaN)); %#ok<AGROW>
    end
end

if isempty(rows)
    note = 'No comparisons available.';
    if hasSkipNote
        note = statsResult.meta.note;
    end
    summaryTable = table(string(note), 'VariableNames', {'Note'});
else
    summaryTable = struct2table(rows);
end

end

function v = getf(s, fieldName, default)
if isfield(s, fieldName) && ~isempty(s.(fieldName))
    v = s.(fieldName);
else
    v = default;
end
end
