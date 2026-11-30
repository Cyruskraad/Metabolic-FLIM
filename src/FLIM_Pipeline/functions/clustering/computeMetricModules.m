function result = computeMetricModules(X, metricNames, config)
%COMPUTEMETRICMODULES Metric-correlation "modularity" network analysis -
%groups co-varying metrics into modules (WGCNA-style), Tier B of the
%clustering plan.
%
%   RESULT = COMPUTEMETRICMODULES(X, METRICNAMES, CONFIG)
%
%   INPUTS
%       X           - nCells x nMetrics, z-score standardized (see
%                      BUILDMETRICMATRIX). Correlations are computed
%                      between COLUMNS (metrics), so standardization
%                      doesn't change the result (Pearson/Spearman
%                      correlation is scale/location-invariant) - X is
%                      accepted rather than Xoriginal purely so callers
%                      don't have to hold both matrices just for this
%                      step.
%       metricNames - 1 x nMetrics cellstr.
%       config      - full pipeline config struct. Uses
%                      config.clustering.moduleCorrelationMethod/
%                      .moduleEdgeThreshold/.moduleMinSize - see
%                      getDefaultConfig.m for each field's CATEGORY C
%                      rationale.
%
%   OUTPUT (RESULT struct)
%       corrMat            - nMetrics x nMetrics correlation matrix
%                             (signed, config.clustering.moduleCorrelationMethod).
%       A                  - nMetrics x nMetrics adjacency actually fed to
%                             community detection: abs(corrMat), zero
%                             diagonal, thresholded by
%                             config.clustering.moduleEdgeThreshold if >0.
%       communities        - nMetrics x 1, module ID per metric.
%       Q                  - modularity of the returned partition.
%       moduleTable         - table, one row per metric: MetricName,
%                             ModuleID, ModuleSize, IsReportable (true iff
%                             ModuleSize >= config.clustering.moduleMinSize).
%       moduleEigenscores  - nCells x nReportableModules matrix. For each
%                             module with >= moduleMinSize metrics (a
%                             WGCNA-style "module eigengene"), the first
%                             PCA score per cell, restricted to that
%                             module's own metric columns of X - lets a
%                             module be tested/plotted like any other
%                             metric. Modules smaller than moduleMinSize
%                             are still assigned in moduleTable (flagged
%                             IsReportable=false) but do NOT get an
%                             eigenscore column - too small to summarize
%                             as a meaningful biological module.
%       moduleEigenscoreIDs - 1 x nReportableModules, the ModuleID each
%                             moduleEigenscores column corresponds to.
%
%   See also GREEDYMODULARITYCOMMUNITIES, TESTMODULEGROUPDIFFERENCES,
%   PLOTMETRICMODULENETWORK, GETDEFAULTCONFIG.

cc = config.clustering;

corrMat = corr(X, 'Type', cc.moduleCorrelationMethod);

n = size(corrMat, 1);
A = abs(corrMat);
A(~isfinite(A)) = 0; % undefined correlations (for example constant metrics) are absent edges
A(1:n+1:end) = 0; % zero diagonal
A = (A + A') / 2; % defensive symmetrization against floating-point asymmetry before community detection

if cc.moduleEdgeThreshold > 0
    A(A < cc.moduleEdgeThreshold) = 0;
end

[communities, Q] = greedyModularityCommunities(A);

moduleSize = accumarray(communities, 1);
moduleSizePerMetric = moduleSize(communities);
isReportable = moduleSizePerMetric >= cc.moduleMinSize;

moduleTable = table(metricNames(:), communities, moduleSizePerMetric, isReportable, ...
    'VariableNames', {'MetricName', 'ModuleID', 'ModuleSize', 'IsReportable'});

reportableModuleIDs = unique(communities(isReportable));
nReportable = numel(reportableModuleIDs);
moduleEigenscores = zeros(size(X, 1), nReportable);
for idx = 1:nReportable
    moduleID = reportableModuleIDs(idx);
    moduleCols = (communities == moduleID);
    [~, score] = pca(X(:, moduleCols));
    moduleEigenscores(:, idx) = score(:, 1);
end

result = struct();
result.corrMat = corrMat;
result.A = A;
result.communities = communities;
result.Q = Q;
result.moduleTable = moduleTable;
result.moduleEigenscores = moduleEigenscores;
result.moduleEigenscoreIDs = reportableModuleIDs(:)';

end
