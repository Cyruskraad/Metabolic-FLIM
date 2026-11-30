function result = clusterCellPhenotypes(X, Xoriginal, metricNames, config)
%CLUSTERCELLPHENOTYPES Unsupervised metabolic-phenotype clustering of cells.
%
%   RESULT = CLUSTERCELLPHENOTYPES(X, XORIGINAL, METRICNAMES, CONFIG)
%
%   Tier A of the clustering plan: clusters cells (rows of X) into
%   metabolic phenotypes, auto-selecting the number of clusters K unless
%   CONFIG.CLUSTERING.FORCEDK is set, and reports each cluster's profile
%   in ORIGINAL (not standardized) units for biological interpretability.
%
%   INPUTS
%       X           - nCells x nMetrics, z-score standardized (see
%                      BUILDMETRICMATRIX).
%       Xoriginal   - nCells x nMetrics, same rows/columns as X, in
%                      original biological units.
%       metricNames - 1 x nMetrics cellstr.
%       config      - full pipeline config struct. Uses
%                      config.clustering.method/.kRange/.criterion/
%                      .forcedK/.randomSeed/.embeddingMethod - see
%                      getDefaultConfig.m for each field's CATEGORY C
%                      rationale.
%
%   OUTPUT (RESULT struct)
%       labels             - nCells x 1, cluster ID per cell (1..k,
%                             contiguous).
%       k                  - number of clusters actually fit.
%       method             - clustering method actually used (echoed from
%                             config, for traceability).
%       criterion          - evalclusters criterion used (echoed).
%       inspectedK         - the effective candidate K values evalclusters
%                             considered ([] if forcedK was used - no
%                             K-selection search ran). Automatic search is
%                             bounded to K <= nCells-1 because an
%                             all-singleton partition has no within-cluster
%                             dispersion for the supported criteria.
%       evalCriterionValues - criterion value per inspectedK entry ([] if
%                             forcedK was used), for a diagnostic plot.
%       requestedKRange     - configured automatic-search range.
%       effectiveKRange     - actual range passed to evalclusters (empty
%                             when forcedK is used).
%       clusterProfiles    - table, one row per cluster (RowNames
%                             "Cluster1".."ClusterK"), columns
%                             ClusterSize then every metric's MEAN in
%                             ORIGINAL units within that cluster - the
%                             biologically interpretable summary (e.g.
%                             "cluster 2 = high ORR, low FLIRR").
%       embedding2D        - nCells x 2, 2-D coordinates for plotting
%                             (PCA scores or t-SNE, per
%                             config.clustering.embeddingMethod).
%       silhouetteScores   - nCells x 1, per-cell silhouette value.
%
%   METHOD
%       K SELECTION (CATEGORY C): if config.clustering.forcedK is empty,
%       evalclusters(X, evalClustMethod, config.clustering.criterion,
%       'KList', effectiveKRange) selects K via
%       CONFIG.CLUSTERING.CRITERION after bounding the configured
%       kRange to the available observations (default 'silhouette').
%       config.clustering.method ('kmeans' |
%       'gmm' | 'hierarchical') maps to evalclusters' expected 'clust'
%       string ('kmeans' | 'gmdistribution' | 'linkage' respectively -
%       verified via real execution, not assumed, before this function
%       was written).
%       REPRODUCIBILITY: rng(config.clustering.randomSeed) is set ONCE,
%       first thing in this function - covering BOTH the K-selection
%       search (evalclusters internally re-runs kmeans/gmdistribution per
%       candidate K, which is itself randomized) AND the final fit. This
%       is a superset of the plan's literal "set immediately before
%       [final] fitting" - matches this codebase's own established
%       convention instead (see runStatisticalAnalysis.m: "rng(...) is
%       called exactly ONCE here, first thing, before any resampling
%       anywhere in the analysis") of seeding once at the very top of a
%       stage rather than only immediately before the specific step the
%       plan called out, since leaving K-selection unseeded would make
%       even the CHOSEN K non-reproducible run to run, not just the final
%       label assignment.
%       FINAL FIT: kmeans uses 'Replicates',5 (CATEGORY C - guards
%       against a single bad local optimum; not specified by the plan,
%       disclosed here) with 'Distance','sqeuclidean' (kmeans' own
%       default - not a chosen deviation). gmm uses fitgmdist(X,k) then
%       cluster(gm,X). hierarchical uses clusterdata(X,'maxclust',k)
%       (linkage+cluster internally, MATLAB's own defaults).
%       EMBEDDING: 'pca' (default, deterministic - CATEGORY C default per
%       the plan) takes the first 2 PCA score columns of X; 'tsne' is the
%       documented opt-in alternative (non-deterministic, slower).
%       gmm ALSO uses 'RegularizationValue',1e-6 (CATEGORY C - a small,
%       standard covariance-matrix regularizer; guards against a singular
%       covariance estimate when a cluster's cells are near-collinear on
%       some metric, which would otherwise throw and abort the whole
%       analysis rather than fit).
%
%   See also BUILDMETRICMATRIX, TESTCLUSTERCOMPOSITIONSHIFT,
%   PLOTCELLPHENOTYPECLUSTERS, GETDEFAULTCONFIG.

cc = config.clustering;

nObservations = size(X, 1);
if nObservations < 2
    error('clusterCellPhenotypes:TooFewObservations', ...
        'At least two finite observations are required for clustering (got %d).', nObservations);
end

if size(X, 2) < 1 || ~isequal(size(X), size(Xoriginal))
    error('clusterCellPhenotypes:InputSizeMismatch', ...
        'X and Xoriginal must have identical non-empty row and column dimensions.');
end

if any(~isfinite(X(:))) || any(~isfinite(Xoriginal(:)))
    error('clusterCellPhenotypes:NonFiniteInput', ...
        'X and Xoriginal must contain only finite values.');
end

methodMap = struct('kmeans', 'kmeans', 'gmm', 'gmdistribution', 'hierarchical', 'linkage');
if ~isfield(methodMap, cc.method)
    error('clusterCellPhenotypes:InvalidMethod', ...
        'config.clustering.method must be ''kmeans'', ''gmm'', or ''hierarchical'' (got "%s").', char(cc.method));
end
evalClustMethod = methodMap.(cc.method);

% Seed ONCE, before any randomized step this function performs (K-search
% AND final fit) - see METHOD note above.
rng(cc.randomSeed);

kMin = cc.kRange(1);
kMax = cc.kRange(2);
requestedKRange = [kMin, kMax];
effectiveKRange = [];

if isempty(cc.forcedK)
    % Restrict only automatic candidates.  K > n is impossible, and
    % K == n leaves no within-cluster pair for the validity criteria used
    % by evalclusters.  Keep requestedKRange in the result so this
    % small-data correction is explicit rather than silently changing a
    % saved analysis contract.
    effectiveKMax = min(kMax, nObservations - 1);
    if effectiveKMax < kMin
        error('clusterCellPhenotypes:InsufficientObservations', ...
            ['No feasible automatic K remains after bounding the requested range [%d %d] ' ...
             'to %d observations (largest supported K is %d).'], ...
            kMin, kMax, nObservations, max(nObservations - 1, 0));
    end
    effectiveKRange = kMin:effectiveKMax;
    eva = evalclusters(X, evalClustMethod, cc.criterion, 'KList', effectiveKRange);
    k = eva.OptimalK;
    inspectedK = eva.InspectedK(:)';
    evalCriterionValues = eva.CriterionValues(:)';
else
    k = cc.forcedK;
    if ~isscalar(k) || ~isfinite(k) || k ~= round(k) || k < 2 || k > nObservations - 1
        error('clusterCellPhenotypes:InvalidForcedKForData', ...
            ['config.clustering.forcedK=%s is not feasible for %d observations. ' ...
             'Choose an integer K in [2, %d]; the requested value was not changed.'], ...
            mat2str(k), nObservations, max(nObservations - 1, 1));
    end
    inspectedK = [];
    evalCriterionValues = [];
end

switch cc.method
    case 'kmeans'
        labels = kmeans(X, k, 'Replicates', 5);
    case 'gmm'
        gm = fitgmdist(X, k, 'Replicates', 5, 'RegularizationValue', 1e-6);
        labels = cluster(gm, X);
    case 'hierarchical'
        labels = clusterdata(X, 'maxclust', k);
end
labels = double(labels(:));

% clusterdata/kmeans/cluster all already return contiguous 1..k labels in
% practice, but relabel defensively so downstream code (which indexes
% clusterProfiles rows 1..k) never silently mismatches against a
% non-contiguous label set.
[~, ~, labels] = unique(labels, 'stable');
k = max(labels);

silhouetteScores = silhouette(X, labels);

clusterSize = accumarray(labels, 1, [k, 1]);
profileMeans = zeros(k, numel(metricNames));
for c = 1:k
    profileMeans(c, :) = mean(Xoriginal(labels == c, :), 1);
end
clusterProfiles = array2table([clusterSize, profileMeans], ...
    'VariableNames', [{'ClusterSize'}, metricNames], ...
    'RowNames', arrayfun(@(c) sprintf('Cluster%d', c), (1:k)', 'UniformOutput', false));

switch cc.embeddingMethod
    case 'pca'
        [~, score] = pca(X);
        embedding2D = score(:, 1:min(2, size(score, 2)));
        if size(embedding2D, 2) < 2
            embedding2D = [embedding2D, zeros(size(embedding2D, 1), 1)];
        end
    case 'tsne'
        embedding2D = tsne(X);
    otherwise
        error('clusterCellPhenotypes:InvalidEmbeddingMethod', ...
            'config.clustering.embeddingMethod must be ''pca'' or ''tsne'' (got "%s").', char(cc.embeddingMethod));
end

result = struct();
result.labels = labels;
result.k = k;
result.method = cc.method;
result.criterion = cc.criterion;
result.inspectedK = inspectedK;
result.evalCriterionValues = evalCriterionValues;
result.requestedKRange = requestedKRange;
result.effectiveKRange = effectiveKRange;
result.clusterProfiles = clusterProfiles;
result.embedding2D = embedding2D;
result.silhouetteScores = silhouetteScores;

end
