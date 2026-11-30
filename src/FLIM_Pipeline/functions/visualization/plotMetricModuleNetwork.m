function [figHandle, canonicalA] = plotMetricModuleNetwork(A, communities, metricNames)
%PLOTMETRICMODULENETWORK Network diagram of the metric-correlation graph
%(from COMPUTEMETRICMODULES), nodes colored by module membership, edge
%width proportional to |correlation|.
%
%   FIGHANDLE = PLOTMETRICMODULENETWORK(A, COMMUNITIES, METRICNAMES)
%   [FIGHANDLE, CANONICALA] = PLOTMETRICMODULENETWORK(...)
%
%   INPUTS
%     A           - nMetrics x nMetrics adjacency (COMPUTEMETRICMODULES's
%                   result.A - abs(corr), zero diagonal, already
%                   thresholded).
%     communities - nMetrics x 1, module ID per metric
%                   (COMPUTEMETRICMODULES's result.communities).
%     metricNames - 1 x nMetrics cellstr, node labels.
%
%   OUTPUT
%     figHandle - handle to the created figure. NOT saved to disk here -
%                 matches this pipeline's existing visualization
%                 convention; the caller saves it.
%     canonicalA - (optional) exact symmetric, zero-diagonal adjacency
%                  used to construct the graph.  This is returned for
%                  auditability and deterministic testing; callers that
%                  only need the figure can continue requesting one
%                  output.
%
%   Uses MATLAB's built-in graph/plot(graph(...)) - base MATLAB, no extra
%   toolbox required (confirmed available via real execution on this
%   machine, not assumed - see the clustering plan's "Verified facts").
%
%   See also COMPUTEMETRICMODULES, GREEDYMODULARITYCOMMUNITIES.

% graph(A) checks symmetry exactly rather than within a floating-point
% tolerance.  A matrix assembled by a custom correlation/thresholding
% path can therefore fail here even when it is scientifically equivalent
% to a symmetric graph.  Canonicalize explicitly at this visualization
% boundary, while rejecting malformed/negative weights instead of
% silently changing their meaning.
if ~isnumeric(A) || ~ismatrix(A) || size(A, 1) ~= size(A, 2) || isempty(A) || ...
        ~isreal(A) || any(~isfinite(A(:))) || any(A(:) < 0)
    error('plotMetricModuleNetwork:InvalidAdjacency', ...
        'A must be a non-empty, real, finite, square, nonnegative adjacency matrix.');
end

n = size(A, 1);
communities = double(communities(:));
if numel(communities) ~= n || any(~isfinite(communities)) || ...
        any(communities < 1) || any(communities ~= round(communities))
    error('plotMetricModuleNetwork:InvalidCommunities', ...
        'communities must contain one positive integer module ID per adjacency node.');
end

metricNames = cellstr(string(metricNames(:)));
if numel(metricNames) ~= n || any(strlength(string(metricNames)) == 0)
    error('plotMetricModuleNetwork:InvalidMetricNames', ...
        'metricNames must contain one non-empty name per adjacency node.');
end

% Average asymmetric entries, drop self-loops, then rebuild from one
% triangle.  The final construction is exactly symmetric (not merely
% symmetric within tolerance), which is the contract required by graph().
canonicalA = triu((double(A) + double(A).') / 2, 1);
canonicalA = canonicalA + canonicalA.';

G = graph(canonicalA, metricNames, 'omitselfloops');

figHandle = figure('Visible', 'off');
edgeWeights = G.Edges.Weight;
if isempty(edgeWeights)
    lineWidths = 1;
else
    maxWeight = max(edgeWeights, [], 'omitnan');
    if ~(maxWeight > 0)
        maxWeight = 1;
    end
    lineWidths = 1 + 4 * (edgeWeights / maxWeight);
end

plot(G, 'Layout', 'force', 'LineWidth', lineWidths, 'EdgeAlpha', 0.4, ...
    'NodeCData', communities, 'MarkerSize', 8);
colormap(gca, lines(max(communities)));
colorbar;
title('Metric-correlation module network');

end
