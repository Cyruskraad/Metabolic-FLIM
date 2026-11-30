function fig = plotFeatureImportance(metricNames, importance, varargin)
%PLOTFEATUREIMPORTANCE Descending-sorted bar chart of classifier feature
%importance - Workstream 4 of the FLIM pipeline expansion.
%
%   FIG = PLOTFEATUREIMPORTANCE(METRICNAMES, IMPORTANCE)
%   FIG = PLOTFEATUREIMPORTANCE(..., 'TopN', n, 'Title', str)
%
%   INPUTS
%       metricNames - 1 x nMetrics cellstr.
%       importance  - 1 x nMetrics numeric, aligned to metricNames (see
%                     TRAINCELLPHENOTYPECLASSIFIER.m's result.featureImportance).
%
%   Name-Value pairs:
%       'TopN'  - show only the TopN highest-importance metrics. Default:
%                 all.
%       'Title' - figure title. Default 'Feature importance'.
%
%   OUTPUT
%       fig - handle to the created figure. NOT saved to disk here -
%             matches this pipeline's existing visualization convention;
%             the caller saves it.
%
%   See also TRAINCELLPHENOTYPECLASSIFIER, RUNCELLPHENOTYPECLASSIFICATION.

p = inputParser;
addParameter(p, 'TopN', [], @(x) isempty(x) || (isnumeric(x) && isscalar(x)));
addParameter(p, 'Title', 'Feature importance', @(x) ischar(x) || isstring(x));
parse(p, varargin{:});
topN = p.Results.TopN;
titleStr = char(p.Results.Title);

[sortedImportance, order] = sort(importance(:), 'descend');
sortedNames = metricNames(order);

if ~isempty(topN) && topN < numel(sortedImportance)
    sortedImportance = sortedImportance(1:topN);
    sortedNames = sortedNames(1:topN);
end

fig = figure('Color', 'white', 'Visible', 'off');
try
    fig.Theme = 'light';
catch
    % Theme property not available in this MATLAB release.
end
ax = axes(fig, 'Color', 'white', 'XColor', 'black', 'YColor', 'black');

barh(ax, sortedImportance, 'FaceColor', [0, 0.4471, 0.6980]);
ax.YTick = 1:numel(sortedNames);
ax.YTickLabel = strrep(sortedNames, '_', ' ');
ax.YDir = 'reverse';
xlabel(ax, 'Importance', 'Color', 'black');
title(ax, titleStr, 'Interpreter', 'none', 'FontWeight', 'normal', 'Color', 'black');
box(ax, 'off');
ax.TickDir = 'out';
ax.FontSize = 9;

end
