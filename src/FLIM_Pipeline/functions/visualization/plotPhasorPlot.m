function fig = plotPhasorPlot(g, s, groupIDs, varargin)
%PLOTPHASORPLOT Phasor (g,s) scatter on the universal semicircle, colored
%by experimental condition group - Workstream 2 of the FLIM pipeline
%expansion.
%
%   FIG = PLOTPHASORPLOT(G, S, GROUPIDS)
%   FIG = PLOTPHASORPLOT(..., 'ReferenceMonoLifetimes_ns', vec, ...
%       'LaserRepRateMHz', scalar, 'Title', str)
%
%   INPUTS
%       g, s      - nCells x 1 (or 1 x nCells) phasor coordinates (see
%                   COMPUTEPHASORCOORDINATES.m).
%       groupIDs  - nCells x 1 cellstr (or string), condition-group ID
%                   per cell.
%
%   Name-Value pairs:
%       'ReferenceMonoLifetimes_ns' - single-exponential reference
%           lifetimes [ns] to overlay as markers on the universal
%           semicircle (requires 'LaserRepRateMHz' to place them).
%           Default: [] (no reference markers).
%       'LaserRepRateMHz' - scalar, needed to place reference markers.
%       'Title' - figure title. Default 'Phasor plot'.
%
%   OUTPUT
%       fig - handle to the created figure. NOT saved to disk here -
%             matches this pipeline's existing visualization convention;
%             the caller saves it.
%
%   Design: reuses GENERATEPUBLICATIONFIGURE.m's colorblind-safe
%   Okabe-Ito palette (blue/orange) for up to 2 groups, extending with
%   MATLAB's `lines` colormap for additional groups.
%
%   See also COMPUTEPHASORCOORDINATES, RUNPHASORANALYSIS.

p = inputParser;
addParameter(p, 'ReferenceMonoLifetimes_ns', [], @isnumeric);
addParameter(p, 'LaserRepRateMHz', [], @(x) isnumeric(x) || isempty(x));
addParameter(p, 'Title', 'Phasor plot', @(x) ischar(x) || isstring(x));
parse(p, varargin{:});
referenceLifetimes = p.Results.ReferenceMonoLifetimes_ns;
laserRepRateMHz = p.Results.LaserRepRateMHz;
titleStr = char(p.Results.Title);

g = g(:);
s = s(:);
groupIDs = cellstr(groupIDs);
uGroups = unique(groupIDs, 'stable');
nGroups = numel(uGroups);

% Okabe-Ito blue/orange (same as GENERATEPUBLICATIONFIGURE.m) for the
% first two groups; MATLAB's `lines` colormap fills in any additional
% groups beyond that, so this remains well-defined for >2 groups too.
baseColors = [0, 0.4471, 0.6980; 0.9020, 0.6235, 0];
if nGroups > size(baseColors, 1)
    baseColors = [baseColors; lines(nGroups - size(baseColors, 1))];
end

fig = figure('Color', 'white', 'Visible', 'off');
try
    fig.Theme = 'light';
catch
    % Theme property not available in this MATLAB release.
end
ax = axes(fig, 'Color', 'white', 'XColor', 'black', 'YColor', 'black');
hold(ax, 'on');

% Universal semicircle.
gCircle = linspace(0, 1, 200);
sCircle = sqrt(gCircle .* (1 - gCircle));
plot(ax, gCircle, sCircle, 'Color', [0.5, 0.5, 0.5], 'LineWidth', 1);

for i = 1:nGroups
    mask = strcmp(groupIDs, uGroups{i});
    scatter(ax, g(mask), s(mask), 20, baseColors(i, :), 'filled', ...
        'MarkerFaceAlpha', 0.5, 'MarkerEdgeColor', 'none', 'DisplayName', uGroups{i});
end

if ~isempty(referenceLifetimes) && ~isempty(laserRepRateMHz)
    [gRef, sRef] = computePhasorReferenceCoordinates(referenceLifetimes, laserRepRateMHz);
    scatter(ax, gRef, sRef, 80, 'k', 'x', 'LineWidth', 2, 'DisplayName', 'Reference lifetimes');
    for i = 1:numel(referenceLifetimes)
        text(ax, gRef(i), sRef(i), sprintf('  %.2g ns', referenceLifetimes(i)), ...
            'Color', 'black', 'FontSize', 9);
    end
end

axis(ax, 'equal');
ax.XLim = [-0.05, 1.05];
ax.YLim = [-0.05, 0.65];
xlabel(ax, 'g', 'Color', 'black');
ylabel(ax, 's', 'Color', 'black');
title(ax, titleStr, 'Interpreter', 'none', 'FontWeight', 'normal', 'Color', 'black');
legend(ax, 'Location', 'bestoutside', 'TextColor', 'black');
box(ax, 'off');
ax.TickDir = 'out';
ax.FontSize = 11;

hold(ax, 'off');

end
