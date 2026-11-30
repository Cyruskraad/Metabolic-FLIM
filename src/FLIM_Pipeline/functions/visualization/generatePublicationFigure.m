function figHandle = generatePublicationFigure(controlData, treatmentData, stats, varName, varargin)
%GENERATEPUBLICATIONFIGURE Journal-style control-vs-treatment comparison figure.
%
%   figHandle = generatePublicationFigure(controlData, treatmentData, stats, varName)
%   figHandle = generatePublicationFigure(..., 'ControlLabel', str, ...
%       'TreatmentLabel', str, 'YLabel', str)
%
%   Renders a boxplot-with-jittered-points comparison of CONTROLDATA vs.
%   TREATMENTDATA for one variable, annotated with the significance result
%   from STATS (the output struct of RUNGROUPCOMPARISON.m for this
%   variable/pair) - a standalone, drop-in-ready manuscript figure, not a
%   QC/diagnostic overlay like the rest of functions/visualization/.
%
%   This function is STANDALONE and NOT called automatically by
%   RUN_FLIM_ANALYSIS.m - call it yourself, per variable/pair you want a
%   figure for, using the raw group data (from GROUPEDTABLE, see
%   CALCULATEGROUPMEANS.m) and the matching STATS struct (from
%   RUNGROUPCOMPARISON.m or the .(variable).(pair) entries of
%   RUNSTATISTICALANALYSIS.m's output). See README.md's "Custom or
%   fallback segmentation" section's sibling topic for a worked example -
%   also documented directly in README.md under this function's own
%   heading.
%
%   Inputs:
%       controlData    - numeric vector, raw per-sample/per-cell control-
%                        group values for this variable (may contain NaN
%                        - NaNs are dropped before plotting).
%       treatmentData  - numeric vector, same for the treatment group.
%       stats          - struct from RUNGROUPCOMPARISON.m for this exact
%                        (variable, pair) - uses .testsPerformed,
%                        .isSignificant, .significanceStars, .pValue,
%                        .testUsed. Pass [] or a struct with
%                        .testsPerformed = false to render the figure
%                        without any significance annotation.
%       varName        - string/char, the variable's name (used as the
%                        default Y-axis label and in the figure title).
%
%   Name-Value pairs:
%       'ControlLabel'   - x-axis label for the control group. Default 'Control'.
%       'TreatmentLabel' - x-axis label for the treatment group. Default 'Treatment'.
%       'YLabel'         - y-axis label. Default: VARNAME with underscores
%                          replaced by spaces.
%       'JitterSeed'     - finite nonnegative integer seed used by a local
%                          random stream for point jitter. Default 42.
%                          Identical inputs/seed reproduce identical point
%                          locations without changing MATLAB's global RNG.
%
%   Output:
%       figHandle - handle to the created figure (Visible 'off' by
%                   default is NOT set here - unlike this pipeline's QC
%                   overlays, a publication figure is normally something
%                   you want to look at immediately; set
%                   figHandle.Visible='off' yourself before saving in a
%                   batch context if you don't want it to pop up). This
%                   function does NOT save the figure to disk - call
%                   EXPORTGRAPHICS or SAVEAS yourself with the format/
%                   resolution your target journal requires.
%
%   Design: colorblind-safe colors (Okabe-Ito palette: blue #0072B2 for
%   control, orange #E69F00 for treatment), a boxplot (median/IQR/
%   whiskers) with individual data points jittered on top so the reader
%   can see the real sample distribution (not just summary statistics),
%   a significance bracket with stars when STATS.isSignificant is true,
%   and clean, minimal journal-style axes (no chart-junk gridlines/box
%   border).
%
%   See also RUNGROUPCOMPARISON, CALCULATEGROUPMEANS.

p = inputParser;
addParameter(p, 'ControlLabel', 'Control', @(x) ischar(x) || isstring(x));
addParameter(p, 'TreatmentLabel', 'Treatment', @(x) ischar(x) || isstring(x));
addParameter(p, 'YLabel', '', @(x) ischar(x) || isstring(x));
addParameter(p, 'JitterSeed', 42, @(x) isnumeric(x) && isreal(x) && ...
    isscalar(x) && isfinite(x) && x >= 0 && x == fix(x));
parse(p, varargin{:});
controlLabel = char(p.Results.ControlLabel);
treatmentLabel = char(p.Results.TreatmentLabel);
yLabelStr = char(p.Results.YLabel);
if isempty(yLabelStr)
    yLabelStr = strrep(char(varName), '_', ' ');
end

controlData = controlData(~isnan(controlData));
treatmentData = treatmentData(~isnan(treatmentData));

controlColor = [0, 0.4471, 0.6980];     % Okabe-Ito blue
treatmentColor = [0.9020, 0.6235, 0];   % Okabe-Ito orange
jitterStream = RandStream('mt19937ar', 'Seed', double(p.Results.JitterSeed));

% Explicit light-theme colors on both the figure AND the axes (BUG FIX,
% found via real execution): setting only the figure's 'Color' is not
% enough - MATLAB's dark theme (the default in headless/-batch sessions
% in some environments) still renders the axes background, tick labels,
% and text dark, silently producing a dark-background export ill-suited
% for a manuscript figure. Every color-bearing property is set
% explicitly here so the output is light-themed regardless of the
% session's default theme.
figHandle = figure('Color', 'white');
try
    figHandle.Theme = 'light';
catch
    % Theme property not available in this MATLAB release - the explicit
    % per-object color settings below are sufficient on their own.
end
ax = axes(figHandle, 'Color', 'white', 'XColor', 'black', 'YColor', 'black');
hold(ax, 'on');

groupVec = [ones(numel(controlData), 1); 2 * ones(numel(treatmentData), 1)];
valueVec = [controlData(:); treatmentData(:)];

bc = boxchart(ax, groupVec, valueVec, 'BoxWidth', 0.5, 'MarkerStyle', 'none');
bc.BoxFaceColor = [0.6, 0.6, 0.6];
bc.BoxFaceAlpha = 0.3;

jitterWidth = 0.12;
if ~isempty(controlData)
    xJitter = 1 + (rand(jitterStream, size(controlData)) - 0.5) * 2 * jitterWidth;
    scatter(ax, xJitter, controlData, 24, controlColor, 'filled', ...
        'MarkerFaceAlpha', 0.6, 'MarkerEdgeColor', 'none');
end
if ~isempty(treatmentData)
    xJitter = 2 + (rand(jitterStream, size(treatmentData)) - 0.5) * 2 * jitterWidth;
    scatter(ax, xJitter, treatmentData, 24, treatmentColor, 'filled', ...
        'MarkerFaceAlpha', 0.6, 'MarkerEdgeColor', 'none');
end

ax.XTick = [1, 2];
ax.XTickLabel = {controlLabel, treatmentLabel};
ax.XLim = [0.5, 2.5];
ylabel(ax, yLabelStr, 'Interpreter', 'none', 'Color', 'black');
title(ax, strrep(char(varName), '_', ' '), 'Interpreter', 'none', ...
    'FontWeight', 'normal', 'Color', 'black');
box(ax, 'off');
ax.TickDir = 'out';
ax.FontSize = 11;
ax.LineWidth = 1;

% ---- Significance annotation (only when a real test was performed) ----
if ~isempty(stats) && isfield(stats, 'testsPerformed') && stats.testsPerformed && ...
        isfield(stats, 'isSignificant') && stats.isSignificant
    yMax = max(valueVec);
    yMin = min(valueVec);
    yRange = max(yMax - yMin, eps);
    barY = yMax + 0.08 * yRange;
    textY = barY + 0.03 * yRange;
    plot(ax, [1, 1, 2, 2], [barY, barY + 0.02*yRange, barY + 0.02*yRange, barY], ...
        'k-', 'LineWidth', 1);
    starsOrP = stats.significanceStars;
    if isempty(starsOrP)
        starsOrP = sprintf('p = %.3g', stats.pValue);
    end
    text(ax, 1.5, textY, starsOrP, 'HorizontalAlignment', 'center', ...
        'FontSize', 13, 'FontWeight', 'bold', 'Color', 'black');
    ax.YLim(2) = textY + 0.08 * yRange;
end

hold(ax, 'off');

end
