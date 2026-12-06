function [figHandle, displayInfo] = renderLifetimeMaskFigure(tauImage_ns, masks, label, pixelSize_um, mode, policy)
%RENDERLIFETIMEMASKFIGURE Lifetime map and measurement masks of one field.
%
%   [FIG, INFO] = RENDERLIFETIMEMASKFIGURE(TAU, MASKS, LABEL, PIXELSIZE_UM,
%   MODE, POLICY) draws the saved overlay of one acquisition from the
%   NAD(P)H amplitude-weighted lifetime map and the masks used for
%   measurement. No per-channel intensity or photon-count image is drawn.
%
%   Inputs
%     TAU          - NAD(P)H tau_Av_Amp image in nanoseconds (the fitted
%                    SymPhoTime token tau_Av_Amp after unit conversion).
%     MASKS        - struct with
%                      .cellLabels  label image of the measured cells (0 =
%                                   background); required
%                      .nucleus     logical nucleus mask (high resolution)
%                      .mito        logical mitochondrial mask (high res.)
%                    Missing or empty nucleus/mito fields are not drawn.
%     LABEL        - acquisition label, used in the title only.
%     PIXELSIZE_UM - physical pixel size for the scale bar.
%     MODE         - 'lowres' (one panel: lifetime inside cells, cell
%                    outlines, edge-touching cells in magenta) or 'highres'
%                    (two panels: lifetime inside cells; masks).
%     POLICY       - struct from RESOLVEREPORTINGPOLICY (lifetimeRange_ns,
%                    lifetimeColormap).
%
%   Outputs
%     FIG  - invisible figure; RUN_FLIM_ANALYSIS saves it with
%            exportgraphics at 150 dpi and closes it.
%     INFO - struct recorded in <sample>_Overlay_display.json: what each
%            panel shows, the colour range and the masks drawn.
%
%   Pixels outside the cell mask, and non-finite lifetimes inside it, are
%   drawn dark grey. Colours use a fixed range from the configuration so
%   that a colour means the same lifetime in every field of a run.
%
%   See also RESOLVEREPORTINGPOLICY, SAVESEGMENTATIONLABELMASKS, ADDSCALEBAR.

cellLabels = double(masks.cellLabels);
if ~isequal(size(cellLabels), size(tauImage_ns))
    error('renderLifetimeMaskFigure:SizeMismatch', ...
        'The lifetime image and the cell labels must have the same size.');
end
hasNucleus = isfield(masks, 'nucleus') && ~isempty(masks.nucleus) && any(masks.nucleus(:));
hasMito = isfield(masks, 'mito') && ~isempty(masks.mito) && any(masks.mito(:));

range_ns = policy.lifetimeRange_ns;
cmap = feval(policy.lifetimeColormap, 256);
background = [0.12 0.12 0.12];
cellMask = cellLabels > 0;

lifetimeRgb = lifetimeToRgb(double(tauImage_ns), cellMask, range_ns, cmap, background);
outline = boundarymask(cellLabels) & cellMask;
edgeLabels = unique([cellLabels(1, :), cellLabels(end, :), cellLabels(:, 1)', cellLabels(:, end)']);
edgeLabels(edgeLabels == 0) = [];
edgeOutline = outline & ismember(cellLabels, edgeLabels);
nCells = numel(unique(cellLabels(cellMask)));

[rows, cols] = size(cellLabels);
tauLabel = 'NAD(P)H \tau_{Av,Amp} (ns)';

switch char(mode)
    case 'lowres'
        rgb = paint(lifetimeRgb, outline & ~edgeOutline, [1 1 1]);
        rgb = paint(rgb, edgeOutline, [1 0.2 0.8]);
        figHandle = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 640 560]);
        ax = axes(figHandle);
        imshow(rgb, 'Parent', ax);
        title(ax, {label, sprintf('%d cells; %d touch the field edge (magenta)', nCells, numel(edgeLabels))}, ...
            'Interpreter', 'none', 'FontSize', 10, 'Color', 'k');
        addLifetimeColorbar(ax, cmap, range_ns, tauLabel);
        addScaleBar(ax, [rows cols], pixelSize_um, 100, 'bottom-right', 'white');
        % imshow resizes a new figure to the image's native size (about
        % 300 pixels for a Large_FOV field), which shrank the saved overlay
        % below the data resolution; restore the intended figure size.
        figHandle.Position = [100 100 900 720];
        panels = {struct('panel', 'single', ...
            'shows', 'NAD(P)H tau_Av_Amp inside the segmented cells; cell outlines (white), cells touching the field edge (magenta)')};
    case 'highres'
        rgbA = paint(lifetimeRgb, outline, [1 1 1]);
        rgbB = repmat(reshape(background, 1, 1, 3), rows, cols);
        rgbB = paint(rgbB, cellMask, [0.30 0.30 0.30]);
        if hasMito
            rgbB = paint(rgbB, logical(masks.mito) & cellMask, [1.0 0.55 0.10]);
        end
        if hasNucleus
            rgbB = paint(rgbB, logical(masks.nucleus) & cellMask, [0.25 0.45 1.0]);
        end
        rgbB = paint(rgbB, outline, [1 1 1]);
        figHandle = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1100 520]);
        ax1 = subplot(1, 2, 1, 'Parent', figHandle);
        imshow(rgbA, 'Parent', ax1);
        title(ax1, 'NAD(P)H lifetime in the segmented cells', 'FontSize', 12, 'Color', 'k');
        addLifetimeColorbar(ax1, cmap, range_ns, tauLabel);
        addScaleBar(ax1, [rows cols], pixelSize_um, 10, 'bottom-right', 'white');
        ax2 = subplot(1, 2, 2, 'Parent', figHandle);
        imshow(rgbB, 'Parent', ax2);
        legendText = 'cell outline (white), cytoplasm (grey)';
        if hasNucleus
            legendText = [legendText, ', nucleus (blue)'];
        end
        if hasMito
            legendText = [legendText, ', mitochondria (orange)'];
        end
        title(ax2, sprintf('%s: measurement masks', label), 'Interpreter', 'none', 'FontSize', 12, 'Color', 'k');
        xlabel(ax2, legendText, 'FontSize', 9, 'Color', 'k');
        addScaleBar(ax2, [rows cols], pixelSize_um, 10, 'bottom-right', 'white');
        panels = {struct('panel', 'left', ...
                'shows', 'NAD(P)H tau_Av_Amp inside the segmented cells; cell outlines (white)'), ...
            struct('panel', 'right', 'shows', legendText)};
    otherwise
        error('renderLifetimeMaskFigure:InvalidMode', 'mode must be ''lowres'' or ''highres''.');
end

maskList = {'cell'};
if hasNucleus
    maskList{end + 1} = 'nucleus';
end
if hasMito
    maskList{end + 1} = 'mitochondria';
end
displayInfo = struct( ...
    'lifetime', 'NAD(P)H tau_Av_Amp (SymPhoTime token tau_Av_Amp), ns', ...
    'lifetimeRange_ns', range_ns, ...
    'colormap', policy.lifetimeColormap, ...
    'outsideCells', 'dark grey; non-finite lifetimes inside cells are also dark grey', ...
    'masks', {maskList}, ...
    'nCells', nCells, ...
    'nEdgeCells', numel(edgeLabels), ...
    'panels', {panels});

end

function rgb = lifetimeToRgb(tau, cellMask, range_ns, cmap, background)
scaled = (tau - range_ns(1)) ./ (range_ns(2) - range_ns(1));
scaled = min(max(scaled, 0), 1);
idx = 1 + round(scaled * (size(cmap, 1) - 1));
valid = cellMask & isfinite(tau);
idx(~valid) = 1;
rgb = zeros([size(tau), 3]);
for c = 1:3
    channel = reshape(cmap(idx, c), size(tau));
    channel(~valid) = background(c);
    rgb(:, :, c) = channel;
end
end

function rgb = paint(rgb, mask, color)
for c = 1:3
    channel = rgb(:, :, c);
    channel(mask) = color(c);
    rgb(:, :, c) = channel;
end
end

function addLifetimeColorbar(ax, cmap, range_ns, labelText)
colormap(ax, cmap);
clim(ax, range_ns);
cb = colorbar(ax);
% The figure is white even when MATLAB's theme uses light default text.
cb.Color = [0 0 0];
cb.Label.Color = [0 0 0];
cb.Label.String = labelText;
cb.Label.Interpreter = 'tex';
end

