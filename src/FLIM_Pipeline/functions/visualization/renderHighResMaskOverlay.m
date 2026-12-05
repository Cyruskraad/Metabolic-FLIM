function figHandle = renderHighResMaskOverlay(nadhIntensity, cellMask, nucleiMask, mitoMask, label, pixelSize_um)
%RENDERHIGHRESMASKOVERLAY 2-panel processed-NADH / cell-nucleus-mito mask overlay.
%
%   figHandle = renderHighResMaskOverlay(nadhIntensity, cellMask, ...
%       nucleiMask, mitoMask, label, pixelSize_um)
%
%   Exact port of the original High_resolution_FLIM_Analysis_Code.m's
%   CREATEMASKVISUALIZATIONNADH (2026-08-30 - added because the pipeline's
%   previous SAVEHIGHRESOVERLAY, in RUN_FLIM_ANALYSIS.m, did NOT match the
%   original: it used the binary CELLMASK itself as the background image
%   (instead of the real NADH intensity) and combined nucleus+mito into a
%   single LABELOVERLAY-assigned color instead of the original's distinct
%   green/blue/red - found and fixed after the user explicitly compared
%   this pipeline's overlay colors against the original and asked for an
%   exact match; see ENGINEERING_LOG.md for the full before/after).
%
%   December 2026: this two-panel view is drawn only when
%   config.display.channelIntensityViews is true (or the saved
%   configuration predates that setting). The background is the NAD(P)H
%   photon-count image (the Events token, the same image the built-in
%   segmenters receive), not the fitted intensity I_Sum, and the panel
%   titles now say so; they previously read "Processed NADH". The default
%   overlay is RENDERLIFETIMEMASKFIGURE.
%
%   Left panel: the processed NADH image alone. Right panel: cell mask in
%   GREEN, nucleus mask in BLUE, mito mask in RED, each alpha-blended at
%   0.3 over the same processed NADH background - the original's exact
%   color/alpha choices (CREATEMASKVISUALIZATIONNADH's own literal
%   [0 1 0]/[0 0 1]/[1 0 0] colors and 0.3 alpha), not this pipeline's own
%   choice. Both panels get a 10 um scale bar, bottom-right, black -
%   matching the original's addScaleBar(gca, FOV, [w h], 10, 1, 'k') call
%   exactly (position code 1 = bottom-right, per the original's own
%   ADDSCALEBAR).
%
%   PROCESSING CHAIN (matches the original's actual call site, not just
%   this function's own body): the original's caller first ran the raw
%   NADH image through PROCIMAGEADVANCED (denoise/contrast/sharpen, 2x
%   bicubic upscale) before ever passing it to CREATEMASKVISUALIZATIONNADH,
%   which then applied a SECOND enhancement, ENHANCECHANNELCONTRAST
%   (percentile stretch + gamma), on top. Both steps are reproduced here,
%   in the same order, so the displayed background matches the original
%   pixel-for-pixel-equivalent processing, not an approximation.
%
%   Inputs:
%       nadhIntensity - 2-D numeric, raw NADH intensity (e.g. nadh.events).
%       cellMask, nucleiMask, mitoMask - logical/labeled masks, same size
%                       as nadhIntensity.
%       label         - string, used for the figure title only.
%       pixelSize_um  - scalar, physical pixel size (um/pixel), used for
%                       the scale bar.
%
%   Output:
%       figHandle - handle to the created (invisible) figure. This
%                   function does not save it - the caller
%                   (RUN_FLIM_ANALYSIS.m's SAVEHIGHRESOVERLAY) does,
%                   matching the established pattern of GENERATEOMIOVERLAY.
%
%   See also SEGMENTHIGHRESCELLS, ADDSCALEBAR, PROCIMAGEADVANCED,
%   ENHANCECHANNELCONTRAST.

upscaleFactor = 2.0;   % the original's params.upscale_factor default
NADHproc = procImageAdvanced(nadhIntensity, upscaleFactor);
NADHproc = enhanceChannelContrast(NADHproc);

% The displayed image is upscaleFactor x larger than the original pixel
% grid, so each DISPLAYED pixel covers a proportionally smaller physical
% area - matches the original's own FOV/imageSize-based scale-bar
% calculation (pixelsPerMicron = imageSize/FOV), just expressed as an
% equivalent effective pixel size instead.
effectivePixelSize_um = pixelSize_um / upscaleFactor;
[h, w, ~] = size(NADHproc);

figHandle = figure('Position', [100 100 1000 500], 'Color', 'w', 'Visible', 'off');

% Panel 1: processed NADH alone.
subplot(1, 2, 1);
imshow(NADHproc, []);
title('NAD(P)H photon counts (Events), processed', 'FontSize', 13);
addScaleBar(gca, [h, w], effectivePixelSize_um, 10, 'bottom-right', 'k');

% Panel 2: cell (green) / nucleus (blue) / mito (red) overlay, alpha 0.3.
subplot(1, 2, 2);
cellMaskUp = imresize(cellMask, [h w], 'nearest');
nucMaskUp = imresize(nucleiMask, [h w], 'nearest');
mitoMaskUp = imresize(mitoMask, [h w], 'nearest');

rgb = repmat(mat2gray(NADHproc), [1 1 3]);
rgb = overlayMaskRGB(rgb, cellMaskUp, [0 1 0], 0.3);
rgb = overlayMaskRGB(rgb, nucMaskUp, [0 0 1], 0.3);
rgb = overlayMaskRGB(rgb, mitoMaskUp, [1 0 0], 0.3);

imshow(rgb, []);
title(sprintf('%s - masks over NAD(P)H photon counts', label), 'FontSize', 13, 'Interpreter', 'none');
addScaleBar(gca, [h, w], effectivePixelSize_um, 10, 'bottom-right', 'k');

end

% -------------------------------------------------------------------
function rgbOut = overlayMaskRGB(rgbIn, mask, color, alpha)
%OVERLAYMASKRGB Alpha-blend a single flat COLOR into MASK's pixels of an
%RGB image - exact port of the original's local OVERLAYMASK helper.
rgbOut = rgbIn;
for c = 1:3
    ch = rgbOut(:, :, c);
    ch(mask) = ch(mask) * (1 - alpha) + color(c) * alpha;
    rgbOut(:, :, c) = ch;
end
end
