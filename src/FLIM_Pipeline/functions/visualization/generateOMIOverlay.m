function figHandle = generateOMIOverlay(labeledMask, omiIndexValues, nadhIntensity, fadIntensity, pixelSize_um, scaleBarLength_um, backgroundMode)
%GENERATEOMIOVERLAY Render a per-cell OMI-index color overlay on real NADH/FAD intensity.
%
%   figHandle = generateOMIOverlay(labeledMask, omiIndexValues, nadhIntensity, ...
%                                   fadIntensity, pixelSize_um, scaleBarLength_um)
%   draws each cell in labeledMask colored by its optical metabolic index
%   (OMI) value (via the jet colormap), alpha-blended over an enhanced,
%   real NADH+FAD intensity background, with a scale bar, colorbar, and
%   min/max OMI annotation.
%
%   generateOMIOverlay(..., 'neutral') (December 2026 default, see
%   RESOLVEREPORTINGPOLICY) draws the same per-cell colours on a uniform
%   dark-grey background; nadhIntensity and fadIntensity may then be [].
%   The default backgroundMode 'intensity' keeps the behaviour below.
%
%   INPUTS
%     labeledMask    - labeled (or logical) cell mask, same size as
%                       nadhIntensity/fadIntensity.
%     omiIndexValues - per-cell OMI index values (one value per labeled
%                       cell, ordered to match labeledMask's labels).
%     nadhIntensity  - REQUIRED. Real, already-loaded whole-image NADH
%                       intensity array, same size as labeledMask. See
%                       "Bug fix (a)" below - this is not optional and is
%                       never fabricated.
%     fadIntensity   - REQUIRED. Real, already-loaded whole-image FAD
%                       intensity array, same size as labeledMask.
%     pixelSize_um   - physical pixel size in micrometers, passed through
%                       to addScaleBar.
%     scaleBarLength_um - scale bar length in micrometers (e.g.
%                       config.lowRes.scaleBarLength_um - this function
%                       originates from the original LOW-RESOLUTION
%                       branch's CreateOMIOverlay, not the high-resolution
%                       branch; an earlier version of this file incorrectly
%                       reached into config.highRes.scaleBarLength_um,
%                       found and fixed during a publication-readiness
%                       audit before this function was ever wired into the
%                       pipeline. Taking the value as a plain scalar here
%                       avoids coupling this function to either config
%                       sub-branch, so it works correctly regardless of
%                       which branch's caller uses it).
%
%   OUTPUTS
%     figHandle      - handle to the created figure. This function does
%                       NOT save the figure to disk; see "Bug fix (b)"
%                       below - the caller is responsible for saving it
%                       exactly once, in whatever format/location it
%                       chooses.
%
%   METHOD
%     intensityImage = nadhIntensity + fadIntensity is enhanced (denoise,
%     contrast, background-subtract, sharpen) via the local helper
%     enhanceIntensityBackground to form the display background.
%     omiIndexValues is min-max normalized per-image to [0,1] and mapped
%     through a 256-entry jet colormap. Each cell in labeledMask is
%     colored by its OMI color, alpha-blended (~70%, softened with a
%     light Gaussian blur, and darkened at cell boundaries via bwperim)
%     over the enhanced background. A scale bar (via addScaleBar), a
%     colorbar, and min/max OMI text annotations are added.
%
%   BUG FIXES (relative to the original script):
%     (a) NO FAKE BACKGROUND DATA (headline fix). The original script
%         located a background intensity image via a fragile relative
%         glob path (dir(fullfile(DataDIR, '../RawData**/NADH/**/Events.Tiff')))
%         and, on ANY failure to find/read it (missing files, wrong
%         path, or any other exception caught by a broad try/catch),
%         silently fell back to fabricating a completely FAKE background
%         image using rand()-based synthetic per-cell intensities plus
%         Gaussian blur and noise - with no error raised, only an easily
%         missed console message, and no record in the saved output that
%         the background was fake. It also separately had a latent bug
%         where imread(NADHFiles(1).name) used a bare filename without
%         its folder path. This refactor ELIMINATES the fallback path
%         entirely: nadhIntensity and fadIntensity are now REQUIRED
%         parameters (the caller already holds these real, loaded arrays
%         in memory from loadChannelImages, so there is no need to
%         re-glob or re-read them from disk at all). If nadhIntensity or
%         fadIntensity is empty or is not the same size as labeledMask,
%         this function ERRORS CLEARLY
%         (generateOMIOverlay:MissingBackgroundImage) rather than
%         fabricating data.
%     (b) DOUBLE-SAVE ELIMINATION. The original saved the same figure
%         twice to the same filename, via both saveas(...,'tiff') and
%         print(...,'-dtiff','-r300'), with the second call silently
%         overwriting the first and wasting the first call's work. This
%         function does not save anything to disk itself; it returns
%         figHandle and leaves saving (exactly once) to the caller.
%     (c) PER-IMAGE OMI NORMALIZATION CAVEAT (preserved, not "fixed").
%         omiNorm = rescale(omiIndexValues, 0, 1) is a per-image min-max
%         normalization: the color mapping for a given OMI value is NOT
%         comparable across different images/datasets, since each image
%         is independently rescaled to its own [0,1] range. This is
%         documented original behavior and a known interpretability
%         caveat for anyone reading OMI colors off these figures -
%         changing the normalization strategy would be a scientific
%         methodology change and is out of scope for this refactor, so
%         it is preserved as-is and called out here explicitly.
%
%   COLORMAP (2026-08-30, REVERTED to `jet`): an earlier pass changed this
%   from the original's `jet` to `parula` for accessibility (jet is not
%   colorblind-safe and its perceptually non-uniform ramp can visually
%   manufacture false features) - a presentation-only change, disclosed at
%   the time. The user subsequently compared this pipeline's figures
%   directly against the original's and asked for an EXACT visual match
%   (colors and plotting style), overriding that earlier accessibility
%   choice - reverted back to `jet` here, matching the original's own
%   live call site exactly (other colormap options existed in the
%   original source but were dead/unreachable code, so they are not
%   reachable here either). Every other aspect of this function's
%   rendering (per-image normalization, alpha-blending, scale bar,
%   min/max annotation) is unchanged.

    % ---- Bug fix (a): require real background data, never fabricate it ----
    if nargin < 7 || isempty(backgroundMode)
        backgroundMode = 'intensity';
    end
    neutralBackground = strcmpi(char(backgroundMode), 'neutral');
    if ~neutralBackground && ~strcmpi(char(backgroundMode), 'intensity')
        error('generateOMIOverlay:InvalidBackgroundMode', ...
            'backgroundMode must be ''intensity'' or ''neutral''.');
    end
    if neutralBackground
        nadhIntensity = zeros(size(labeledMask));
        fadIntensity = zeros(size(labeledMask));
    end
    if isempty(nadhIntensity) || isempty(fadIntensity) || ~isequal(size(nadhIntensity), size(labeledMask))
        error('generateOMIOverlay:MissingBackgroundImage', ...
            ['A real NADH/FAD intensity image is required to render the OMI overlay background.\n' ...
             'This pipeline does NOT fabricate a synthetic background image (a confirmed bug in the ' ...
             'original script silently did this on any file-loading failure) - fix the upstream data ' ...
             'loading instead of proceeding with fake data.']);
    end
    if ~isequal(size(fadIntensity), size(labeledMask))
        error('generateOMIOverlay:MissingBackgroundImage', ...
            ['A real NADH/FAD intensity image is required to render the OMI overlay background.\n' ...
             'This pipeline does NOT fabricate a synthetic background image (a confirmed bug in the ' ...
             'original script silently did this on any file-loading failure) - fix the upstream data ' ...
             'loading instead of proceeding with fake data.']);
    end

    if neutralBackground
        enhancedBackground = 0.12 * ones(size(labeledMask));
    else
        intensityImage = nadhIntensity + fadIntensity;
        enhancedBackground = enhanceIntensityBackground(intensityImage);
    end

    % ---- OMI colormap (per-image normalization, preserved caveat (c)) ----
    omiNorm = rescale(omiIndexValues, 0, 1);
    cmap = jet(256);

    labels = unique(labeledMask(labeledMask > 0));
    nCells = numel(labels);
    if numel(omiNorm) ~= nCells
        error('generateOMIOverlay:SizeMismatch', ...
            'omiIndexValues must have one value per labeled cell in labeledMask (%d cells found, %d values given).', ...
            nCells, numel(omiNorm));
    end

    % ---- Build the per-pixel OMI color overlay ----
    colorOverlay = repmat(enhancedBackground, [1 1 3]);
    for k = 1:nCells
        cellIdx = labels(k);
        colorIdx = round(omiNorm(k) * 255) + 1;
        colorIdx = min(max(colorIdx, 1), 256);
        cellColor = cmap(colorIdx, :);
        cellPixels = (labeledMask == cellIdx);
        for c = 1:3
            channel = colorOverlay(:, :, c);
            channel(cellPixels) = cellColor(c);
            colorOverlay(:, :, c) = channel;
        end
    end

    % ---- Alpha-blend over the enhanced background ----
    alphaMask = 0.7 * (labeledMask > 0);
    alphaMask = imgaussfilt(alphaMask, 0.5);
    boundary = bwperim(labeledMask > 0);
    alphaMask(boundary) = alphaMask(boundary) * 0.5;

    backgroundRGB = repmat(enhancedBackground, [1 1 3]);
    blended = colorOverlay .* alphaMask + backgroundRGB .* (1 - alphaMask);

    % ---- Draw the figure ----
    if neutralBackground
        % Default view: build the figure off screen at a fixed size so the
        % saved overlay does not depend on the session's display (a -batch
        % run and a desktop run gave different rasters with a visible,
        % default-sized window).
        figHandle = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 900 760]);
        imshow(blended, 'Parent', axes(figHandle));
    else
        figHandle = figure('Visible', 'on');
        imshow(blended);
    end
    hold on;

    addScaleBar(gca, size(labeledMask), pixelSize_um, scaleBarLength_um, 'bottom-right', 'white');

    colormap(gca, cmap);
    cb = colorbar;
    cb.Label.String = sprintf('OMI index (normalized %.3f - %.3f)', min(omiIndexValues), max(omiIndexValues));
    if neutralBackground
        % The neutral figure has a white canvas irrespective of theme.
        cb.Color = [0 0 0];
        cb.Label.Color = [0 0 0];
    end

    minOMI = min(omiIndexValues);
    maxOMI = max(omiIndexValues);
    % Positioned top-left (VISUAL FIX, found via real execution): the
    % scale bar is always drawn bottom-right (see the addScaleBar call
    % above); on a small image the two used to crowd/overlap when both
    % sat in the bottom-left corner. Top-left keeps them cleanly separated
    % regardless of image size.
    % One cell-array text object delegates line spacing to MATLAB's text
    % renderer. Two independently positioned normalized text objects
    % overlapped in real 538x441 TIFF exports because the axes height was
    % much smaller than the figure canvas after adding the colorbar. The
    % compact font and opaque background keep both values legible over a
    % bright cell without changing the quantitative image layer.
    text(0.02, 0.98, {sprintf('Min OMI: %.3f', minOMI), ...
        sprintf('Max OMI: %.3f', maxOMI)}, 'Units', 'normalized', ...
        'Color', 'white', 'FontWeight', 'bold', 'FontSize', 8, ...
        'BackgroundColor', 'black', 'Margin', 2, 'Interpreter', 'none', ...
        'VerticalAlignment', 'top', 'Tag', 'OMIExtremaAnnotation');

    hold off;
    if neutralBackground
        figHandle.Position = [100 100 900 760];   % imshow resizes a new figure
    end
end

function I_final = enhanceIntensityBackground(intensityImage)
%ENHANCEINTENSITYBACKGROUND Denoise/contrast-enhance a raw intensity image.
%   Local helper, ported from the original enhanceIntensityImage function.
%   Not intended to be called outside generateOMIOverlay.

    I = mat2gray(intensityImage);
    I = wdenoise2(I);
    I = rescale(I);
    I = imadjust(I);
    background = imopen(I, offsetstrel('ball', 30, 5));
    I = I - background;
    I = imnlmfilt(I, 'DegreeOfSmoothing', 0.01);
    I = adapthisteq(I, 'ClipLimit', 0.001, 'NumTiles', [5 5]);
    I = mat2gray(I);
    I(isnan(I)) = 0;
    I_final = imsharpen(I);
end
