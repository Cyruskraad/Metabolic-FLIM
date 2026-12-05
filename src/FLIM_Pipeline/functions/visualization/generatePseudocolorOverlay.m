function rgbImage = generatePseudocolorOverlay(valueImage, intensityImage, cellMask, displayRange)
%GENERATEPSEUDOCOLOROVERLAY Build an HSV pseudocolor overlay of a metric image.
%
%   rgbImage = generatePseudocolorOverlay(valueImage, intensityImage, cellMask, displayRange)
%   renders a pseudocolor RGB image in which hue encodes a per-pixel
%   metric value (e.g. lifetime, tau, ratio) and brightness/value encodes
%   an enhanced background intensity image, matching the original
%   low-resolution-branch per-metric TIFF export appearance.
%
%   This function ports the original 'FColor' + 'CreateFig' pattern
%   (previously split across two tightly-coupled functions with a dead
%   'K' parameter threaded between them that was never actually used)
%   into a single, self-contained function. The dead K parameter has
%   been removed entirely - it is not part of this function's signature.
%
%   INPUTS
%     valueImage     - 2-D numeric matrix, the metric to be pseudocolored
%                       (e.g. a per-pixel lifetime or ratio map). May
%                       contain Inf/NaN.
%     intensityImage - 2-D numeric matrix, the same size as valueImage,
%                       used as the background/brightness (V) channel,
%                       or [] for a neutral background (bright inside
%                       cellMask, dim outside; the December 2026 default).
%     cellMask       - labeled or logical mask over valueImage/
%                       intensityImage, used only to compute per-cell
%                       mean statistics for outlier clipping of
%                       valueImage (via regionprops 'MeanIntensity').
%     displayRange   - [lo hi], the value range that maps across the
%                       hue colormap span (i.e. the color scale limits
%                       for the pseudocolor).
%
%   OUTPUTS
%     rgbImage       - H x 2W x 3 RGB image (valueImage/intensityImage
%                       are internally upsampled 2x via bicubic
%                       interpolation, matching the original behavior),
%                       double, values in [0, 1].
%
%   METHOD
%     The background intensity image is denoised, contrast-enhanced,
%     background-subtracted, and sharpened to form the HSV "Value"
%     channel. The metric (valueImage) is outlier-clipped per-cell
%     (mean +/- 2*std of per-cell means, from cellMask), normalized, and
%     rescaled into displayRange, then mapped to Hue, inverted and
%     scaled onto an ~0-253 degree span (the 0.7031 hue-span constant
%     preserved from the original colormap), with Saturation fixed at 1.
%     The HSV image is converted to RGB via hsv2rgb.
%
%   BUG FIXES (relative to the original script):
%     1. scaleFactor eps guard - the original computed
%        scaleFactor = range(dataRange) / range(displayRange) with no
%        guard against range(displayRange) == 0 (i.e. displayRange(1) ==
%        displayRange(2)), which would divide by zero for a degenerate
%        display range. This version uses
%        max(range(displayRange), eps) in the denominator.
%     2. A_norm2 explicit NaN guard - the original clipped A_norm2 to
%        [0, 1] using A_norm2(A_norm2<0)=0 and A_norm2(A_norm2>1)=1, but
%        NaN>1 and NaN<0 are both false in MATLAB, so NaN values silently
%        passed through this clipping step uncaught, relying on a later
%        blanket rgbImage(isnan(rgbImage))=0 catch-all applied only after
%        the HSV->RGB conversion. This version guards explicitly at the
%        source with A_norm2(isnan(A_norm2)) = 0 immediately after
%        clipping, before it is used to build the hue channel.
%     3. Empty-mask warning - the original had no guard for cellMask
%        containing zero valid cells. In that case cellMeans is empty and
%        meanW/stdW evaluate to NaN, silently making the outlier-clipping
%        comparisons (A > meanW+2*stdW, A < meanW-2*stdW) always false
%        (NaN comparisons are always false), so A passes through
%        unclipped with no indication to the user. This version detects
%        that condition and issues a warning
%        (generatePseudocolorOverlay:EmptyMask) so the silent-corruption
%        path is surfaced instead of hidden.
%
%   This function's responsibility ends at returning rgbImage - it does
%   not create a figure, display it, or save it to disk; that remains the
%   job of a separate, simpler caller-side function elsewhere in the
%   pipeline.

    % ---- Intensity/background (V-channel) processing ----
    % An empty intensityImage (December 2026 default, see
    % RESOLVEREPORTINGPOLICY) gives a neutral brightness: full inside the
    % cell mask and dim outside it, so no per-channel photon-count image
    % is shown. A non-empty image keeps the original processing.
    if isempty(intensityImage)
        I_final = 0.15 + 0.85 * double(cellMask > 0);
        I_final = imresize(I_final, 2, 'nearest');
    else
        I = mat2gray(intensityImage);
        I = wdenoise2(I);
        I = rescale(I);
        I = imadjust(I);
        background = imopen(I, offsetstrel('ball', 30, 6, 10));
        cleanedImage = I - background;
        cleanedImage = imnlmfilt(cleanedImage, 'DegreeOfSmoothing', 0.01);
        cleanedImage = adapthisteq(cleanedImage, 'ClipLimit', 0.005, 'NumTiles', [5 5]);
        cleanedImage = mat2gray(cleanedImage);
        cleanedImage(isnan(cleanedImage)) = 0;
        cleanedImage = (cleanedImage - min(cleanedImage(:))) ./ (max(cleanedImage(:)) - min(cleanedImage(:)) + eps('single'));
        I_final = imsharpen(cleanedImage);
        I_final = imresize(I_final, 2, 'bicubic');
    end

    % ---- Value channel (metric) processing ----
    A = valueImage;
    if any(isinf(A(:)))
        A(isinf(A)) = NaN;
        A = fillmissing(A, 'nearest');
    end
    % Unit conversion belongs to the input/preflight layer. Display the
    % metric in exactly the units supplied by the caller; magnitude is not
    % sufficient evidence for a unit conversion at visualization time.

    roi = regionprops(cellMask, A, 'MeanIntensity');
    cellMeans = [roi.MeanIntensity];
    meanW = mean(cellMeans, 'omitnan');
    stdW = std(cellMeans, 'omitnan');

    % Bug fix: empty-mask warning (see header) - surface the silent
    % NaN-comparison corruption path instead of hiding it as the
    % original did.
    if isnan(meanW) || isnan(stdW)
        warning('generatePseudocolorOverlay:EmptyMask', ...
            'No valid cells in cellMask; outlier-clipping step skipped, using raw value range.');
    end

    A = imresize(A, 2, 'bicubic');
    A = medfilt2(A, [5 5]);
    A(A > meanW + 2*stdW) = meanW + 2*stdW;
    A(A < meanW - 2*stdW) = meanW - 2*stdW;

    dataRange = [min(A(:)), max(A(:))];

    % Bug fix: eps guard on scaleFactor denominator (see header) -
    % prevents divide-by-zero for a degenerate displayRange.
    scaleFactor = range(dataRange) / max(range(displayRange), eps);
    minV = (dataRange(1) - displayRange(1)) / max(range(displayRange), eps);

    A_norm = rescale(A);
    A_norm2 = (A_norm .* scaleFactor) + minV;
    A_norm2(A_norm2 < 0) = 0;
    A_norm2(A_norm2 > 1) = 1;
    % Bug fix: explicit NaN guard on A_norm2 (see header) - guards at the
    % source rather than relying solely on the later blanket RGB NaN
    % catch-all.
    A_norm2(isnan(A_norm2)) = 0;

    hueChannel = (1 - A_norm2) .* 0.7031;   % preserved hue-span constant from the original colormap
    saturation = ones(size(A));
    hsvImage = cat(3, hueChannel, saturation, I_final .* 1.1);
    rgbImage = hsv2rgb(hsvImage);
    rgbImage(isnan(rgbImage)) = 0;

    % BUG FIX (found via real execution): this function's own contract
    % (see header) documents the output as "double" - but valueImage/
    % intensityImage are typically `single` (32-bit-float source TIFFs),
    % and MATLAB propagates that class through arithmetic, so rgbImage
    % came back `single` in practice, silently breaking the documented
    % contract. hsv2rgb/imwrite callers that assume double (e.g. writing
    % a standard 8-bit TIFF via im2uint8) would fail unpredictably on
    % this class mismatch. Cast explicitly so the function always honors
    % what it documents.
    rgbImage = double(rgbImage);
end
