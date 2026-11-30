function result = segmentLowResCellsClassical(intensityImage, imageID, pixelSize_um, config)
%SEGMENTLOWRESCELLSCLASSICAL Non-AI (Otsu + morphology) whole-cell segmentation.
%
%   result = segmentLowResCellsClassical(intensityImage, imageID, pixelSize_um, config)
%
%   Classical fallback for the low-res branch, used automatically by
%   SEGMENTLOWRESCELLS.m when Cellpose is unavailable or errors (see its
%   header), or on request via config.lowRes.segmentationMethod =
%   'classical'. Shares the exact same preprocessing
%   (PREPROCESSLOWRESIMAGE.m) and post-filtering
%   (FILTERANDPACKAGELOWRESSEGMENTATION.m) as the Cellpose-based path, so
%   the only real difference between the two methods is the segmentation
%   step itself: Otsu global thresholding + morphological cleanup here,
%   instead of a trained neural network.
%
%   This is a genuinely weaker segmentation method than Cellpose - it
%   cannot separate touching cells (no shape/instance model) and is more
%   sensitive to uneven illumination - but it requires no toolbox/model
%   dependency at all, so the pipeline can still produce a whole-cell mask
%   and every low-res metric when the AI path is unavailable, rather than
%   erroring out entirely.
%
%   Inputs / outputs: identical contract to SEGMENTLOWRESCELLS.m - see its
%   header for the full field-by-field description. `result.capabilities`
%   is always `{'cell'}` (same as the AI path; low-res is whole-cell-only
%   regardless of method).
%
%   See also SEGMENTLOWRESCELLS, PREPROCESSLOWRESIMAGE,
%   FILTERANDPACKAGELOWRESSEGMENTATION, GETDEFAULTCONFIG.

segConfig = config.lowRes;

cleanedImage = preprocessLowResImage(intensityImage, segConfig.claheClipLimit, ...
    segConfig.claheTileGridSize);

%% Classical segmentation: Otsu global threshold + morphological cleanup
level = graythresh(cleanedImage);
binaryMask = imbinarize(cleanedImage, level);
binaryMask = imopen(binaryMask, strel('disk', 2));
binaryMask = imclose(binaryMask, strel('disk', 2));
rawLabeledMask = bwlabel(binaryMask);

result = filterAndPackageLowResSegmentation(rawLabeledMask, intensityImage, ...
    cleanedImage, imageID, pixelSize_um, segConfig);

end
