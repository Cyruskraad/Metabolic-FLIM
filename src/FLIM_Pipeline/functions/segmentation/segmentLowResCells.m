function result = segmentLowResCells(intensityImage, imageID, pixelSize_um, config)
%SEGMENTLOWRESCELLS Cellpose whole-cell segmentation for the low-res branch.
%
%   RESULT = SEGMENTLOWRESCELLS(INTENSITYIMAGE, IMAGEID, PIXELSIZE_UM, CONFIG)
%   segments whole cells in INTENSITYIMAGE (the NADH "Events" channel)
%   using MATLAB's built-in Cellpose model, matching the original
%   Low_resolution_FLIM_Analysis_Code.m SegMent function's preprocessing,
%   Cellpose call, and post-filtering exactly (Category A port - same
%   algorithm, reorganized into a function; see ENGINEERING_LOG.md).
%
%   FALLBACK / EXTENSIBILITY (2026-08-30): this function is the pipeline's
%   BUILT-IN low-res segmentation adapter, selected via
%   config.lowRes.segmentationMethod:
%       'ai'         (publication default) - require Cellpose and fail
%                    closed if it is unavailable or errors.
%       'auto'      - try Cellpose; on ANY error (toolbox/model
%                    unavailable, or any failure inside segmentCells2D),
%                    fall back automatically to SEGMENTLOWRESCELLSCLASSICAL
%                    (Otsu threshold + morphology - no AI dependency).
%                    Which method actually ran is always logged via
%                    LOGMESSAGE - never silent.
%       'classical'  - force the classical fallback even if Cellpose is
%                    available (e.g. for testing/comparison).
%   A researcher who wants to use an ENTIRELY DIFFERENT segmentation model
%   (not a variant of this function) should not edit this file - instead
%   set config.lowRes.segmentationAdapter to their own function handle;
%   PROCESSLOWRESSAMPLE.m calls it through the common versioned contract
%   instead of this built-in method. The legacy segmentationFcn hook is
%   retained. See docs/SEGMENTATION_ADAPTERS.md and examples/.
%
%   Preserved exactly (scientific parameters, not touched by this refactor):
%       - Preprocessing order: anisotropic diffusion -> rescale/imadjust ->
%         morphological background subtraction -> non-local means -> a
%         second anisotropic-diffusion pass -> adaptive histogram equalization
%         (see PREPROCESSLOWRESIMAGE.m, shared with the classical fallback).
%       - Cellpose model 'cyto', ExecutionEnvironment 'auto', UseEnsemble false.
%       - Post-filtering: bwareaopen by min size, optional erosion (disabled
%         by default), hole fill, then a two-stage area filter followed by a
%         raw mean-intensity filter (both from SEGCONFIG) - see
%         FILTERANDPACKAGELOWRESSEGMENTATION.m, also shared with the
%         classical fallback so the two methods are structurally comparable.
%
%   Deviation from the original (documented, Category B improvement, not
%   silent): the original derived pixel size as FOV/height at call time,
%   which implicitly assumed a square image. This function is instead given
%   PIXELSIZE_UM directly (from DETECTSPATIALSCALE, which reads the TIFF's
%   own X/Y resolution tags), so it is correct for non-square images too.
%   The resulting physical-to-pixel conversions are numerically identical
%   for the checked-in datasets (which are square) - see VALIDATION_REPORT.md.
%
%   Open question NOT resolved by this refactor (documented, not silently
%   changed - see ENGINEERING_LOG.md "Remaining limitations"): the original
%   script's watershed-based splitting of touching cells is commented out
%   (disabled) in the version this pipeline was reconstructed from. This
%   port preserves that disabled state. DECIDED 2026-08-30: the user
%   explicitly confirmed it should stay disabled - see VALIDATION_REPORT.md.
%
%   Inputs:
%       intensityImage - 2-D numeric image (NADH Events channel).
%       imageID        - string, used to build cell ID labels.
%       pixelSize_um   - scalar, physical pixel size (um/pixel).
%       config         - full pipeline config struct (see GETDEFAULTCONFIG).
%                        config.lowRes fields used: cellposeModel,
%                        cellposeDiameter_um, cellposeMinSize_um,
%                        cellposeFlowThreshold, cellposeCellProbThreshold,
%                        erosionDiskSize_px, minCellArea_px, maxCellArea_px,
%                        minCellIntensity_au, maxCellIntensity_au,
%                        claheClipLimit, claheTileGridSize, segmentationMethod.
%                        config.output.verbose is used for the fallback log
%                        message (via LOGMESSAGE).
%
%   Output RESULT fields:
%       labeledMask   - labeled cell mask (double), background = 0.
%       overlay       - RGB label overlay for QC visualization.
%       numCells      - number of valid cells retained after filtering.
%       areas_px      - per-cell area in pixels.
%       cellIDs       - cellstr, one ID per cell ("<imageID>_cell<n>").
%       eccentricity  - per-cell eccentricity.
%       circularity   - per-cell circularity.
%       capabilities  - cellstr, always {'cell'} for this branch.
%
%   See also SEGMENTLOWRESCELLSCLASSICAL, PREPROCESSLOWRESIMAGE,
%   FILTERANDPACKAGELOWRESSEGMENTATION, DETECTSPATIALSCALE, GETDEFAULTCONFIG,
%   COMPUTELOWRESMETRICS.

segConfig = config.lowRes;
method = 'auto';
if isfield(segConfig, 'segmentationMethod') && ~isempty(segConfig.segmentationMethod)
    method = segConfig.segmentationMethod;
end

if strcmp(method, 'classical')
    logMessage(config, 'info', ...
        'Low-res segmentation: using classical (Otsu+morphology) method (forced by config).');
    result = segmentLowResCellsClassical(intensityImage, imageID, pixelSize_um, config);
    % PROVENANCE (2026-08-30, external review item 8): record which
    % method actually ran directly in the result struct, not just the
    % console log - see BUG FIX note below for why.
    result.segmentationMethodUsed = 'classical';
    result.segmentationFallbackReason = '';
    return;
end

try
    result = segmentLowResCellsAI(intensityImage, imageID, pixelSize_um, segConfig);
    result.segmentationMethodUsed = 'ai';
    result.segmentationFallbackReason = '';
catch ME
    if strcmp(method, 'ai')
        rethrow(ME);
    end
    logMessage(config, 'warning', 'segmentLowResCells:AIFallback', ...
        'Low-res AI segmentation (Cellpose) failed (%s); falling back to the classical (Otsu+morphology) method.', ...
        ME.message);
    result = segmentLowResCellsClassical(intensityImage, imageID, pixelSize_um, config);
    % BUG FIX (2026-08-30, external review item 8): previously this
    % fallback was ONLY recorded via LOGMESSAGE (console/log text) - never
    % written into the per-sample RESULT itself. Now threaded through to
    % the final per-sample row via COMPUTELOWRESMETRICS.m (see its own
    % header) so it lands in the exported table, not just the log.
    result.segmentationMethodUsed = 'classical';
    result.segmentationFallbackReason = ME.message;
end

end

% -------------------------------------------------------------------
function result = segmentLowResCellsAI(intensityImage, imageID, pixelSize_um, segConfig)
%SEGMENTLOWRESCELLSAI Local helper: the actual Cellpose-based segmentation
%step, unchanged from this function's original implementation.

cleanedImage = preprocessLowResImage(intensityImage, segConfig.claheClipLimit, ...
    segConfig.claheTileGridSize);

adjustedDiameter = round(segConfig.cellposeDiameter_um / pixelSize_um);

cp = cellpose('Model', segConfig.cellposeModel, 'ExecutionEnvironment', 'auto', 'UseEnsemble', false);
rawLabeledMask = cp.segmentCells2D(cleanedImage, ...
    'ImageCellDiameter', adjustedDiameter, ...
    'CellThreshold', segConfig.cellposeCellProbThreshold, ...
    'FlowErrorThreshold', segConfig.cellposeFlowThreshold);

% NOTE: touching-cell watershed splitting is intentionally NOT applied
% here - see this file's header, "Open question NOT resolved by this
% refactor" (DECIDED 2026-08-30: stays disabled).

result = filterAndPackageLowResSegmentation(rawLabeledMask, intensityImage, ...
    cleanedImage, imageID, pixelSize_um, segConfig);

end
