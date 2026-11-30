function result = segmentHighResCells(nadhIntensityImage, config)
%SEGMENTHIGHRESCELLS U-Net cell/nucleus/mitochondria segmentation wrapper.
%
%   RESULT = SEGMENTHIGHRESCELLS(NADHINTENSITYIMAGE, CONFIG) segments
%   whole cells, nuclei, cytoplasm, and mitochondria from the raw NADH
%   intensity image using the existing, validated
%   segmentFLIMImagesPro -> segmentCellsEnhanced -> segmentUnet pipeline
%   ("Matlab Segmentation models and codes/"), which is OUT OF SCOPE for
%   this refactor (deep-learning model - not retrained, not redesigned;
%   see task scope). This function is a thin, config-driven wrapper
%   around that existing dependency, replacing only its call-site wiring.
%
%   FALLBACK / EXTENSIBILITY (2026-08-30): this function is the pipeline's
%   BUILT-IN high-res segmentation adapter, selected via
%   config.highRes.segmentationMethod:
%       'ai'         (publication default) - require the U-Net dependency
%                    and fail closed if it is unavailable or errors.
%       'auto'      - try the U-Net dependency; on ANY error
%                    (dependency not on path, or any failure inside
%                    segmentFLIMImagesPro), fall back automatically to
%                    SEGMENTHIGHRESCELLSCLASSICAL (Otsu threshold +
%                    morphology, cell mask only - no AI dependency).
%                    Which method actually ran is always logged via
%                    LOGMESSAGE - never silent.
%       'classical'  - force the classical fallback even if the U-Net
%                    dependency is available (e.g. for testing/comparison).
%   A researcher who wants to use an ENTIRELY DIFFERENT segmentation model
%   (not a variant of this function) - e.g. their own multi-class network,
%   or a simpler 2-class model - should not edit this file; instead set
%   config.highRes.segmentationAdapter to their own function handle.
%   PROCESSHIGHRESSAMPLE.m calls it through the common versioned contract.
%   The legacy segmentationFcn hook remains supported. A custom model does
%   not need to provide all 4 mask
%   classes - COMPUTEHIGHRESMETRICS.m gracefully degrades (NaN-flags the
%   affected columns) for whichever classes are missing from
%   RESULT.capabilities. See docs/SEGMENTATION_ADAPTERS.md and examples/.
%
%   Confirmed fix (ENGINEERING_LOG.md): the original
%   High_resolution_FLIM_Analysis_Code.m built a detailed `segmentParams`
%   struct (per-component threshold scales, filament scale, etc.) that
%   was NEVER ACTUALLY PASSED to segmentFLIMImagesPro - only
%   'MinCellArea' and 'Verbose' reached the segmentation call, so every
%   other value in that struct was dead configuration. This wrapper
%   removes the dead struct entirely and passes exactly the parameters
%   segmentFLIMImagesPro actually accepts (MinCellArea, MinNucleusArea,
%   MaxNucleusArea, CleanMasks, Verbose), sourced from config.highRes.
%
%   The caller (this pipeline's directory setup, see RUN_FLIM_ANALYSIS)
%   is responsible for adding
%   "Matlab Segmentation models and codes/" to the MATLAB path before
%   this function is called, since that dependency lives outside this
%   pipeline folder by design (it is shared, pre-existing, DL-model code
%   that this refactor does not relocate or duplicate).
%
%   TOUCHING-CELL SPLITTING (2026-08-30): U-Net's raw output is a
%   semantic (not instance-aware) mask - two touching cells are one
%   connected blob unless something splits them afterward, and neither
%   the original scripts nor the U-Net dependency itself
%   (segmentFLIMImagesPro.m/segmentCellsEnhanced.m/segmentUnet.m -
%   confirmed, no such logic present) ever addressed this. When
%   config.highRes.enableWatershedSplit is true (default), the AI path
%   applies a nucleus-seeded marker-controlled watershed split to
%   CELLMASK after segmentFLIMImagesPro returns - see
%   SPLITTOUCHINGCELLSBYNUCLEUS.m for the full method and tuning
%   evidence. Set false to reproduce the pre-2026-08-30 behavior exactly
%   (a single merged blob for any touching cells).
%
%   Inputs:
%       nadhIntensityImage - 2-D numeric image (raw NADH intensity).
%       config              - full pipeline config struct (see
%                              GETDEFAULTCONFIG). config.highRes fields
%                              used: minCellArea_px, minNucleusArea_px,
%                              maxNucleusArea_px, cleanMasks,
%                              segmentationMethod, enableWatershedSplit.
%                              config.output.verbose is used for the
%                              fallback log message (via LOGMESSAGE).
%
%   Output RESULT fields:
%       cellMask, nucleiMask, mitoMask, cytoplasmMask - logical masks,
%       same size as the input image (see segmentFLIMImagesPro.m; the
%       classical fallback returns all-false for the 3 it cannot measure -
%       see SEGMENTHIGHRESCELLSCLASSICAL.m). cellMask may have MORE
%       connected components than segmentFLIMImagesPro itself produced
%       when enableWatershedSplit split a touching-cell blob apart.
%       capabilities - cellstr subset of {'cell','nucleus','mito',
%       'cytoplasm'}; always all 4 for the AI path, {'cell'} for the
%       classical fallback.
%
%   See also SEGMENTHIGHRESCELLSCLASSICAL, SPLITTOUCHINGCELLSBYNUCLEUS,
%   COMPUTEHIGHRESMETRICS, GETDEFAULTCONFIG.

segConfig = config.highRes;
method = 'auto';
if isfield(segConfig, 'segmentationMethod') && ~isempty(segConfig.segmentationMethod)
    method = segConfig.segmentationMethod;
end

if strcmp(method, 'classical')
    logMessage(config, 'info', ...
        'High-res segmentation: using classical (Otsu+morphology, cell mask only) method (forced by config).');
    result = segmentHighResCellsClassical(nadhIntensityImage, segConfig);
    % PROVENANCE (2026-08-30, external review item 8): record which
    % method actually ran directly in the result struct, not just the
    % console log - see BUG FIX note below for why.
    result.segmentationMethodUsed = 'classical';
    result.segmentationFallbackReason = '';
    return;
end

try
    result = segmentHighResCellsAI(nadhIntensityImage, segConfig);
    result.segmentationMethodUsed = 'ai';
    result.segmentationFallbackReason = '';
catch ME
    if strcmp(method, 'ai')
        rethrow(ME);
    end
    logMessage(config, 'warning', 'segmentHighResCells:AIFallback', ...
        ['High-res AI segmentation (U-Net) failed (%s); falling back to the classical ' ...
         '(Otsu+morphology, cell mask only) method. Mito/nucleus-dependent metrics will ' ...
         'be NaN-flagged as unavailable for samples processed this way.'], ME.message);
    result = segmentHighResCellsClassical(nadhIntensityImage, segConfig);
    % BUG FIX (2026-08-30, external review item 8): previously this
    % fallback was ONLY recorded via LOGMESSAGE (console/log text) - never
    % written into the per-sample RESULT itself, so a researcher reading
    % the exported CellNetworkTable/MainTable had no way to tell, after
    % the fact, which samples silently used the weaker classical fallback
    % instead of the real AI segmentation. Now threaded through to the
    % final per-sample row via COMPUTEHIGHRESMETRICS.m (see its own
    % header) so it lands in the exported table, not just the log.
    result.segmentationMethodUsed = 'classical';
    result.segmentationFallbackReason = ME.message;
end

end

% -------------------------------------------------------------------
function result = segmentHighResCellsAI(nadhIntensityImage, segConfig)
%SEGMENTHIGHRESCELLSAI Local helper: the actual U-Net-based segmentation
%step, unchanged from this function's original implementation.

if exist('segmentFLIMImagesPro', 'file') ~= 2
    error('segmentHighResCells:DependencyNotOnPath', ...
        ['segmentFLIMImagesPro.m was not found on the MATLAB path.\n' ...
         'Add "Matlab Segmentation models and codes/" to the path before ' ...
         'running the high-resolution branch (see README.md).']);
end

[cellMask, nucleiMask, mitoMask, cytoplasmMask] = segmentFLIMImagesPro( ...
    nadhIntensityImage, ...
    'MinCellArea',    segConfig.minCellArea_px, ...
    'MinNucleusArea', segConfig.minNucleusArea_px, ...
    'MaxNucleusArea', segConfig.maxNucleusArea_px, ...
    'CleanMasks',     segConfig.cleanMasks, ...
    'Verbose',        false);

if isfield(segConfig, 'enableWatershedSplit') && segConfig.enableWatershedSplit
    cellMask = splitTouchingCellsByNucleus(cellMask, nucleiMask);
end

result = struct();
result.cellMask      = cellMask;
result.nucleiMask    = nucleiMask;
result.mitoMask       = mitoMask;
result.cytoplasmMask  = cytoplasmMask;
result.capabilities   = {'cell', 'nucleus', 'mito', 'cytoplasm'};

end
