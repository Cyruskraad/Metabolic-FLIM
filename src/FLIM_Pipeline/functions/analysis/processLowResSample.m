function [metricsRow, segResult, nadh, fad] = processLowResSample(labelDir, label, pixelSize_um, config)
%PROCESSLOWRESSAMPLE Segment and compute all metrics for one low-res sample.
%
%   [METRICSROW, SEGRESULT, NADH, FAD] = PROCESSLOWRESSAMPLE(LABELDIR, LABEL,
%   PIXELSIZE_UM, CONFIG) loads the NADH/FAD channel images for one
%   sample-label folder pair, applies the low-resolution branch's
%   acquisition-specific bottom-crop correction (if applicable), segments
%   whole cells (Cellpose required by the publication default; classical
%   fallback remains an explicit compatibility option - see
%   SEGMENTLOWRESCELLS.m), and computes every per-cell
%   metric.
%
%   Preserved from the original: labels containing both "Start" and "PBM"
%   (case-insensitive) retain only the bottom
%   config.lowRes.bottomCropFraction of the image height before any other
%   processing - an acquisition-specific correction present in the
%   original script (not an arbitrary constant, see getDefaultConfig.m).
%
%   SEGMENTATION EXTENSIBILITY: config.lowRes.segmentationAdapter is the
%   preferred common custom-model hook and receives a versioned context
%   struct. The legacy branch-specific segmentationFcn hook remains
%   supported. Both bypass SEGMENTLOWRESCELLS.m. See
%   docs/SEGMENTATION_ADAPTERS.md for the contract and examples.
%
%   Inputs:
%       labelDir     - struct with fields .nadhPath, .fadPath (from
%                      DISCOVERDATASET's dataset.labelDirs entries).
%       label        - string/char, the sample label (used for cell IDs
%                      and the bottom-crop condition check).
%       pixelSize_um - scalar, physical pixel size (um/pixel).
%       config       - full pipeline config struct (GETDEFAULTCONFIG).
%
%   Outputs:
%       metricsRow - struct, one row of the low-res MainTable: every
%                    field from COMPUTELOWRESMETRICS, each a 1xN row
%                    vector (N = number of segmented cells in this image),
%                    ready to be wrapped in a table cell by the caller.
%       segResult  - struct from SEGMENTLOWRESCELLS (labeledMask, overlay,
%                    etc.), returned so the caller can save QC overlays
%                    without re-running segmentation.
%       nadh, fad  - the loaded (and, if applicable, bottom-cropped, and
%                    unit-scaled - see BUG FIX below) channel-image
%                    structs (see LOADCHANNELIMAGES), returned so the
%                    caller can render real per-metric pseudocolor/OMI
%                    overlays (GENERATEPSEUDOCOLOROVERLAY, GENERATEOMIOVERLAY)
%                    without reloading from disk.
%
%   BUG FIX (2026-08-30, external review item 6 - confirmed via direct
%   TIFF inspection, not assumed): real low-res tau1/tau2/tauAvInt/
%   tauAvAmp TIFF pixel values are ~1e-9 (SECONDS), the same magnitude as
%   the real high-res reference TIFFs - but unlike PROCESSHIGHRESSAMPLE.m
%   (which converts verified source units to nanoseconds before computing
%   metrics), this function previously had NO
%   equivalent conversion, so every low-res lifetime-derived
%   COMPUTELOWRESMETRICS.m column (TauAvInt_*, TauAvAmp_*, *_t_free,
%   *_t_bound, and OMI_Index, which is built from TauAvAmp_NADH/FAD) was
%   reported in raw seconds while documented/labeled as nanoseconds - a
%   1e9 magnitude error. Fixed by applying the IDENTICAL heuristic
%   PROCESSHIGHRESSAMPLE.m already uses, to every low-res lifetime field
%   (high-res only ever consumes tauAvAmp, so it never needed the other
%   three - low-res's COMPUTELOWRESMETRICS.m uses all four, confirmed via
%   real TIFF inspection to ALL be in the same ~1e-9 raw-seconds range).
%   The current implementation uses the shared fail-closed lifetime-unit
%   validator/converter and requires consistent fields/channels. This
%   requires regenerating any previously-run low-res outputs.
%
%   See also LOADCHANNELIMAGES, SEGMENTLOWRESCELLS, COMPUTELOWRESMETRICS,
%   RUN_FLIM_ANALYSIS.

nadh = loadChannelImages(labelDir.nadhPath, 'lowres');
fad  = loadChannelImages(labelDir.fadPath,  'lowres');

requestedLifetimeUnit = getLifetimeInputUnitForSample(config);
[nadh, nadhLifetimeInfo] = convertLifetimeFieldsToNanoseconds( ...
    nadh, requestedLifetimeUnit);
[fad, fadLifetimeInfo] = convertLifetimeFieldsToNanoseconds( ...
    fad, requestedLifetimeUnit);
if ~strcmp(nadhLifetimeInfo.resolvedInputUnit, fadLifetimeInfo.resolvedInputUnit)
    error('processLowResSample:MixedLifetimeUnits', ...
        'NADH and FAD lifetime TIFFs resolve to different input units.');
end

isBottomCropCondition = contains(label, 'Start', 'IgnoreCase', true) && ...
                         contains(label, 'PBM',   'IgnoreCase', true);
if isBottomCropCondition
    nadh = applyBottomCrop(nadh, config.lowRes.bottomCropFraction);
    fad  = applyBottomCrop(fad,  config.lowRes.bottomCropFraction);
end

if isfield(config.lowRes, 'segmentationAdapter') && ...
        ~isempty(config.lowRes.segmentationAdapter)
    adapterContext = buildSegmentationAdapterContext('lowres', label, ...
        pixelSize_um, nadh, fad, config.lowRes);
    rawAdapterResult = config.lowRes.segmentationAdapter(adapterContext);
    segResult = normalizeSegmentationAdapterResult(rawAdapterResult, adapterContext);
elseif isfield(config.lowRes, 'segmentationFcn') && ~isempty(config.lowRes.segmentationFcn)
    segResult = config.lowRes.segmentationFcn(nadh.events, label, pixelSize_um, config);
else
    segResult = segmentLowResCells(nadh.events, label, pixelSize_um, config);
end
segResult = validateSegmentationResult(segResult, 'lowres', size(nadh.events));
if ~isfield(segResult, 'provenance')
    provenanceMethod = 'custom';
    if isfield(segResult, 'segmentationMethodUsed')
        provenanceMethod = segResult.segmentationMethodUsed;
    end
    segResult.provenance = buildBuiltinSegmentationProvenance( ...
        'lowres', provenanceMethod, config);
end
% Version 1.0.1: optional exclusion of failed pixel fits, after segmentation
% (which uses the photon-count image) and before measurement.
if isfield(config, 'qc') && config.qc.enabled && ...
        isfield(config.qc, 'excludeFailedFitPixels') && config.qc.excludeFailedFitPixels
    [nadh, fad] = applyFitQualityPixelExclusion(nadh, fad, nadh.xi2, fad.xi2, ...
        config.qc.xi2FailThreshold);
end
metricsRow = computeLowResMetrics(nadh, fad, segResult, config);
% Version 1.0.1: per-cell chi-squared as the median of the cell's pixel fits
% plus the fraction of failed pixels (replaces the mean of 1.0.0, which a few
% failed pixels can dominate). The chi-squared maps are never masked above.
[metricsRow.NADH_X2, metricsRow.NADH_X2_FracFail] = summarizeCellChiSquare( ...
    segResult.labeledMask, nadh.xi2, config.qc.xi2FailThreshold);
[metricsRow.FAD_X2, metricsRow.FAD_X2_FracFail] = summarizeCellChiSquare( ...
    segResult.labeledMask, fad.xi2, config.qc.xi2FailThreshold);
metricsRow.CentroidX_um = metricsRow.CentroidX_px .* pixelSize_um;
metricsRow.CentroidY_um = metricsRow.CentroidY_px .* pixelSize_um;
metricsRow.LifetimeInputUnitResolved = nadhLifetimeInfo.resolvedInputUnit;
metricsRow.LifetimeScaleToNanoseconds = nadhLifetimeInfo.scaleToNanoseconds;

% PROVENANCE (2026-08-30, external review item 8): record which
% segmentation method actually produced this sample's cells - 'ai' or
% 'classical' - and, when a fallback occurred, why. Scalar per SAMPLE
% (not per cell), matching CellNumber's existing one-value-per-image
% convention - see this file's METRICSROW doc and SEGMENTLOWRESCELLS.m.
% The common adapter contract requires detailed provenance; the legacy
% segmentationFcn callback may omit it and then receives conservative
% 'custom'/empty compatibility values.
if isfield(segResult, 'segmentationMethodUsed')
    metricsRow.SegmentationMethodUsed = segResult.segmentationMethodUsed;
else
    metricsRow.SegmentationMethodUsed = 'custom';
end
if isfield(segResult, 'segmentationFallbackReason')
    metricsRow.SegmentationFallbackReason = segResult.segmentationFallbackReason;
else
    metricsRow.SegmentationFallbackReason = '';
end
if isfield(segResult, 'provenance')
    metricsRow.SegmentationAdapterName = segResult.provenance.adapterName;
    metricsRow.SegmentationAdapterVersion = segResult.provenance.adapterVersion;
    metricsRow.SegmentationModelId = segResult.provenance.modelId;
    metricsRow.SegmentationModelSHA256 = segResult.provenance.modelSHA256;
else
    metricsRow.SegmentationAdapterName = '';
    metricsRow.SegmentationAdapterVersion = '';
    metricsRow.SegmentationModelId = '';
    metricsRow.SegmentationModelSHA256 = '';
end

% QC / consensus-guidelines disclosure (2026-08-31, opt-in,
% config.qc.enabled): per-cell mean photon count (Events channel - a raw
% per-pixel photon-count map, already loaded above for segmentation) as an
% SNR proxy, matching computeFitQualitySummary.m's contract. NADH_X2/
% FAD_X2 already exist unconditionally in metricsRow (COMPUTELOWRESMETRICS.m
% computes them regardless of this flag) - only the Events-mean columns
% are new, and only added when explicitly requested, so a disabled run's
% mainTable is byte-for-byte unchanged.
if isfield(config, 'qc') && config.qc.enabled
    metricsRow.NADH_Events_mean = extractPerCellMeanEvents(segResult.labeledMask, nadh.events);
    metricsRow.FAD_Events_mean = extractPerCellMeanEvents(segResult.labeledMask, fad.events);
end

% Phasor analysis (2026-08-31, opt-in, config.phasor.enabled): derived
% phasor (g,s) coordinates from the ALREADY-COMPUTED bi-exponential fit
% parameters above (NADH_t_free/_bound, NADH_a_free/_bound, FAD_t_free/
% _bound, FAD_a_free/_bound - already free/bound-disambiguated by
% COMPUTELOWRESMETRICS.m, see GETFLIMTOKENMAP.m's NADH/FAD reversal note)
% - no new per-pixel data loading needed for this branch, unlike high-res
% (see PROCESSHIGHRESSAMPLE.m). One laser-repetition-rate resolution per
% SAMPLE (not per cell - the rate is a whole-acquisition property).
if isfield(config, 'phasor') && config.phasor.enabled
    [laserRepRateMHz, rateWarning] = resolveLaserRepRateForSample(label, config);
    if ~isempty(rateWarning)
        logMessage(config, 'warning', 'processLowResSample:LaserRateFallback', '%s', rateWarning);
    end
    [metricsRow.NADH_Phasor_G, metricsRow.NADH_Phasor_S] = computePhasorCoordinates( ...
        metricsRow.NADH_t_free, metricsRow.NADH_t_bound, metricsRow.NADH_a_free, metricsRow.NADH_a_bound, laserRepRateMHz);
    [metricsRow.FAD_Phasor_G, metricsRow.FAD_Phasor_S] = computePhasorCoordinates( ...
        metricsRow.FAD_t_free, metricsRow.FAD_t_bound, metricsRow.FAD_a_free, metricsRow.FAD_a_bound, laserRepRateMHz);
end

end

function values = extractPerCellMeanEvents(labeledMask, eventsImage)
%EXTRACTPERCELLMEANEVENTS Per-cell mean of EVENTSIMAGE over LABELEDMASK -
%same REGIONPROPS-based reduction COMPUTELOWRESMETRICS.m's own local
%EXTRACTPERCELLMEAN helper uses, duplicated here (that helper is file-local
%to computeLowResMetrics.m, not exported) since this is a QC-specific
%addition living in the caller, not in the historical-schema-locked
%COMPUTELOWRESMETRICS.m itself.
roi = regionprops(labeledMask, eventsImage, 'MeanIntensity');
if isempty(roi)
    values = zeros(1, 0);
else
    values = reshape([roi.MeanIntensity], 1, []);
end
end

function [channelData, summary] = convertLifetimeFieldsToNanoseconds(channelData, requestedUnit)
%CONVERTLIFETIMEFIELDSTONANOSECONDS Convert and require consistent units.
lifetimeFields = {'tau1', 'tau2', 'tauAvInt', 'tauAvAmp'};
infos = cell(numel(lifetimeFields), 1);
for i = 1:numel(lifetimeFields)
    f = lifetimeFields{i};
    [channelData.(f), infos{i}] = convertLifetimeImageToNanoseconds( ...
        channelData.(f), requestedUnit);
end
resolvedUnits = unique(cellfun(@(x) x.resolvedInputUnit, infos, ...
    'UniformOutput', false));
if numel(resolvedUnits) ~= 1
    error('processLowResSample:MixedLifetimeUnits', ...
        'Lifetime fields within one fluorophore channel resolve to mixed input units.');
end
summary = infos{1};
summary.fieldsChecked = lifetimeFields;
end

function unit = getLifetimeInputUnitForSample(config)
if isfield(config, 'resolvedLifetimeInputUnit')
    unit = config.resolvedLifetimeInputUnit;
else
    unit = config.lifetimeInputUnit;
end
end

function channelData = applyBottomCrop(channelData, keepFraction)
% Retains only the bottom KEEPFRACTION of every channel image's rows.
fields = fieldnames(channelData);
for i = 1:numel(fields)
    img = channelData.(fields{i});
    startRow = ceil(size(img, 1) * (1 - keepFraction));
    channelData.(fields{i}) = img(startRow:end, :);
end
end
