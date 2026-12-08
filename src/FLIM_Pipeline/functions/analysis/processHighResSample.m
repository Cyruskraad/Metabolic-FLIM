function [cellRows, segResult, nadh, fad, cellLabelIndices] = processHighResSample(labelDir, label, pixelSize_um, config)
%PROCESSHIGHRESSAMPLE Segment and compute all per-cell metrics for one high-res sample.
%
%   [CELLROWS, SEGRESULT] = PROCESSHIGHRESSAMPLE(LABELDIR, LABEL,
%   PIXELSIZE_UM, CONFIG) loads the NADH/FAD channel images for one
%   sample-label folder pair, segments cells/nuclei/mitochondria/
%   cytoplasm with the U-Net pipeline, isolates each individual cell from
%   the whole-image masks, and computes every per-cell metric for each
%   one.
%
%   This function owns the per-cell loop (isolating one connected
%   component of the whole-image cell mask at a time) that the original
%   High_resolution_FLIM_Analysis_Code.m had inline in its main script
%   body; COMPUTEHIGHRESMETRICS itself only ever sees one already-isolated
%   cell's masks, by design (see its help header). It also computes the
%   whole-image ORR/NADH_MetInd/FLIRR formula images and the tau_Av_Amp
%   unit-scaling once here, before the loop, and passes them into every
%   COMPUTEHIGHRESMETRICS call (see its PERFORMANCE note) rather than
%   letting that function recompute identical results once per cell.
%
%   SEGMENTATION EXTENSIBILITY: config.highRes.segmentationAdapter is the
%   preferred common custom-model hook and receives a versioned context
%   struct. The legacy branch-specific segmentationFcn hook remains
%   supported. Both bypass SEGMENTHIGHRESCELLS.m. The result's
%   `capabilities` field (required - a
%   cellstr subset of {'cell','nucleus','mito','cytoplasm'}) determines
%   which downstream metrics are computed for real vs. NaN-flagged as
%   unavailable: a nucleus-less segmentation treats every whole-cell
%   connected component as a valid cell (rather than requiring a nucleus,
%   as the AI path does) and cytoplasm is derived as cellMask & ~nucleiMask
%   when a nucleus mask exists but no dedicated cytoplasm class does. See
%   docs/SEGMENTATION_ADAPTERS.md for the full contract and examples.
%
%   Inputs:
%       labelDir     - struct with fields .nadhPath, .fadPath (from
%                      DISCOVERDATASET's dataset.labelDirs entries).
%       label        - string/char, the sample/image label.
%       pixelSize_um - scalar, physical pixel size (um/pixel).
%       config       - full pipeline config struct (GETDEFAULTCONFIG).
%
%   Outputs:
%       cellRows  - struct array, one element per valid cell in this
%                   image, each element being one COMPUTEHIGHRESMETRICS
%                   output row (scalar fields). Empty struct array (0x0)
%                   if no valid cells were segmented - callers must
%                   handle this without erroring (a normal, valid result
%                   for a sparse/empty field of view).
%       segResult - struct from SEGMENTHIGHRESCELLS (cellMask, nucleiMask,
%                   mitoMask, cytoplasmMask), returned so the caller can
%                   save QC overlays without re-running segmentation.
%       nadh, fad - the loaded channel-image structs (see
%                   LOADCHANNELIMAGES), returned (2026-08-30, matching the
%                   low-res branch's PROCESSLOWRESSAMPLE.m) so the caller
%                   can render the real-intensity-background mask overlay
%                   (RENDERHIGHRESMASKOVERLAY) without reloading from disk.
%       cellLabelIndices - instance-label value for each returned cell row,
%                   including gaps when instances are skipped.
%
%   See also LOADCHANNELIMAGES, SEGMENTHIGHRESCELLS, COMPUTEHIGHRESMETRICS,
%   RENDERHIGHRESMASKOVERLAY, RUN_FLIM_ANALYSIS.

nadh = loadChannelImages(labelDir.nadhPath, 'highres');
fad  = loadChannelImages(labelDir.fadPath,  'highres');

% PERFORMANCE (2026-08-30): the whole-image ORR/NADH_MetInd/FLIRR formula
% images and the validated tau_Av_Amp unit conversion depend only on
% NADH/FAD, never on which cell is being processed - computed ONCE here,
% before the per-cell loop below, instead of redundantly once per cell
% inside COMPUTEHIGHRESMETRICS.m (its previous behavior; see that
% function's PERFORMANCE note for the full rationale). Verified bit-exact
% against the pre-optimization baseline on real data.
requestedLifetimeUnit = getLifetimeInputUnitForSample(config);
[nadh.tauAvAmp, nadhLifetimeInfo] = convertLifetimeImageToNanoseconds( ...
    nadh.tauAvAmp, requestedLifetimeUnit);
[fad.tauAvAmp, fadLifetimeInfo] = convertLifetimeImageToNanoseconds( ...
    fad.tauAvAmp, requestedLifetimeUnit);
if ~strcmp(nadhLifetimeInfo.resolvedInputUnit, fadLifetimeInfo.resolvedInputUnit)
    error('processHighResSample:MixedLifetimeUnits', ...
        'NADH and FAD lifetime TIFFs resolve to different input units.');
end
wholeImageFormulas = computeMetabolicFormulaImages(nadh, fad);

if isfield(config.highRes, 'segmentationAdapter') && ...
        ~isempty(config.highRes.segmentationAdapter)
    adapterContext = buildSegmentationAdapterContext('highres', label, ...
        pixelSize_um, nadh, fad, config.highRes);
    rawAdapterResult = config.highRes.segmentationAdapter(adapterContext);
    segResult = normalizeSegmentationAdapterResult(rawAdapterResult, adapterContext);
elseif isfield(config.highRes, 'segmentationFcn') && ~isempty(config.highRes.segmentationFcn)
    segResult = config.highRes.segmentationFcn(nadh.events, config);
else
    segResult = segmentHighResCells(nadh.events, config);
end
segResult = validateSegmentationResult(segResult, 'highres', size(nadh.events));
if ~isfield(segResult, 'provenance')
    provenanceMethod = 'custom';
    if isfield(segResult, 'segmentationMethodUsed')
        provenanceMethod = segResult.segmentationMethodUsed;
    end
    segResult.provenance = buildBuiltinSegmentationProvenance( ...
        'highres', provenanceMethod, config);
end

hasNucleus = ismember('nucleus', segResult.capabilities);
hasCytoplasm = ismember('cytoplasm', segResult.capabilities);

% QC / consensus-guidelines disclosure (2026-08-31, opt-in,
% config.qc.enabled) AND phasor analysis (2026-08-31, opt-in,
% config.phasor.enabled): the high-res branch's required token set
% (GETTOKENLIST('highres')) does not include Xi^2/Tau[1]/Tau[2] - loaded
% here via the gracefully-degrading LOADOPTIONALHIGHRESFITQUALITYTOKENS.m
% instead of LOADCHANNELIMAGES.m (which would error hard on any real
% dataset missing these files). ONE call serves BOTH features (Xi^2 for
% QC, Tau[1]/Tau[2] for phasor) since they need the same optional-loader
% mechanism - triggered if EITHER is enabled. Loaded ONCE per sample
% (matching how wholeImageFormulas is computed once, above), not per cell.
qcEnabled = isfield(config, 'qc') && config.qc.enabled;
phasorEnabled = isfield(config, 'phasor') && config.phasor.enabled;
hasXi2 = false;
hasTauForPhasor = false;
xi2Images = struct('nadh', [], 'fad', []);
tauImages = struct('nadhTau1', [], 'nadhTau2', [], 'fadTau1', [], 'fadTau2', []);
if qcEnabled || phasorEnabled
    [hasXi2, hasTauForPhasor, xi2Images, tauImages] = loadOptionalHighResFitQualityTokens(labelDir, config);
    if hasTauForPhasor
        % Same verified source-unit-to-nanoseconds conversion already applied
        % to nadh.tauAvAmp/fad.tauAvAmp above (real TIFF Tau[1]/Tau[2]
        % pixel values are ~1e-9, i.e. raw SECONDS, the same magnitude
        % issue PROCESSLOWRESSAMPLE.m's own BUG FIX addressed for its
        % four lifetime fields) - required so COMPUTEPHASORCOORDINATES.m
        % receives ns, its documented/expected unit, matching every other
        % lifetime field in this pipeline.
        tauImages.nadhTau1 = convertLifetimeImageToNanoseconds( ...
            tauImages.nadhTau1, requestedLifetimeUnit);
        tauImages.nadhTau2 = convertLifetimeImageToNanoseconds( ...
            tauImages.nadhTau2, requestedLifetimeUnit);
        tauImages.fadTau1 = convertLifetimeImageToNanoseconds( ...
            tauImages.fadTau1, requestedLifetimeUnit);
        tauImages.fadTau2 = convertLifetimeImageToNanoseconds( ...
            tauImages.fadTau2, requestedLifetimeUnit);
    end
end

% Phasor analysis: one laser-repetition-rate resolution per SAMPLE (not
% per cell - the rate is a whole-acquisition property), matching
% PROCESSLOWRESSAMPLE.m's own pattern.
laserRepRateMHz = NaN;
if phasorEnabled
    [laserRepRateMHz, rateWarning] = resolveLaserRepRateForSample(label, config);
    if ~isempty(rateWarning)
        logMessage(config, 'warning', 'processHighResSample:LaserRateFallback', '%s', rateWarning);
    end
end

% Version 1.0.1: optional exclusion of failed pixel fits after segmentation;
% the whole-image formulas are rebuilt from the masked maps.
if qcEnabled && isfield(config.qc, 'excludeFailedFitPixels') && config.qc.excludeFailedFitPixels
    if hasXi2
        [nadh, fad] = applyFitQualityPixelExclusion(nadh, fad, xi2Images.nadh, ...
            xi2Images.fad, config.qc.xi2FailThreshold);
        wholeImageFormulas = computeMetabolicFormulaImages(nadh, fad);
    else
        logMessage(config, 'warning', 'processHighResSample:NoChiSquaredForExclusion', ...
            'Chi-squared maps are missing for %s; failed pixel fits were not excluded.', label);
    end
end

cellRows = struct([]);
cellLabelIndices = zeros(0, 1);
nInstances = max(segResult.instanceLabels(:));

for c = 1:nInstances
    thisCellMask = segResult.instanceLabels == c;

    thisNucleiMask = segResult.nucleiMask & thisCellMask;
    thisMitoMask   = segResult.mitoMask   & thisCellMask;
    if hasCytoplasm
        thisCytoplasmMask = segResult.cytoplasmMask & thisCellMask;
    elseif hasNucleus
        % No dedicated cytoplasm mask from this segmentation method - the
        % same derivation ANALYZECOLOCALIZATION.m already uses internally
        % (cellMask & ~nucleiMask), applied here too so the explicit
        % Cyto-suffixed metrics in COMPUTEHIGHRESMETRICS.m stay available
        % whenever a nucleus mask exists, even without a separate
        % cytoplasm class.
        thisCytoplasmMask = thisCellMask & ~thisNucleiMask;
    else
        % Neither nucleus nor cytoplasm available (e.g. the classical
        % cell-only fallback, or a simpler custom model) - leave it
        % empty; COMPUTEHIGHRESMETRICS.m NaN-flags the Cyto-suffixed
        % metrics via ZonalDataAvailable rather than guessing.
        thisCytoplasmMask = false(size(thisCellMask));
    end

    % A "cell" with no nucleus at all is not a valid segmented cell for
    % this branch's biology (mirrors the original's requirement that a
    % valid cell region contain both nucleus and cytoplasm) - skip it
    % rather than emitting a degenerate all-NaN row. This gate only
    % applies when a nucleus mask actually exists to check; a
    % segmentation method that never provides 'nucleus' (e.g. the
    % classical cell-only fallback) treats every whole-cell connected
    % component as a valid cell instead - see COMPUTEHIGHRESMETRICS.m's
    % ZonalDataAvailable/MitoDataAvailable flags for how the resulting
    % missing-mask metrics are surfaced.
    if hasNucleus && (~any(thisNucleiMask(:)) || ~any(thisCytoplasmMask(:)))
        continue;
    end

    % BUG FIX (found via real execution against a second real dataset,
    % ExampleCells-P6-90P-00h, whose labels contain spaces e.g. "Control_2nd
    % PD_40 MHz_1"): the original script's CellID strings have all
    % whitespace REMOVED (not replaced with underscore - confirmed by
    % comparing against the real historical CellNetworkTable.xlsx, e.g.
    % historical "Control_2ndPD_40MHz_1_Cell1" vs this pipeline's
    % previous unsanitized "Control_2nd PD_40 MHz_1_Cell1"). ImageLabel
    % itself is NOT sanitized this way (confirmed identical, spaces and
    % all, between historical and new output) - only the CellID string.
    sanitizedLabel = regexprep(label, '\s', '');
    cellID = sprintf('%s_Cell%d', sanitizedLabel, c);
    row = computeHighResMetrics(nadh, fad, thisCellMask, thisNucleiMask, ...
        thisMitoMask, thisCytoplasmMask, cellID, label, pixelSize_um, config, ...
        segResult.capabilities, wholeImageFormulas);

    % PROVENANCE (2026-08-30, external review item 8): record which
    % segmentation method actually produced this row - 'ai' or
    % 'classical' - and, when a fallback occurred, why. Previously only
    % logged to the console (see SEGMENTHIGHRESCELLS.m), never persisted
    % into the exported CellNetworkTable, so a researcher had no way to
    % tell after the fact which rows came from the weaker classical
    % fallback instead of the real AI segmentation. Stored as `string`
    % (not `char`), matching CellID/ImageLabel's own established fix
    % below (see their BUG FIX comment) - a struct array whose text
    % fields vary between `char` and `cell` representations across
    % elements breaks STRUCT2TABLE's later vertcat. A custom
    % A common segmentationAdapter must provide detailed provenance. A
    % legacy segmentationFcn may omit it and then receives conservative
    % 'custom'/empty compatibility values.
    if isfield(segResult, 'segmentationMethodUsed')
        row.SegmentationMethodUsed = string(segResult.segmentationMethodUsed);
    else
        row.SegmentationMethodUsed = "custom";
    end
    if isfield(segResult, 'segmentationFallbackReason')
        row.SegmentationFallbackReason = string(segResult.segmentationFallbackReason);
    else
        row.SegmentationFallbackReason = "";
    end
    if isfield(segResult, 'provenance')
        row.SegmentationAdapterName = string(segResult.provenance.adapterName);
        row.SegmentationAdapterVersion = string(segResult.provenance.adapterVersion);
        row.SegmentationModelId = string(segResult.provenance.modelId);
        row.SegmentationModelSHA256 = string(segResult.provenance.modelSHA256);
    else
        row.SegmentationAdapterName = "";
        row.SegmentationAdapterVersion = "";
        row.SegmentationModelId = "";
        row.SegmentationModelSHA256 = "";
    end
    % QC flag (2026-12): a cell cut by the field edge has truncated area,
    % network and peripheral band (the edge is not a cell boundary).
    row.TouchesImageBorder = any(thisCellMask([1 end], :), 'all') || ...
        any(thisCellMask(:, [1 end]), 'all');
    row.LifetimeInputUnitResolved = string(nadhLifetimeInfo.resolvedInputUnit);
    row.LifetimeScaleToNanoseconds = nadhLifetimeInfo.scaleToNanoseconds;

    % QC / consensus-guidelines disclosure (2026-08-31, opt-in,
    % config.qc.enabled) - see the qcEnabled/hasXi2/xi2Images setup above.
    % Events-mean (photon-count SNR proxy) uses the ALWAYS-loaded
    % nadh.events/fad.events, so it only needs qcEnabled. NADH_X2/FAD_X2
    % are NaN-flagged (not omitted) when hasXi2 is false, matching the
    % MitoDataAvailable/ZonalDataAvailable NaN-flag convention in
    % computeHighResMetrics.m - every row from this function must have an
    % IDENTICAL field set regardless of per-sample hasXi2, since
    % run_flim_analysis.m concatenates cellRows struct arrays ACROSS
    % samples via [allCellRows{:}], which requires uniform fields; a
    % row present/absent field pattern that varied by sample would break
    % that concatenation.
    if qcEnabled
        row.NADH_Events_mean = mean(nadh.events(thisCellMask), 'omitnan');
        row.FAD_Events_mean = mean(fad.events(thisCellMask), 'omitnan');
        if hasXi2
            [row.NADH_X2, row.NADH_X2_FracFail] = summarizeCellChiSquare( ...
                thisCellMask, xi2Images.nadh, config.qc.xi2FailThreshold);
            [row.FAD_X2, row.FAD_X2_FracFail] = summarizeCellChiSquare( ...
                thisCellMask, xi2Images.fad, config.qc.xi2FailThreshold);
        else
            row.NADH_X2 = NaN;
            row.FAD_X2 = NaN;
            row.NADH_X2_FracFail = NaN;
            row.FAD_X2_FracFail = NaN;
        end
        row.FitQualityDataAvailable = hasXi2;
    end

    % Phasor analysis (2026-08-31, opt-in, config.phasor.enabled) - see
    % the qcEnabled/phasorEnabled/hasTauForPhasor/tauImages/
    % laserRepRateMHz setup above. Per-cell mean of the (already
    % ns-converted, see above) tau1/tau2 images and the aRel0/aRel1
    % IMAGES (nadh.aRel0/nadh.aRel1/fad.aRel0/fad.aRel1 are
    % ALREADY unconditionally loaded, part of GETTOKENLIST('highres')'s
    % required set) over thisCellMask, then the same closed-form transform
    % PROCESSLOWRESSAMPLE.m uses. NaN-flagged (not omitted) when
    % hasTauForPhasor is false, matching the same cross-sample
    % concatenation-safety reasoning as the QC block above (every row
    % from this function must have an IDENTICAL field set).
    if phasorEnabled
        if hasTauForPhasor
            nadhTau1Mean = mean(tauImages.nadhTau1(thisCellMask), 'omitnan');
            nadhTau2Mean = mean(tauImages.nadhTau2(thisCellMask), 'omitnan');
            fadTau1Mean = mean(tauImages.fadTau1(thisCellMask), 'omitnan');
            fadTau2Mean = mean(tauImages.fadTau2(thisCellMask), 'omitnan');
            nadhARel0Mean = mean(nadh.aRel0(thisCellMask), 'omitnan');
            nadhARel1Mean = mean(nadh.aRel1(thisCellMask), 'omitnan');
            fadARel0Mean = mean(fad.aRel0(thisCellMask), 'omitnan');
            fadARel1Mean = mean(fad.aRel1(thisCellMask), 'omitnan');
            [row.NADH_Phasor_G, row.NADH_Phasor_S] = computePhasorCoordinates( ...
                nadhTau1Mean, nadhTau2Mean, nadhARel0Mean, nadhARel1Mean, laserRepRateMHz);
            [row.FAD_Phasor_G, row.FAD_Phasor_S] = computePhasorCoordinates( ...
                fadTau1Mean, fadTau2Mean, fadARel0Mean, fadARel1Mean, laserRepRateMHz);
        else
            row.NADH_Phasor_G = NaN;
            row.NADH_Phasor_S = NaN;
            row.FAD_Phasor_G = NaN;
            row.FAD_Phasor_S = NaN;
        end
    end

    if isempty(cellRows)
        cellRows = row;
    else
        cellRows(end+1) = row; %#ok<AGROW>
    end
    cellLabelIndices(end+1, 1) = c; %#ok<AGROW>
end

end

function unit = getLifetimeInputUnitForSample(config)
if isfield(config, 'resolvedLifetimeInputUnit')
    unit = config.resolvedLifetimeInputUnit;
else
    unit = config.lifetimeInputUnit;
end
end
