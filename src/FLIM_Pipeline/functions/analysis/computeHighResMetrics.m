function metricsRow = computeHighResMetrics(nadh, fad, thisCellMask, ...
    thisNucleiMask, thisMitoMask, thisCytoplasmMask, cellID, imageLabel, ...
    pixelSize_um, config, capabilities, wholeImageFormulas)
%COMPUTEHIGHRESMETRICS Per-cell FLIM metric extraction for the high-res branch.
%
%   METRICSROW = COMPUTEHIGHRESMETRICS(NADH, FAD, THISCELLMASK,
%   THISNUCLEIMASK, THISMITOMASK, THISCYTOPLASMMASK, CELLID, IMAGELABEL,
%   PIXELSIZE_UM, CONFIG, CAPABILITIES, WHOLEIMAGEFORMULAS) is the
%   top-level per-cell orchestrator for the high-resolution FLIM analysis
%   branch. It is called ONCE PER CELL by an outer loop (over connected
%   components of the whole-image cell mask - that loop and
%   cell-ID/labeling bookkeeping are NOT this function's responsibility,
%   see caller). It restricts every metric to the current cell via
%   THISCELLMASK / THISNUCLEIMASK / THISMITOMASK / THISCYTOPLASMMASK, and
%   flattens the results of the four per-cell analysis sub-functions plus
%   the cyto/mito metabolic indices into one flat scalar-field struct
%   (one row per cell).
%
%   PERFORMANCE (2026-08-30): the whole-image 2-D "formula images" (ORR,
%   NADH_MetInd, FLIRR) and the NADH/FAD tau_Av_Amp unit conversion
%   depend only on NADH/FAD, never on which cell is currently being
%   processed - since the caller invokes this function once per cell of
%   the SAME image, computing them here on every call was pure redundant
%   work (identical result every time). WHOLEIMAGEFORMULAS moves that
%   computation to the caller (PROCESSHIGHRESSAMPLE.m), which now computes
%   it exactly ONCE per image and passes the result through - eliminating
%   O(cells-per-image) redundant work for O(1) real work, with zero change
%   to any output value (verified bit-exact against the pre-optimization
%   baseline on real data - see VALIDATION_REPORT.md).
%
%   CONFIRMED BUG FIX - PER-CELL CYTO/MITO METRICS (read carefully): the
%   original script computed RedoxRatio_Cyto / NADHMetabolicIndex_Cyto /
%   FLIRR_Cyto / *_Lifetime_Avg_Cyto_ns (and the parallel _Mito fields)
%   from the WHOLE-IMAGE cytoplasm/mito mask, not from the current cell's
%   own cytoplasm/mito region - so every cell segmented from the same
%   image received an IDENTICAL value for these fields, which defeats the
%   purpose of a per-cell metric. This function uses THISCYTOPLASMMASK
%   and THISMITOMASK, which the caller has already isolated to the
%   current cell only, so these values are now genuinely per-cell.
%
%   CONFIRMED BUG FIX - FLIRR ZONAL COLUMNS RESTORED: the original
%   caller-side code read back the zonal FLIRR fields computed by
%   ANALYZEZONALMETABOLISM.m under a typo'd name ("FIRRRatio" /
%   "perinuclearFIRR", missing the "L"), so these three correctly
%   computed values were silently never copied into the final per-cell
%   output row. This function reads them under their correct spelling
%   (zonalStats.perinuclearFLIRR, zonalStats.peripheralFLIRR,
%   zonalStats.FLIRRRatio) and stores them as FLIRR_Perinuclear,
%   FLIRR_Peripheral, FLIRR_ZonalRatio_PeriNuc_to_Periph - three columns
%   beyond the 49-column historical reference schema, restored by this
%   fix. See ANALYZEZONALMETABOLISM.m for the full explanation.
%
%   Inputs:
%       nadh              - struct from LOADCHANNELIMAGES(labelDir,
%                            'highres') for the NADH channel; fields
%                            .events, .iSum, .aRel0, .aRel1, .tauAvAmp,
%                            each a 2-D numeric whole-image array.
%       fad               - struct from LOADCHANNELIMAGES(labelDir,
%                            'highres') for the FAD channel; same fields
%                            as NADH.
%       thisCellMask      - logical, whole-image size, true only within
%                            the current cell (isolated by the caller's
%                            per-cell loop from SEGMENTHIGHRESCELLS'
%                            whole-image .cellMask).
%       thisNucleiMask    - logical, whole-image size, true only for
%                            nuclei within the current cell.
%       thisMitoMask      - logical, whole-image size, true only for
%                            mitochondria within the current cell.
%       thisCytoplasmMask - logical, whole-image size, true only for
%                            cytoplasm within the current cell.
%       cellID            - scalar or string/char, this cell's identifier
%                            (assigned by the caller's per-cell loop).
%       imageLabel        - string/char, the source image's label
%                            (assigned by the caller).
%       pixelSize_um      - scalar, physical pixel size in micrometers
%                            per pixel (auto-detected upstream; never
%                            hardcoded).
%       config            - full pipeline config struct (GETDEFAULTCONFIG);
%                            only config.highRes.minBranchLength_um,
%                            config.highRes.perinuclearZoneWidth_um, and
%                            config.highRes.peripheralZoneWidth_um are
%                            consulted (by this function directly, or
%                            passed through to the analysis
%                            sub-functions).
%       capabilities      - cellstr subset of {'cell','nucleus','mito',
%                            'cytoplasm'} (2026-08-30) - from the
%                            segmentation method's result (see
%                            SEGMENTHIGHRESCELLS.m /
%                            SEGMENTHIGHRESCELLSCLASSICAL.m / a custom
%                            config.highRes.segmentationAdapter or legacy
%                            segmentationFcn). Whichever of
%                            'nucleus'/'mito' is ABSENT causes the
%                            corresponding metrics to be NaN-flagged
%                            rather than computed on a meaningless
%                            all-false mask - see MitoDataAvailable/
%                            ZonalDataAvailable in the output list below,
%                            and "GRACEFUL DEGRADATION" further down.
%       wholeImageFormulas - struct with fields .ORR, .NADH_MetInd, .FLIRR
%                            (2-D whole-image arrays, same size as
%                            NADH/FAD channel images) - computed ONCE per
%                            image by the caller (see PERFORMANCE note
%                            above), not by this function. NADH.tauAvAmp/
%                            FAD.tauAvAmp are expected to already be
%                            unit-scaled by the caller too (see
%                            PROCESSHIGHRESSAMPLE.m) - this function no
%                            longer re-checks/re-scales them.
%
%   Output METRICSROW is a flat scalar struct, one row per cell, with the
%   following fields (exact names, matching the historical 49-column
%   reference export plus 3 restored FLIRR zonal columns - see
%   ANALYZEZONALMETABOLISM.m for why they were missing):
%
%       CellID, ImageLabel,
%       MitoNetworkLength_um, MitoBranchLength_mean_um,
%       MitoFragmentationIndex, MitoBranchCount, MitoJunctionCount,
%       MitoEndpointCount, MitoFragmentCount, MitoGraphEdgeCount,
%       MitoArea_um2, MitoDensity_cellArea, CellArea_um2,
%       MitoNetworkValid, MitoNetworkHasEdges, MitoNetworkInvalidReason,
%       MitoNetworkLength_legacy_um, MitoBranchLength_mean_legacy_um,
%       MitoFragmentationIndex_legacy, MitoBranchCount_legacy,
%       MitoJunctionCount_legacy, MitoEndpointCount_legacy,
%       MitoSkeletonPixelCount_legacy,
%       NADH_Perinuclear_intensity_au, NADH_Peripheral_intensity_au,
%       NADH_intensity_ZonalRatio_PeriNuc_to_Periph,
%       NADH_Perinuclear_lifetime_ns, NADH_Peripheral_lifetime_ns,
%       NADH_Lifetime_ZonalRatio_PeriNuc_to_Periph,
%       RedoxRatio_Perinuclear, RedoxRatio_Peripheral,
%       RedoxRatio_ZonalIndex_PeriNuc_to_Periph,
%       ZonalPerinuclearPixelCount, ZonalPeripheralPixelCount,
%       ZonalOverlapPixelCount, ZonalPerinuclearCoverage_Cytoplasm,
%       ZonalPeripheralCoverage_Cytoplasm, ZonalHasPerinuclearSupport,
%       ZonalHasPeripheralSupport, ZonalHasNonOverlappingPairedSupport,
%       Mito_Perinuclear_density, Mito_Peripheral_density,
%       Mito_density_ZonalRatio,
%       NADH_Mito_Perinuclear_intensity_au, NADH_Mito_Peripheral_intensity_au,
%       NADH_Mito_ZonalRatio,
%       NADH_Mito_Perinuclear_lifetime_ns, NADH_Mito_Peripheral_lifetime_ns,
%       NADH_Mito_Lifetime_ZonalRatio,
%       RedoxRatio_Mito_Perinuclear, RedoxRatio_Mito_Peripheral,
%       RedoxRatio_Mito_ZonalIndex,
%       NADH_FAD_PearsonCorrelation, NADH_overlapping_FAD_MandersM1,
%       FAD_overlapping_NADH_MandersM2, NADH_overlapping_FAD_tMandersM1,
%       FAD_overlapping_NADH_tMandersM2, NADH_Mito_EnrichmentRatio,
%       FAD_Mito_EnrichmentRatio,
%       RedoxRatio_Cyto, NADHMetabolicIndex_Cyto, FLIRR_Cyto,
%       NADH_Lifetime_Avg_Cyto_ns, FAD_Lifetime_Avg_Cyto_ns,
%       RedoxRatio_Mito, NADHMetabolicIndex_Mito, FLIRR_Mito,
%       NADH_Lifetime_Avg_Mito_ns, FAD_Lifetime_Avg_Mito_ns,
%       FLIRR_Perinuclear, FLIRR_Peripheral,
%       FLIRR_ZonalRatio_PeriNuc_to_Periph,  (restored, see bug fix above)
%       MitoDataAvailable, ZonalDataAvailable  (2026-08-30, see
%           "GRACEFUL DEGRADATION" below)
%
%   GRACEFUL DEGRADATION (2026-08-30): when CAPABILITIES lacks 'mito', every
%   mitochondrial-network and mito-zonal metric (Mito*, *_Mito_*,
%   RedoxRatio_Mito_*) is set to NaN rather than computed on an all-false
%   mask - an all-false mito mask would otherwise silently produce
%   misleading ZEROS for density/branch-count-style fields (a real,
%   confirmed footgun: sum/count over an empty mask is legitimately 0, not
%   NaN, which looks exactly like "no mitochondria" rather than
%   "mitochondria weren't measured"). MitoDataAvailable records which case
%   applies. Likewise, when CAPABILITIES lacks 'nucleus', every
%   perinuclear/peripheral zonal metric (including the mito-zonal ones,
%   which also require a nucleus) is NaN-flagged and ZonalDataAvailable is
%   false - the same reasoning applies (ANALYZEZONALMETABOLISM.m's own
%   documented "empty zone = 0" convention is correct and preserved for a
%   genuinely nucleus-less CELL within an otherwise nucleus-capable run,
%   but must not be allowed to silently stand in for "this entire run
%   never had nucleus data to begin with"). The Cyto-suffixed metrics
%   (RedoxRatio_Cyto etc.) degrade to NaN automatically without a separate
%   flag, since MEAN(...,'omitnan') over an empty cytoplasm mask is
%   already unambiguously NaN, not a misleading zero.
%
%   Method: ORR / NADH_MetInd / FLIRR are whole-image formula images
%   computed with SAFERATIO (unsupported denominators become NaN, not
%   EPS-inflated values), and tauAvAmp is converted from its dataset-
%   validated source unit to nanoseconds - both computed once per image by the caller,
%   see PERFORMANCE above; cyto/mito metabolic indices are per-cell means
%   of these formula
%   images restricted to THISCYTOPLASMMASK/THISMITOMASK; the
%   mitochondrial skeleton is computed once via BWSKEL with a minimum
%   branch length derived from config.highRes.minBranchLength_um and
%   PIXELSIZE_UM; ANALYZEMITONETWORK reports graph-edge physical lengths,
%   endpoint/junction-cluster branches, and explicit legacy raster proxies;
%   ANALYZEZONALMETABOLISM,
%   ANALYZEMITOZONALDISTRIBUTION, and ANALYZECOLOCALIZATION are then
%   called with the per-cell masks, and their outputs are flattened
%   (with explicit renaming to the historical schema column names) into
%   METRICSROW.
%
%   Units: graph lengths/areas in micrometers/um^2 (via PIXELSIZE_UM),
%   graph fragmentation index in 1/um, and explicit legacy fragmentation
%   index in 1/pixel; all other ratio/index fields dimensionless;
%   lifetimes in nanoseconds.
%
%   See also LOADCHANNELIMAGES, SEGMENTHIGHRESCELLS, ANALYZEMITONETWORK,
%   ANALYZEZONALMETABOLISM, ANALYZEMITOZONALDISTRIBUTION,
%   ANALYZECOLOCALIZATION, GETDEFAULTCONFIG.

% Backward-compatible public-call behavior: the canonical batch caller
% supplies this cache once per image for performance. Older integrations
% that call the per-cell function directly may omit it; correctness is
% preserved by computing the identical cache for that call.
if nargin < 12 || isempty(wholeImageFormulas)
    wholeImageFormulas = computeMetabolicFormulaImages(nadh, fad);
end

%% Whole-image derived formula images (computed ONCE per image by the
%% caller - see PERFORMANCE note above - not recomputed here per cell).
%% NADH.tauAvAmp/FAD.tauAvAmp are likewise already unit-scaled by the
%% caller before this function is ever called.
ORR = wholeImageFormulas.ORR;
NADH_MetInd = wholeImageFormulas.NADH_MetInd;
FLIRR = wholeImageFormulas.FLIRR;

%% Cyto/mito metabolic indices (BUG FIX: per-cell masks, see header above)
RedoxRatio_Cyto = mean(ORR(thisCytoplasmMask), 'omitnan');
NADHMetabolicIndex_Cyto = mean(NADH_MetInd(thisCytoplasmMask), 'omitnan');
FLIRR_Cyto = mean(FLIRR(thisCytoplasmMask), 'omitnan');
NADH_Lifetime_Avg_Cyto_ns = mean(nadh.tauAvAmp(thisCytoplasmMask), 'omitnan');
FAD_Lifetime_Avg_Cyto_ns = mean(fad.tauAvAmp(thisCytoplasmMask), 'omitnan');

RedoxRatio_Mito = mean(ORR(thisMitoMask), 'omitnan');
NADHMetabolicIndex_Mito = mean(NADH_MetInd(thisMitoMask), 'omitnan');
FLIRR_Mito = mean(FLIRR(thisMitoMask), 'omitnan');
NADH_Lifetime_Avg_Mito_ns = mean(nadh.tauAvAmp(thisMitoMask), 'omitnan');
FAD_Lifetime_Avg_Mito_ns = mean(fad.tauAvAmp(thisMitoMask), 'omitnan');

%% Capability-gated per-cell analysis sub-functions (GRACEFUL DEGRADATION,
%% see function header) - only call a sub-function when the masks it needs
%% actually came from real segmentation data, never on an all-false
%% placeholder mask (which would silently produce misleading zeros for
%% count/density-style fields rather than an honest NaN).
MitoDataAvailable = ismember('mito', capabilities);
ZonalDataAvailable = ismember('nucleus', capabilities);

if MitoDataAvailable
    minBranchLength_px = round(config.highRes.minBranchLength_um / pixelSize_um);
    mitoSkeleton = bwskel(thisMitoMask, 'MinBranchLength', minBranchLength_px);
    networkStats = analyzeMitoNetwork(thisMitoMask, mitoSkeleton, thisCellMask, pixelSize_um);
else
    networkStats = nanMitoNetworkStats(thisCellMask, pixelSize_um);
end

% BUG FIX (2026-08-30, user-identified, confirmed against the original
% source): NADH.EVENTS/FAD.EVENTS are raw photon-COUNT images (used
% correctly elsewhere in this pipeline for SEGMENTATION - e.g.
% SEGMENTHIGHRESCELLS.m - since Cellpose/U-Net expect that channel).
% NADH.ISUM/FAD.ISUM are the actual fitted fluorophore INTENSITY images -
% confirmed against the original script's own inline comment
% ("NADH{2}="I_Sum", NAD(P)H fluorophore instensity" -
% High_resolution_FLIM_Analysis_Code.m line 206) and its own ORR formula
% (NADH{2}./(NADH{2}+FAD{2}), matching this pipeline's already-correct
% wholeImageFormulas.ORR = nadh.iSum./(nadh.iSum+fad.iSum) above).
% The three calls below previously passed NADH.EVENTS/FAD.EVENTS into
% *_intensity_au zonal columns, EnrichmentRatio, PearsonCorrelation, and
% Manders M1/M2/tM1/tM2 - genuinely intensity-based metrics that need the
% real intensity channel, not raw counts. This bug PRE-DATES this
% refactor (the original's own NADH_intensity_raw = NADH{1} = Events was
% passed to these same three functions - see High_resolution_FLIM_Analysis_Code.m
% lines 440, 512, 563) - it was faithfully ported, not introduced here,
% and is now corrected per an explicit, disclosed decision rather than
% preserved as "matching the original." See VALIDATION_REPORT.md for the
% full evidence and disclosed impact.
if ZonalDataAvailable
    zonalStats = analyzeZonalMetabolism(nadh.iSum, nadh.tauAvAmp, fad.iSum, ...
        ORR, NADH_MetInd, FLIRR, fad.tauAvAmp, thisCellMask, thisNucleiMask, ...
        pixelSize_um, config);
else
    zonalStats = nanZonalStats();
end

if ZonalDataAvailable && MitoDataAvailable
    mitoZonalStats = analyzeMitoZonalDistribution(nadh.iSum, nadh.tauAvAmp, ...
        fad.iSum, fad.tauAvAmp, thisMitoMask, thisCellMask, thisNucleiMask, ...
        pixelSize_um, config);
else
    mitoZonalStats = nanMitoZonalStats();
end

colocStats = analyzeColocalization(nadh.iSum, fad.iSum, thisMitoMask, ...
    thisCellMask, thisNucleiMask);

%% Flatten into the final historical schema (exact names - see header)
metricsRow = struct();
% BUG FIX (found via real execution): store as `string`, not plain `char`.
% struct2table's row-vs-cell representation of a char field depends on
% how many elements are in the struct array (a 1-element struct array
% gives a `char` table variable; a multi-element array with
% varying-length text gives a `cell` table variable) - concatenating a
% single-cell sample's table with a multi-cell sample's table then fails
% vertcat with "Dimensions of arrays being concatenated are not
% consistent." `string` does not have this ambiguity: struct2table always
% produces a consistent `string` table variable regardless of struct
% array size, so tables from different samples always vertcat cleanly.
metricsRow.CellID = string(cellID);
metricsRow.ImageLabel = string(imageLabel);
[centroidY, centroidX] = find(thisCellMask);
if isempty(centroidX)
    metricsRow.CentroidX_px = NaN;
    metricsRow.CentroidY_px = NaN;
    metricsRow.CentroidX_um = NaN;
    metricsRow.CentroidY_um = NaN;
else
    metricsRow.CentroidX_px = mean(centroidX);
    metricsRow.CentroidY_px = mean(centroidY);
    metricsRow.CentroidX_um = metricsRow.CentroidX_px * pixelSize_um;
    metricsRow.CentroidY_um = metricsRow.CentroidY_px * pixelSize_um;
end

% -- Mitochondrial network (publication graph metrics plus explicit legacy
%    proxies; see ANALYZEMITONETWORK.m) -------------------------------
metricsRow.MitoNetworkLength_um = networkStats.networkLength_um;
metricsRow.MitoBranchLength_mean_um = networkStats.branchLength_mean_um;
metricsRow.MitoFragmentationIndex = networkStats.fragmentationIndex;
metricsRow.MitoBranchCount = networkStats.branchCount;
metricsRow.MitoJunctionCount = networkStats.junctionCount;
metricsRow.MitoEndpointCount = networkStats.endpointCount;
metricsRow.MitoFragmentCount = networkStats.fragmentCount;
metricsRow.MitoGraphEdgeCount = networkStats.graphEdgeCount;
metricsRow.MitoArea_um2 = networkStats.mitoArea_um2;
metricsRow.MitoDensity_cellArea = networkStats.mitoDensity_cellArea;
metricsRow.CellArea_um2 = networkStats.cellArea_um2;
metricsRow.MitoNetworkValid = networkStats.valid;
metricsRow.MitoNetworkHasEdges = networkStats.hasEdges;
metricsRow.MitoNetworkInvalidReason = string(networkStats.invalidReason);
metricsRow.MitoNetworkLength_legacy_um = networkStats.networkLength_legacy_um;
metricsRow.MitoBranchLength_mean_legacy_um = networkStats.branchLength_mean_legacy_um;
metricsRow.MitoFragmentationIndex_legacy = networkStats.fragmentationIndex_legacy;
metricsRow.MitoBranchCount_legacy = networkStats.branchCount_legacy;
metricsRow.MitoJunctionCount_legacy = networkStats.junctionCount_legacy;
metricsRow.MitoEndpointCount_legacy = networkStats.endpointCount_legacy;
metricsRow.MitoSkeletonPixelCount_legacy = networkStats.skeletonPixelCount_legacy;

% -- Zonal metabolism (renamed from zonalStats' internal names) --
metricsRow.NADH_Perinuclear_intensity_au = zonalStats.perinuclearNADH;
metricsRow.NADH_Peripheral_intensity_au = zonalStats.peripheralNADH;
metricsRow.NADH_intensity_ZonalRatio_PeriNuc_to_Periph = zonalStats.NADHRatio;
metricsRow.NADH_Perinuclear_lifetime_ns = zonalStats.perinuclearNADHLifetime;
metricsRow.NADH_Peripheral_lifetime_ns = zonalStats.peripheralNADHLifetime;
metricsRow.NADH_Lifetime_ZonalRatio_PeriNuc_to_Periph = zonalStats.NADHLifetimeRatio;
metricsRow.RedoxRatio_Perinuclear = zonalStats.perinuclearRedoxRatio;
metricsRow.RedoxRatio_Peripheral = zonalStats.peripheralRedoxRatio;
metricsRow.RedoxRatio_ZonalIndex_PeriNuc_to_Periph = zonalStats.redoxRatioZonalIndex;
metricsRow.ZonalPerinuclearPixelCount = zonalStats.perinuclearPixelCount;
metricsRow.ZonalPeripheralPixelCount = zonalStats.peripheralPixelCount;
metricsRow.ZonalOverlapPixelCount = zonalStats.overlapPixelCount;
metricsRow.ZonalPerinuclearCoverage_Cytoplasm = zonalStats.perinuclearCoverage_cytoplasm;
metricsRow.ZonalPeripheralCoverage_Cytoplasm = zonalStats.peripheralCoverage_cytoplasm;
metricsRow.ZonalHasPerinuclearSupport = zonalStats.hasPerinuclearSupport;
metricsRow.ZonalHasPeripheralSupport = zonalStats.hasPeripheralSupport;
metricsRow.ZonalHasNonOverlappingPairedSupport = zonalStats.hasNonOverlappingPairedSupport;

% -- Mitochondrial zonal distribution --
metricsRow.Mito_Perinuclear_density = mitoZonalStats.perinuclearMitoDensity;
metricsRow.Mito_Peripheral_density = mitoZonalStats.peripheralMitoDensity;
metricsRow.Mito_density_ZonalRatio = mitoZonalStats.mitoZonalDensityRatio;
metricsRow.NADH_Mito_Perinuclear_intensity_au = mitoZonalStats.NADH_Mito_Perinuclear_intensity_au;
metricsRow.NADH_Mito_Peripheral_intensity_au = mitoZonalStats.NADH_Mito_Peripheral_intensity_au;
metricsRow.NADH_Mito_ZonalRatio = mitoZonalStats.NADH_Mito_ZonalRatio;
metricsRow.NADH_Mito_Perinuclear_lifetime_ns = mitoZonalStats.NADH_Mito_Perinuclear_lifetime_ns;
metricsRow.NADH_Mito_Peripheral_lifetime_ns = mitoZonalStats.NADH_Mito_Peripheral_lifetime_ns;
metricsRow.NADH_Mito_Lifetime_ZonalRatio = mitoZonalStats.NADH_Mito_Lifetime_ZonalRatio;
metricsRow.RedoxRatio_Mito_Perinuclear = mitoZonalStats.RedoxRatio_Mito_Perinuclear;
metricsRow.RedoxRatio_Mito_Peripheral = mitoZonalStats.RedoxRatio_Mito_Peripheral;
metricsRow.RedoxRatio_Mito_ZonalIndex = mitoZonalStats.RedoxRatio_Mito_ZonalIndex;

% -- Colocalization (colocStats fields already use final schema names) --
metricsRow.NADH_FAD_PearsonCorrelation = colocStats.NADH_FAD_PearsonCorrelation;
metricsRow.NADH_overlapping_FAD_MandersM1 = colocStats.NADH_overlapping_FAD_MandersM1;
metricsRow.FAD_overlapping_NADH_MandersM2 = colocStats.FAD_overlapping_NADH_MandersM2;
metricsRow.NADH_overlapping_FAD_tMandersM1 = colocStats.NADH_overlapping_FAD_tMandersM1;
metricsRow.FAD_overlapping_NADH_tMandersM2 = colocStats.FAD_overlapping_NADH_tMandersM2;
metricsRow.NADH_FAD_ThresholdedBinaryOverlapFraction = colocStats.NADH_FAD_ThresholdedBinaryOverlapFraction;
metricsRow.FAD_NADH_ThresholdedBinaryOverlapFraction = colocStats.FAD_NADH_ThresholdedBinaryOverlapFraction;
metricsRow.ColocalizationValidPixelCount = colocStats.ColocalizationValidPixelCount;
metricsRow.ColocalizationCytoplasmPixelCount = colocStats.ColocalizationCytoplasmPixelCount;
metricsRow.ColocalizationValidCoverage = colocStats.ColocalizationValidCoverage;
metricsRow.ColocalizationNADHThreshold_au = colocStats.ColocalizationNADHThreshold_au;
metricsRow.ColocalizationFADThreshold_au = colocStats.ColocalizationFADThreshold_au;
metricsRow.ColocalizationRegistrationVerified = colocStats.ColocalizationRegistrationVerified;
metricsRow.NADH_Mito_EnrichmentRatio = colocStats.NADH_Mito_EnrichmentRatio;
metricsRow.FAD_Mito_EnrichmentRatio = colocStats.FAD_Mito_EnrichmentRatio;

% -- Cyto/mito metabolic indices (BUG FIX: per-cell, see header above) --
metricsRow.RedoxRatio_Cyto = RedoxRatio_Cyto;
metricsRow.NADHMetabolicIndex_Cyto = NADHMetabolicIndex_Cyto;
metricsRow.FLIRR_Cyto = FLIRR_Cyto;
metricsRow.NADH_Lifetime_Avg_Cyto_ns = NADH_Lifetime_Avg_Cyto_ns;
metricsRow.FAD_Lifetime_Avg_Cyto_ns = FAD_Lifetime_Avg_Cyto_ns;
metricsRow.RedoxRatio_Mito = RedoxRatio_Mito;
metricsRow.NADHMetabolicIndex_Mito = NADHMetabolicIndex_Mito;
metricsRow.FLIRR_Mito = FLIRR_Mito;
metricsRow.NADH_Lifetime_Avg_Mito_ns = NADH_Lifetime_Avg_Mito_ns;
metricsRow.FAD_Lifetime_Avg_Mito_ns = FAD_Lifetime_Avg_Mito_ns;

% -- BUG FIX: FLIRR zonal columns restored (see header above and
% ANALYZEZONALMETABOLISM.m) - correctly-spelled source fields, three
% columns beyond the 49-column historical reference schema.
metricsRow.FLIRR_Perinuclear = zonalStats.perinuclearFLIRR;
metricsRow.FLIRR_Peripheral = zonalStats.peripheralFLIRR;
metricsRow.FLIRR_ZonalRatio_PeriNuc_to_Periph = zonalStats.FLIRRRatio;

% -- Graceful-degradation flags (2026-08-30, see header above) --
metricsRow.MitoDataAvailable = MitoDataAvailable;
metricsRow.ZonalDataAvailable = ZonalDataAvailable;

end

% -------------------------------------------------------------------
function networkStats = nanMitoNetworkStats(cellMask, pixelSize_um)
%NANMITONETWORKSTATS NaN-filled ANALYZEMITONETWORK-shaped struct for when
%'mito' is not in this cell's segmentation capabilities. cellArea_um2 does
%not depend on mitochondria at all, so it is computed for real rather than
%NaN'd - no reason to discard a perfectly valid whole-cell measurement.
networkStats = struct();
networkStats.networkLength_um = NaN;
networkStats.branchLength_mean_um = NaN;
networkStats.fragmentationIndex = NaN;
networkStats.branchCount = NaN;
networkStats.junctionCount = NaN;
networkStats.endpointCount = NaN;
networkStats.fragmentCount = NaN;
networkStats.graphEdgeCount = NaN;
networkStats.branchLengths_um = [];
networkStats.valid = false;
networkStats.invalidReason = 'mitochondrial_segmentation_unavailable';
networkStats.hasEdges = false;
networkStats.mitoArea_um2 = NaN;
networkStats.mitoDensity_cellArea = NaN;
networkStats.cellArea_um2 = sum(cellMask(:)) * pixelSize_um^2;
networkStats.skeletonPixelCount_legacy = NaN;
networkStats.networkLength_legacy_um = NaN;
networkStats.branchLength_mean_legacy_um = NaN;
networkStats.fragmentationIndex_legacy = NaN;
networkStats.branchCount_legacy = NaN;
networkStats.junctionCount_legacy = NaN;
networkStats.endpointCount_legacy = NaN;
end

% -------------------------------------------------------------------
function zonalStats = nanZonalStats()
%NANZONALSTATS NaN-filled ANALYZEZONALMETABOLISM-shaped struct for when
%'nucleus' is not in this cell's segmentation capabilities - only the
%fields COMPUTEHIGHRESMETRICS.m actually reads are included.
zonalStats = struct();
zonalStats.perinuclearNADH = NaN;
zonalStats.peripheralNADH = NaN;
zonalStats.NADHRatio = NaN;
zonalStats.perinuclearNADHLifetime = NaN;
zonalStats.peripheralNADHLifetime = NaN;
zonalStats.NADHLifetimeRatio = NaN;
zonalStats.perinuclearRedoxRatio = NaN;
zonalStats.peripheralRedoxRatio = NaN;
zonalStats.redoxRatioZonalIndex = NaN;
zonalStats.perinuclearFLIRR = NaN;
zonalStats.peripheralFLIRR = NaN;
zonalStats.FLIRRRatio = NaN;
zonalStats.perinuclearPixelCount = NaN;
zonalStats.peripheralPixelCount = NaN;
zonalStats.overlapPixelCount = NaN;
zonalStats.perinuclearCoverage_cytoplasm = NaN;
zonalStats.peripheralCoverage_cytoplasm = NaN;
zonalStats.hasPerinuclearSupport = false;
zonalStats.hasPeripheralSupport = false;
zonalStats.hasNonOverlappingPairedSupport = false;
end

% -------------------------------------------------------------------
function mitoZonalStats = nanMitoZonalStats()
%NANMITOZONALSTATS NaN-filled ANALYZEMITOZONALDISTRIBUTION-shaped struct
%for when 'mito' and/or 'nucleus' is not in this cell's segmentation
%capabilities (this sub-function needs both).
mitoZonalStats = struct();
mitoZonalStats.perinuclearMitoDensity = NaN;
mitoZonalStats.peripheralMitoDensity = NaN;
mitoZonalStats.mitoZonalDensityRatio = NaN;
mitoZonalStats.NADH_Mito_Perinuclear_intensity_au = NaN;
mitoZonalStats.NADH_Mito_Peripheral_intensity_au = NaN;
mitoZonalStats.NADH_Mito_ZonalRatio = NaN;
mitoZonalStats.NADH_Mito_Perinuclear_lifetime_ns = NaN;
mitoZonalStats.NADH_Mito_Peripheral_lifetime_ns = NaN;
mitoZonalStats.NADH_Mito_Lifetime_ZonalRatio = NaN;
mitoZonalStats.RedoxRatio_Mito_Perinuclear = NaN;
mitoZonalStats.RedoxRatio_Mito_Peripheral = NaN;
mitoZonalStats.RedoxRatio_Mito_ZonalIndex = NaN;
end
