function [role, unit, definition] = describeSingleCellColumn(name, mode)
%DESCRIBESINGLECELLCOLUMN Role, unit and definition of a single-cell column.
%
%   [ROLE, UNIT, DEFINITION] = DESCRIBESINGLECELLCOLUMN(NAME, MODE) returns
%   the data-dictionary entry for one column of SingleCellTable.csv. ROLE
%   is "identifier", "metadata", "measurement", "quality" or "support".
%   I_N and I_F are the fitted intensities (I_Sum) of the NAD(P)H and FAD
%   channels; A_rel(0) and Tau[1] belong to the short component and
%   A_rel(1) and Tau[2] to the long component of each channel. Means are
%   finite means over the named mask of one cell. MODE is 'lowres' or
%   'highres'; whole-cell Large_FOV masks include the nucleus.
%
%   See also BUILDSINGLECELLTABLE.

name = char(name);
entries = dictionaryEntries();
if isKey(entries, name)
    entry = entries(name);
    role = string(entry{1});
    unit = string(entry{2});
    definition = string(entry{3});
else
    [role, unit, definition] = describeByPattern(name);
end
if strcmp(char(mode), 'lowres') && any(strcmp(name, {'ORR', 'ORR_RatioOfSums', ...
        'NormalizedRedoxRatio', 'NADH_MetInd', 'FLIRR1', 'FLIRR2', 'TauAvInt_NADH', ...
        'TauAvAmp_NADH', 'TauAvInt_FAD', 'TauAvAmp_FAD'}))
    definition = definition + " Large_FOV whole-cell masks include the nucleus.";
end
end

function entries = dictionaryEntries()
persistent cache
if ~isempty(cache)
    entries = cache;
    return;
end
d = {
% Identifiers and metadata
'cell_id', 'identifier', '', 'Cell identifier from the canonical per-cell table; custom segmentation functions can supply their own identifiers. Use mask_label and mask_path to locate the measured cell.'
'image_name', 'identifier', '', 'Field (acquisition) label, the folder name under NADH/ and FAD/.'
'group', 'metadata', '', 'Condition group assigned from the field label by the grouping settings; empty when the label matches no group.'
'mask_label', 'identifier', 'label', 'Positive integer value identifying the measured cell in the field cell-label image; recorded during segmentation and matched by image_name and cell_id. Missing when no unambiguous mapping is available.'
'mask_path', 'metadata', '', 'Path to the field cell-label TIFF relative to the run output directory; empty when mask export was disabled or the mapping is unavailable. The label-mask JSON records its SHA-256.'
'dish', 'metadata', '', 'Dish of the field, <group>/<token>, with the token taken from the label by stats.acquisitionAware.dishPattern; matches DishID in the acquisition-aware statistics.'
'repetition_rate_MHz', 'metadata', 'MHz', 'Laser repetition rate parsed from the field label by stats.acquisitionAware.repetitionRatePattern.'
'branch', 'metadata', '', 'Analysis branch selected from the pixel size: Large_FOV (1 um/pixel or coarser) or highres.'
'pixel_size_um', 'metadata', 'um/pixel', 'Isotropic pixel size read from the TIFF resolution tags and validated in both channels.'
'centroid_x_um', 'metadata', 'um', 'Column centroid of the cell mask in MATLAB pixel coordinates (centre of the first column = 1) times the pixel size.'
'centroid_y_um', 'metadata', 'um', 'Row centroid of the cell mask in MATLAB pixel coordinates (centre of the first row = 1) times the pixel size.'
'touches_image_border', 'metadata', 'logical', 'True when the cell mask touches the field edge, so area and peripheral values cover only the in-field part.'
'qc_flagged', 'quality', 'logical', 'True when the cell fails a fit-quality rule of the run (median pixel chi-squared at or above the fail threshold or mean photon count below the minimum in either channel). Flags annotate cells and exclude none unless the run excluded them.'
% Large_FOV whole-cell endpoints
'ORR', 'measurement', 'dimensionless', 'Optical redox ratio, mean over the valid pixels of the cell of the pixelwise ratio I_N/I_F; increases as the NAD(P)H/FAD balance becomes more reduced; unbounded.'
'ORR_RatioOfSums', 'measurement', 'dimensionless', 'Ratio of summed intensities sum(I_N)/sum(I_F) over the valid pixels of the cell; same orientation as ORR.'
'NormalizedRedoxRatio', 'measurement', 'dimensionless', 'Normalized optical redox ratio FAD/(NAD(P)H+FAD) from summed intensities, sum(I_F)/(sum(I_N)+sum(I_F)) = 1/(1+ORR_RatioOfSums); between 0 and 1; opposite orientation to ORR. Derived in this table only; not used by the statistics of the run.'
'NADH_MetInd', 'measurement', 'dimensionless', 'NAD(P)H free-to-bound amplitude ratio (NMI), mean of the pixelwise NAD(P)H A_rel(0)/A_rel(1); increases with the free fraction.'
'FLIRR1', 'measurement', 'dimensionless', 'FLIRR, mean of the pixelwise ratio of the bound NAD(P)H to the bound FAD amplitude fraction, NAD(P)H A_rel(1)/FAD A_rel(0).'
'FLIRR2', 'measurement', 'dimensionless', 'Mean of the pixelwise ratio NAD(P)H A_rel(1)/FAD A_rel(1).'
'TauAvAmp_NADH', 'measurement', 'ns', 'Mean of the fitted amplitude-weighted NAD(P)H lifetime tau_Av_Amp = sum(a_i tau_i)/sum(a_i).'
'TauAvInt_NADH', 'measurement', 'ns', 'Mean of the fitted intensity-weighted NAD(P)H lifetime tau_Av_Int = sum(a_i tau_i^2)/sum(a_i tau_i).'
'TauAvAmp_FAD', 'measurement', 'ns', 'Mean of the fitted amplitude-weighted FAD lifetime tau_Av_Amp.'
'TauAvInt_FAD', 'measurement', 'ns', 'Mean of the fitted intensity-weighted FAD lifetime tau_Av_Int.'
'NADH_t_free', 'measurement', 'ns', 'Mean NAD(P)H short lifetime Tau[1] (free NAD(P)H).'
'NADH_t_bound', 'measurement', 'ns', 'Mean NAD(P)H long lifetime Tau[2] (protein-bound NAD(P)H).'
'FAD_t_free', 'measurement', 'ns', 'Mean FAD long lifetime Tau[2] (free FAD).'
'FAD_t_bound', 'measurement', 'ns', 'Mean FAD short lifetime Tau[1] (protein-bound FAD).'
'NADH_a_free', 'measurement', 'fraction', 'Mean NAD(P)H amplitude fraction A_rel(0) of the short (free) component.'
'NADH_a_bound', 'measurement', 'fraction', 'Mean NAD(P)H amplitude fraction A_rel(1) of the long (bound) component.'
'FAD_a_free', 'measurement', 'fraction', 'Mean FAD amplitude fraction A_rel(1) of the long (free) component.'
'FAD_a_bound', 'measurement', 'fraction', 'Mean FAD amplitude fraction A_rel(0) of the short (bound) component.'
'NADH_X2', 'quality', 'dimensionless', 'Median chi-squared of the NAD(P)H pixel fits in the cell (fit quality, not an endpoint; a mean before version 1.0.1).'
'FAD_X2', 'quality', 'dimensionless', 'Median chi-squared of the FAD pixel fits in the cell (fit quality, not an endpoint; a mean before version 1.0.1).'
'NADH_X2_FracFail', 'quality', 'fraction', 'Fraction of the cell''s NAD(P)H pixel fits with chi-squared at or above qc.xi2FailThreshold; these pixels are excluded from all NAD(P)H fitted values when qc.excludeFailedFitPixels is true.'
'FAD_X2_FracFail', 'quality', 'fraction', 'Fraction of the cell''s FAD pixel fits with chi-squared at or above qc.xi2FailThreshold; these pixels are excluded from all FAD fitted values when qc.excludeFailedFitPixels is true.'
'NADH_Events_mean', 'quality', 'photons', 'Mean NAD(P)H photon count (Events) per pixel in the cell; a single-channel value, listed only when stats.includeChannelIntensityEndpoints is true.'
'FAD_Events_mean', 'quality', 'photons', 'Mean FAD photon count (Events) per pixel in the cell; a single-channel value, listed only when stats.includeChannelIntensityEndpoints is true.'
'NADH_Intensity_au', 'measurement', 'a.u.', 'Mean fitted NAD(P)H intensity I_N; a single-channel value, listed only when stats.includeChannelIntensityEndpoints is true.'
'FAD_Intensity_au', 'measurement', 'a.u.', 'Mean fitted FAD intensity I_F; a single-channel value, listed only when stats.includeChannelIntensityEndpoints is true.'
'Area_px', 'measurement', 'pixels', 'Cell mask area in pixels; truncated for cells cut by the field edge.'
'Eccentricity', 'measurement', 'dimensionless', 'Eccentricity of the ellipse with the same second moments as the cell mask.'
'Circularity', 'measurement', 'dimensionless', 'Circularity of the cell mask, 4*pi*area/perimeter^2.'
'OMI_Index', 'measurement', 'dimensionless', 'Within-field OMI index, ORR/mean(ORR) + TauAvAmp_NADH/mean(TauAvAmp_NADH) - TauAvAmp_FAD/mean(TauAvAmp_FAD), means taken over the cells of the same field; compare cells within a field only.'
'OMI_WithinImageNormalized', 'measurement', 'dimensionless', 'Same values as OMI_Index under a name that states the within-field normalization.'
% High-resolution compartment endpoints
'CellArea_um2', 'measurement', 'um^2', 'Cell mask area; truncated for cells cut by the field edge.'
'NADHMetabolicIndex_Cyto', 'measurement', 'dimensionless', 'Mean pixelwise NAD(P)H free-to-bound amplitude ratio, A_rel(0)/A_rel(1), over the cytoplasm of the cell.'
'NADHMetabolicIndex_Mito', 'measurement', 'dimensionless', 'Mean pixelwise NAD(P)H free-to-bound amplitude ratio, A_rel(0)/A_rel(1), over the mitochondrial pixels of the cell.'
'FLIRR_Cyto', 'measurement', 'dimensionless', 'Mean pixelwise FLIRR, NAD(P)H A_rel(1)/FAD A_rel(0), over the cytoplasm of the cell.'
'FLIRR_Mito', 'measurement', 'dimensionless', 'Mean pixelwise FLIRR, NAD(P)H A_rel(1)/FAD A_rel(0), over the mitochondrial pixels of the cell.'
'NADH_Lifetime_Avg_Cyto_ns', 'measurement', 'ns', 'Mean NAD(P)H tau_Av_Amp over the cytoplasm of the cell.'
'FAD_Lifetime_Avg_Cyto_ns', 'measurement', 'ns', 'Mean FAD tau_Av_Amp over the cytoplasm of the cell.'
'NADH_Lifetime_Avg_Mito_ns', 'measurement', 'ns', 'Mean NAD(P)H tau_Av_Amp over the mitochondrial pixels of the cell.'
'FAD_Lifetime_Avg_Mito_ns', 'measurement', 'ns', 'Mean FAD tau_Av_Amp over the mitochondrial pixels of the cell.'
% Mitochondrial network
'MitoNetworkLength_um', 'measurement', 'um', 'Length of the pruned mitochondrial skeleton, sum of 8-neighbour edge lengths (s axial, sqrt(2)s diagonal).'
'MitoBranchLength_mean_um', 'measurement', 'um', 'Mean length of skeleton branches between endpoint and junction clusters.'
'MitoFragmentationIndex', 'measurement', '1/um', 'Number of skeleton fragments divided by network length.'
'MitoBranchCount', 'measurement', 'count', 'Number of skeleton branches between endpoint and junction clusters.'
'MitoJunctionCount', 'measurement', 'count', 'Number of junction clusters of the skeleton.'
'MitoEndpointCount', 'measurement', 'count', 'Number of endpoint clusters of the skeleton.'
'MitoFragmentCount', 'measurement', 'count', 'Number of 8-connected components of the pruned skeleton.'
'MitoGraphEdgeCount', 'support', 'count', 'Number of edges of the 8-neighbour skeleton graph.'
'MitoArea_um2', 'measurement', 'um^2', 'Area of the mitochondrial mask of the cell.'
'MitoDensity_cellArea', 'measurement', 'fraction', 'Mitochondrial area divided by cell area.'
'MitoNetworkLength_perCellArea_um_inv', 'measurement', '1/um', 'Network length divided by cell area.'
'MitoNetworkLength_perMitoArea_um_inv', 'measurement', '1/um', 'Network length divided by mitochondrial area.'
'MitoNetworkValid', 'support', 'logical', 'True when the network descriptors of the cell are defined.'
'MitoNetworkHasEdges', 'support', 'logical', 'True when the pruned skeleton has at least one edge.'
'MitoNetworkInvalidReason', 'support', '', 'Why the network descriptors are missing, when they are.'
'MitoSkeletonPixelCount_legacy', 'support', 'pixels', 'Legacy proxy: number of skeleton pixels.'
% Zones
'NADH_Perinuclear_lifetime_ns', 'measurement', 'ns', 'Mean NAD(P)H tau_Av_Amp in the perinuclear band (cytoplasm within 3 um of the nucleus by default).'
'NADH_Peripheral_lifetime_ns', 'measurement', 'ns', 'Mean NAD(P)H tau_Av_Amp in the peripheral band (cytoplasm within 3 um of the cell boundary by default).'
'NADH_Lifetime_ZonalRatio_PeriNuc_to_Periph', 'measurement', 'dimensionless', 'Perinuclear divided by peripheral mean NAD(P)H tau_Av_Amp.'
'FLIRR_Perinuclear', 'measurement', 'dimensionless', 'Mean pixelwise FLIRR, NAD(P)H A_rel(1)/FAD A_rel(0), in the perinuclear band.'
'FLIRR_Peripheral', 'measurement', 'dimensionless', 'Mean pixelwise FLIRR, NAD(P)H A_rel(1)/FAD A_rel(0), in the peripheral band.'
'FLIRR_ZonalRatio_PeriNuc_to_Periph', 'measurement', 'dimensionless', 'Perinuclear divided by peripheral mean FLIRR.'
'Mito_Perinuclear_density', 'measurement', 'fraction', 'Mitochondrial pixels divided by all pixels of the perinuclear band.'
'Mito_Peripheral_density', 'measurement', 'fraction', 'Mitochondrial pixels divided by all pixels of the peripheral band.'
'Mito_density_ZonalRatio', 'measurement', 'dimensionless', 'Perinuclear divided by peripheral mitochondrial density.'
'NADH_Mito_Perinuclear_lifetime_ns', 'measurement', 'ns', 'Mean NAD(P)H tau_Av_Amp over mitochondrial pixels of the perinuclear band.'
'NADH_Mito_Peripheral_lifetime_ns', 'measurement', 'ns', 'Mean NAD(P)H tau_Av_Amp over mitochondrial pixels of the peripheral band.'
'NADH_Mito_Lifetime_ZonalRatio', 'measurement', 'dimensionless', 'Perinuclear divided by peripheral mitochondrial NAD(P)H tau_Av_Amp.'
'ZonalPerinuclearPixelCount', 'support', 'pixels', 'Number of pixels in the perinuclear band.'
'ZonalPeripheralPixelCount', 'support', 'pixels', 'Number of pixels in the peripheral band.'
'ZonalOverlapPixelCount', 'support', 'pixels', 'Number of pixels shared by the two bands.'
'ZonalPerinuclearCoverage_Cytoplasm', 'support', 'fraction', 'Perinuclear band pixels divided by cytoplasm pixels.'
'ZonalPeripheralCoverage_Cytoplasm', 'support', 'fraction', 'Peripheral band pixels divided by cytoplasm pixels.'
'ZonalHasPerinuclearSupport', 'support', 'logical', 'True when the perinuclear band has at least one pixel.'
'ZonalHasPeripheralSupport', 'support', 'logical', 'True when the peripheral band has at least one pixel.'
'ZonalHasNonOverlappingPairedSupport', 'support', 'logical', 'True when both bands have pixels and share none.'
'MitoDataAvailable', 'support', 'logical', 'True when the segmentation route returned mitochondrial masks; network and mitochondrial values are missing otherwise.'
'ZonalDataAvailable', 'support', 'logical', 'True when the segmentation route returned nuclei; zonal values are missing otherwise.'
% Colocalization (cytoplasm of the cell, fitted intensities)
'NADH_FAD_PearsonCorrelation', 'measurement', 'dimensionless', 'Pearson correlation of I_N and I_F over finite, jointly positive cytoplasmic pixels (at least 10).'
'NADH_overlapping_FAD_MandersM1', 'measurement', 'fraction', 'Manders M1: sum of I_N where I_F exceeds its Otsu threshold, divided by the sum of I_N over the valid cytoplasmic pixels.'
'FAD_overlapping_NADH_MandersM2', 'measurement', 'fraction', 'Manders M2: sum of I_F where I_N exceeds its Otsu threshold, divided by the sum of I_F over the valid cytoplasmic pixels.'
'NADH_overlapping_FAD_tMandersM1', 'measurement', 'fraction', 'Thresholded M1: above-threshold I_N that overlaps above-threshold I_F, divided by all above-threshold I_N.'
'FAD_overlapping_NADH_tMandersM2', 'measurement', 'fraction', 'Thresholded M2: above-threshold I_F that overlaps above-threshold I_N, divided by all above-threshold I_F.'
'NADH_FAD_ThresholdedBinaryOverlapFraction', 'support', 'fraction', 'Fraction of above-threshold NAD(P)H pixels that are also above-threshold FAD pixels (historical binary overlap).'
'FAD_NADH_ThresholdedBinaryOverlapFraction', 'support', 'fraction', 'Fraction of above-threshold FAD pixels that are also above-threshold NAD(P)H pixels (historical binary overlap).'
'ColocalizationValidPixelCount', 'support', 'pixels', 'Number of cytoplasmic pixels used for colocalization.'
'ColocalizationCytoplasmPixelCount', 'support', 'pixels', 'Number of cytoplasmic pixels of the cell.'
'ColocalizationValidCoverage', 'support', 'fraction', 'Valid colocalization pixels divided by cytoplasmic pixels.'
'ColocalizationNADHThreshold_au', 'support', 'a.u.', 'Otsu threshold of the cytoplasmic I_N values.'
'ColocalizationFADThreshold_au', 'support', 'a.u.', 'Otsu threshold of the cytoplasmic I_F values.'
'ColocalizationRegistrationVerified', 'support', 'logical', 'Always false: colocalization assumes that the two channel images are aligned pixel for pixel and does not verify it; the registration check of each field is in ChannelRegistrationQC.csv.'
'FitQualityDataAvailable', 'support', 'logical', 'True when the chi-squared maps were available for this field.'
% Legacy raster proxies of the network descriptors
'MitoNetworkLength_legacy_um', 'support', 'um', 'Legacy proxy: skeleton pixel count times pixel size; prefer MitoNetworkLength_um.'
'MitoBranchLength_mean_legacy_um', 'support', 'um', 'Legacy proxy: legacy length divided by the number of components; prefer MitoBranchLength_mean_um.'
'MitoFragmentationIndex_legacy', 'support', '1/pixel', 'Legacy proxy: components divided by skeleton pixels; prefer MitoFragmentationIndex.'
'MitoBranchCount_legacy', 'support', 'count', 'Legacy proxy: number of connected skeleton components; prefer MitoBranchCount.'
'MitoJunctionCount_legacy', 'support', 'count', 'Legacy proxy: number of branch-point pixels; prefer MitoJunctionCount.'
'MitoEndpointCount_legacy', 'support', 'count', 'Legacy proxy: number of endpoint pixels; prefer MitoEndpointCount.'
% Single-channel zonal values, listed only when stats.includeChannelIntensityEndpoints is true
'NADH_Perinuclear_intensity_au', 'measurement', 'a.u.', 'Mean I_N in the perinuclear band; a single-channel value.'
'NADH_Peripheral_intensity_au', 'measurement', 'a.u.', 'Mean I_N in the peripheral band; a single-channel value.'
'NADH_intensity_ZonalRatio_PeriNuc_to_Periph', 'measurement', 'dimensionless', 'Perinuclear divided by peripheral mean I_N; a single-channel value.'
'NADH_Mito_Perinuclear_intensity_au', 'measurement', 'a.u.', 'Mean I_N over mitochondrial pixels of the perinuclear band; a single-channel value.'
'NADH_Mito_Peripheral_intensity_au', 'measurement', 'a.u.', 'Mean I_N over mitochondrial pixels of the peripheral band; a single-channel value.'
'NADH_Mito_ZonalRatio', 'measurement', 'dimensionless', 'Perinuclear divided by peripheral mitochondrial mean I_N; a single-channel value.'
'NADH_Mito_EnrichmentRatio', 'measurement', 'dimensionless', 'Mean I_N in mitochondria divided by mean I_N in the cytoplasm outside mitochondria; a single-channel value.'
'FAD_Mito_EnrichmentRatio', 'measurement', 'dimensionless', 'Mean I_F in mitochondria divided by mean I_F in the cytoplasm outside mitochondria; a single-channel value.'
};
cache = containers.Map(d(:, 1), num2cell(d(:, 2:4), 2));
entries = cache;
end

function [role, unit, definition] = describeByPattern(name)
role = "measurement";
definition = "Per-cell value from the canonical per-cell table of the run.";
if endsWith(name, '_legacy') || contains(name, '_legacy_')
    base = erase(erase(name, '_legacy'), '_legacy_');
    role = "support";
    definition = "Legacy raster proxy kept for comparison with earlier runs; prefer the graph-based " + string(base) + ".";
end
if endsWith(name, '_ns') || startsWith(name, 'Tau')
    unit = "ns";
elseif endsWith(name, '_um2')
    unit = "um^2";
elseif endsWith(name, '_um_inv')
    unit = "1/um";
elseif endsWith(name, '_um')
    unit = "um";
elseif endsWith(name, '_au')
    unit = "a.u.";
elseif endsWith(name, '_px') || contains(name, 'PixelCount')
    unit = "pixels";
elseif contains(name, 'Count')
    unit = "count";
else
    unit = "dimensionless";
end
end
