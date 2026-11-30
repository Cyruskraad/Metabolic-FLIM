function mitoZonalStats = analyzeMitoZonalDistribution(nadhIntensity, ...
    nadhLifetime, fadIntensity, fadLifetime, mitoMask, cellMask, ...
    nucleiMask, pixelSize_um, config) %#ok<INUSD>
%ANALYZEMITOZONALDISTRIBUTION Per-cell mitochondrial zonal distribution.
%
%   MITOZONALSTATS = ANALYZEMITOZONALDISTRIBUTION(NADHINTENSITY,
%   NADHLIFETIME, FADINTENSITY, FADLIFETIME, MITOMASK, CELLMASK,
%   NUCLEIMASK, PIXELSIZE_UM, CONFIG) partitions the cytoplasm of ONE cell
%   into perinuclear / peripheral / middle zones (same zone definitions
%   as ANALYZEZONALMETABOLISM, recomputed locally here since this
%   function does not receive them from the caller), restricts each zone
%   to mitochondrial pixels, and computes mitochondrial density and
%   NADH-based zonal metabolic metrics within those mito-restricted
%   zones.
%
%   Historical bounded redox derivatives are not emitted by this candidate.
%   Frozen historical outputs remain unchanged; see the pipeline README.
%
%   Inputs:
%       nadhIntensity - 2-D numeric, whole-image NADH fitted-intensity
%                       image (nadh.iSum - BUG FIX 2026-08-30, user-
%                       identified: this was previously nadh.events, the
%                       raw photon-COUNT channel, not real intensity -
%                       see COMPUTEHIGHRESMETRICS.m's call site for the
%                       full evidence; nadh.events remains correct for
%                       SEGMENTATION elsewhere in this pipeline, just not
%                       for this intensity-based metric).
%       nadhLifetime  - 2-D numeric, whole-image NADH tau_Av_Amp image
%                       (nadh.tauAvAmp, already unit-scaled by the
%                       caller).
%       fadIntensity, fadLifetime - retained as compatibility inputs; no
%                       FAD-derived zonal output is produced here.
%       mitoMask      - logical, whole-image size, true for mitochondrial
%                       pixels WITHIN THE CURRENT CELL ONLY.
%       cellMask      - logical, whole-image size, true only within the
%                       current cell.
%       nucleiMask    - logical, whole-image size, true only for nuclei
%                       within the current cell.
%       pixelSize_um  - scalar, physical pixel size in um/pixel.
%       config        - full pipeline config struct (GETDEFAULTCONFIG);
%                       only config.highRes.perinuclearZoneWidth_um and
%                       config.highRes.peripheralZoneWidth_um are used.
%
%   Output MITOZONALSTATS fields:
%       perinuclearMitoArea_px, peripheralMitoArea_px       - pixel counts
%       perinuclearZoneArea_px, peripheralZoneArea_px       - pixel counts
%       perinuclearMitoDensity, peripheralMitoDensity       - dimensionless
%                                                              area fraction
%       mitoZonalDensityRatio                               - dimensionless
%       NADH_Mito_Perinuclear_intensity_au                  - photon counts
%       NADH_Mito_Peripheral_intensity_au                   - photon counts
%       NADH_Mito_ZonalRatio                                - dimensionless
%       NADH_Mito_Perinuclear_lifetime_ns                   - ns
%       NADH_Mito_Peripheral_lifetime_ns                    - ns
%       NADH_Mito_Lifetime_ZonalRatio                       - dimensionless
%       isValidAnalysis - true if either mito-restricted zone has at
%                         least one pixel; false otherwise (both zones
%                         empty - e.g. no mitochondria segmented in this
%                         cell).
%
%   Units: zone widths are in micrometers, converted to pixel-distance
%   thresholds via PIXELSIZE_UM; density/area_px fields are kept in raw
%   pixel-count units (NOT converted to um^2), matching the original
%   script exactly; lifetime fields are in nanoseconds; all ratio/index
%   fields are dimensionless.
%
%   See also COMPUTEHIGHRESMETRICS, ANALYZEZONALMETABOLISM,
%   GETDEFAULTCONFIG.

perinuclearDistThreshold = round(config.highRes.perinuclearZoneWidth_um / pixelSize_um);
peripheralDistThreshold  = round(config.highRes.peripheralZoneWidth_um  / pixelSize_um);

cytoplasmMask = cellMask & ~nucleiMask;
nucleusDistance = bwdist(nucleiMask);
cellBoundaryDistance = bwdist(~cellMask);

perinuclearMask = (nucleusDistance <= perinuclearDistThreshold) & cytoplasmMask;
peripheralMask = (cellBoundaryDistance <= peripheralDistThreshold) & cytoplasmMask;
middleZoneMask = cytoplasmMask & ~perinuclearMask & ~peripheralMask;

perinuclearMitoMask = mitoMask & perinuclearMask;
peripheralMitoMask = mitoMask & peripheralMask;
middleZoneMitoMask = mitoMask & middleZoneMask; %#ok<NASGU>

mitoZonalStats = struct();

mitoZonalStats.perinuclearMitoArea_px = sum(perinuclearMitoMask(:));
mitoZonalStats.peripheralMitoArea_px = sum(peripheralMitoMask(:));
mitoZonalStats.perinuclearZoneArea_px = sum(perinuclearMask(:));
mitoZonalStats.peripheralZoneArea_px = sum(peripheralMask(:));

mitoZonalStats.perinuclearMitoDensity = safeRatio( ...
    mitoZonalStats.perinuclearMitoArea_px, mitoZonalStats.perinuclearZoneArea_px);
mitoZonalStats.peripheralMitoDensity = safeRatio( ...
    mitoZonalStats.peripheralMitoArea_px, mitoZonalStats.peripheralZoneArea_px);
mitoZonalStats.mitoZonalDensityRatio = safeRatio( ...
    mitoZonalStats.perinuclearMitoDensity, mitoZonalStats.peripheralMitoDensity);

% NADH intensity within mito-restricted zones.
perinuclearMitoNADH = finiteMaskMean(nadhIntensity, perinuclearMitoMask);
peripheralMitoNADH = finiteMaskMean(nadhIntensity, peripheralMitoMask);
mitoZonalStats.NADH_Mito_Perinuclear_intensity_au = perinuclearMitoNADH;
mitoZonalStats.NADH_Mito_Peripheral_intensity_au = peripheralMitoNADH;
mitoZonalStats.NADH_Mito_ZonalRatio = safeRatio(perinuclearMitoNADH, peripheralMitoNADH);

% NADH lifetime within mito-restricted zones (identical pattern).
perinuclearMitoNADHLifetime = finiteMaskMean(nadhLifetime, perinuclearMitoMask);
peripheralMitoNADHLifetime = finiteMaskMean(nadhLifetime, peripheralMitoMask);
mitoZonalStats.NADH_Mito_Perinuclear_lifetime_ns = perinuclearMitoNADHLifetime;
mitoZonalStats.NADH_Mito_Peripheral_lifetime_ns = peripheralMitoNADHLifetime;
mitoZonalStats.NADH_Mito_Lifetime_ZonalRatio = safeRatio( ...
    perinuclearMitoNADHLifetime, peripheralMitoNADHLifetime);

mitoZonalStats.isValidAnalysis = (mitoZonalStats.perinuclearMitoArea_px > 0) || ...
    (mitoZonalStats.peripheralMitoArea_px > 0);

end

% -------------------------------------------------------------------
function value = finiteMaskMean(img, mask)
%FINITEMASKMEAN Mean of finite pixel values or NaN when no support exists.

values = double(img(mask));
values = values(isfinite(values));
if isempty(values)
    value = NaN;
else
    value = mean(values);
end

end

% -------------------------------------------------------------------
