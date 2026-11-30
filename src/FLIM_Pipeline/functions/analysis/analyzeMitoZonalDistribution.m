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
%   CONFIRMED BUG FIX - MITOCHONDRIAL REDOX RATIO NUMERATOR SWAP (read
%   this before comparing against any historical output file): the
%   ORIGINAL script computed the redox ratio in this function as
%   FAD / (FAD + NADH) - i.e. the numerator-swapped COMPLEMENT of this
%   codebase's ORR convention used EVERYWHERE ELSE (main-loop ORR in
%   COMPUTEHIGHRESMETRICS: NADH / (NADH + FAD); and the cell-level
%   redoxRatioZonalIndex in ANALYZEZONALMETABOLISM.m, which also uses
%   NADH / (NADH + FAD)). This was a genuine scientific-convention
%   inconsistency in the original codebase, not a documented, intentional
%   design choice. This function now uses NADH / (NADH + FAD)
%   consistently, matching every other redox-ratio calculation in this
%   pipeline.
%
%   IF YOU ARE COMPARING AGAINST HISTORICAL OUTPUT FILES FROM THE
%   ORIGINAL SCRIPT: RedoxRatio_Mito_Perinuclear, RedoxRatio_Mito_Peripheral,
%   and RedoxRatio_Mito_ZonalIndex values produced here will equal
%   (1 - original_value) for the two ratio fields (not the zonal index,
%   which is a ratio of ratios), NOT be numerically identical to the
%   historical values. This is an intentional, documented correctness
%   fix, not a regression. See ENGINEERING_LOG.md.
%
%   Unsupported-ratio policy: a zero/non-finite denominator is not made
%   finite with EPS. Density, zonal-ratio, and redox fields use SAFERATIO
%   and are NaN when the relevant support is absent or invalid.
%
%   Zone definitions (identical to ANALYZEZONALMETABOLISM, recomputed
%   here - perinuclear = cytoplasm within
%   config.highRes.perinuclearZoneWidth_um of the nucleus; peripheral =
%   cytoplasm within config.highRes.peripheralZoneWidth_um of the cell
%   boundary; middle = cytoplasm in neither zone). Perinuclear and
%   peripheral zones can overlap for small cells; this is expected,
%   preserved original behavior.
%
%   Empty-zone convention: NADH intensity/lifetime zonal means are NaN
%   when a mito-restricted zone has zero pixels. This distinguishes an
%   unsupported zone from a measured zero intensity.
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
%       fadIntensity  - 2-D numeric, whole-image FAD fitted-intensity
%                       image (fad.iSum - same bug fix as nadhIntensity
%                       above).
%       fadLifetime   - 2-D numeric, whole-image FAD tau_Av_Amp image
%                       (fad.tauAvAmp, already unit-scaled by the
%                       caller). Accepted for interface completeness;
%                       used only via nadhIntensity/fadIntensity in the
%                       redox-ratio formulas below (matching the exact
%                       verified formula set - no separate FAD-lifetime
%                       zonal field is part of this historical schema).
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
%       RedoxRatio_Mito_Perinuclear, RedoxRatio_Mito_Peripheral - dimensionless
%                                                              (see bug-fix
%                                                              note above)
%       RedoxRatio_Mito_ZonalIndex                          - dimensionless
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

% Mitochondrial redox ratio - BUG FIX: NADH/(NADH+FAD) convention, see
% header above (original used FAD/(FAD+NADH), the numerator-swapped
% complement of this codebase's convention used everywhere else).
perinuclearMitoRedoxRatio = pairedRedoxRatio(nadhIntensity, fadIntensity, perinuclearMitoMask);
peripheralMitoRedoxRatio = pairedRedoxRatio(nadhIntensity, fadIntensity, peripheralMitoMask);
mitoZonalStats.RedoxRatio_Mito_Perinuclear = perinuclearMitoRedoxRatio;
mitoZonalStats.RedoxRatio_Mito_Peripheral = peripheralMitoRedoxRatio;
mitoZonalStats.RedoxRatio_Mito_ZonalIndex = safeRatio( ...
    perinuclearMitoRedoxRatio, peripheralMitoRedoxRatio);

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
function ratio = pairedRedoxRatio(nadhIntensity, fadIntensity, mask)
%PAIREDREDOXRATIO NADH/(NADH+FAD) from paired finite mask values.

valid = mask & isfinite(nadhIntensity) & isfinite(fadIntensity);
if ~any(valid(:))
    ratio = NaN;
    return;
end

nadhValues = double(nadhIntensity(valid));
fadValues = double(fadIntensity(valid));
ratio = safeRatio(mean(nadhValues), mean(nadhValues + fadValues));

end
