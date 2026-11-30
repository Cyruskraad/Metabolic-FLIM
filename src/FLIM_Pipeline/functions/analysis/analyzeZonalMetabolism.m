function zonalStats = analyzeZonalMetabolism(nadhIntensity, nadhLifetime, ...
    fadIntensity, ORR, NADH_MetInd, FLIRR, fadLifetime, cellMask, ...
    nucleiMask, pixelSize_um, config)
%ANALYZEZONALMETABOLISM Per-cell perinuclear-vs-peripheral zonal metabolism.
%
%   ZONALSTATS = ANALYZEZONALMETABOLISM(NADHINTENSITY, NADHLIFETIME,
%   FADINTENSITY, ORR, NADH_METIND, FLIRR, FADLIFETIME, CELLMASK,
%   NUCLEIMASK, PIXELSIZE_UM, CONFIG) partitions the cytoplasm of ONE cell
%   into a perinuclear zone (cytoplasm within
%   CONFIG.highRes.perinuclearZoneWidth_um of the nucleus) and a
%   peripheral zone (cytoplasm within CONFIG.highRes.peripheralZoneWidth_um
%   of the cell boundary), then computes the zonal mean and
%   perinuclear:peripheral ratio for seven channel/metric images: NADH
%   intensity, NADH lifetime, FAD intensity, FAD lifetime, ORR,
%   NADH_MetInd, and FLIRR. Also computes a separate, NADH/FAD-intensity-
%   based cell-level redox zonal index.
%
%   Zone definitions (verified, exact): the two zones are defined
%   independently from the nucleus and from the cell boundary
%   respectively, and are NOT mutually exclusive - for a small cell the
%   perinuclear and peripheral zones CAN overlap. This is expected,
%   documented original behavior, not a bug to fix.
%
%   Empty-zone convention: if a zone contains zero pixels (e.g. no
%   nucleus in this cell, or the cell is smaller than the zone width), its
%   mean and every ratio requiring it are NaN. Zero is a possible measured
%   intensity; it must not also mean “this zone was unsupported.” The
%   explicit support fields below distinguish the two cases.
%
%   CONFIRMED BUG FIX (documented naming restoration - read carefully):
%   this function creates fields perinuclearFLIRR / peripheralFLIRR /
%   FLIRRRatio (correct spelling, matching every other zonal field's
%   naming pattern). In the ORIGINAL codebase, this function computed and
%   stored these three values correctly under these exact names, but the
%   CALLER (elsewhere in the original codebase, out of scope for this
%   refactor) had a typo - it read back fields named "perinuclearFIRR" /
%   "FIRRRatio" (missing the "L") - so these three correctly-computed
%   values were silently NEVER copied into the final per-cell output
%   table. This function is unaffected by that bug (it always computed
%   FLIRR correctly); the fix lives on the CALLER side
%   (COMPUTEHIGHRESMETRICS.m in this same refactor), which now reads
%   these fields under their correct spelling. Do not rename these fields
%   away from perinuclearFLIRR/peripheralFLIRR/FLIRRRatio, or the fix
%   breaks again.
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
%       ORR           - 2-D numeric, whole-image bounded optical redox
%                       ratio image (nadh.iSum ./ (nadh.iSum+fad.iSum)),
%                       computed once by the caller.
%       NADH_MetInd   - 2-D numeric, whole-image free/bound NADH
%                       amplitude ratio image, computed once by the
%                       caller.
%       FLIRR         - 2-D numeric, whole-image bound-NADH/bound-FAD
%                       ratio image, computed once by the caller.
%       fadLifetime   - 2-D numeric, whole-image FAD tau_Av_Amp image
%                       (fad.tauAvAmp, already unit-scaled by the
%                       caller).
%       cellMask      - logical, whole-image size, true only within the
%                       current cell.
%       nucleiMask    - logical, whole-image size, true only for nuclei
%                       within the current cell.
%       pixelSize_um  - scalar, physical pixel size in um/pixel.
%       config        - full pipeline config struct (GETDEFAULTCONFIG);
%                       only config.highRes.perinuclearZoneWidth_um and
%                       config.highRes.peripheralZoneWidth_um are used.
%
%   Output ZONALSTATS fields (all scalar, dimensionless ratios unless
%   noted):
%       perinuclearNADH, peripheralNADH, NADHRatio
%       perinuclearNADHLifetime, peripheralNADHLifetime, NADHLifetimeRatio  (ns)
%       perinuclearFAD, peripheralFAD, FADRatio
%       perinuclearFADLifetime, peripheralFADLifetime, FADLifetimeRatio    (ns)
%       perinuclearORR, peripheralORR, ORRRatio
%       perinuclearNMI, peripheralNMI, NMIRatio
%       perinuclearFLIRR, peripheralFLIRR, FLIRRRatio   (see bug-fix note above)
%       perinuclearRedoxRatio, peripheralRedoxRatio, redoxRatioZonalIndex
%       perinuclearPixelCount, peripheralPixelCount, overlapPixelCount
%       perinuclearCoverage_cytoplasm, peripheralCoverage_cytoplasm
%       hasPerinuclearSupport, hasPeripheralSupport,
%       hasNonOverlappingPairedSupport
%
%   Method: each zonal mean is the finite-pixel mean of image(zoneMask);
%   each ratio uses SAFERATIO, so an unsupported/non-finite/zero
%   denominator is NaN rather than an EPS-inflated number. The two zones
%   retain the original independent definitions and can overlap. An
%   overlap is not silently removed; overlapPixelCount and
%   hasNonOverlappingPairedSupport expose it to downstream analysis.
%   The cell-level redoxRatioZonalIndex is computed directly from NADH/FAD
%   intensity as mean(NADH)/mean(NADH+FAD) within each zone (the SAME
%   numerator convention as the main-loop ORR, i.e. the CORRECT
%   convention) rather than by sampling the already-computed ORR image -
%   this is a separate, intentionally slightly different calculation
%   preserved exactly from the original. Contrast with
%   ANALYZEMITOZONALDISTRIBUTION.m, which has a confirmed
%   numerator-swap convention bug that must NOT be copied here.
%
%   Units: zone widths (perinuclearZoneWidth_um, peripheralZoneWidth_um)
%   are in micrometers, converted to pixel-distance thresholds via
%   PIXELSIZE_UM; lifetime fields are in nanoseconds; all ratio/index
%   fields are dimensionless.
%
%   See also COMPUTEHIGHRESMETRICS, ANALYZEMITOZONALDISTRIBUTION,
%   GETDEFAULTCONFIG.

perinuclearDistThreshold = round(config.highRes.perinuclearZoneWidth_um / pixelSize_um);
peripheralDistThreshold  = round(config.highRes.peripheralZoneWidth_um  / pixelSize_um);

cytoplasmMask = cellMask & ~nucleiMask;
nucleusDistance = bwdist(nucleiMask);
cellBoundaryDistance = bwdist(~cellMask);

perinuclearMask = (nucleusDistance <= perinuclearDistThreshold) & cytoplasmMask;
peripheralMask = (cellBoundaryDistance <= peripheralDistThreshold) & cytoplasmMask;

zonalStats = struct();
zonalStats.perinuclearPixelCount = nnz(perinuclearMask);
zonalStats.peripheralPixelCount = nnz(peripheralMask);
zonalStats.overlapPixelCount = nnz(perinuclearMask & peripheralMask);
cytoplasmPixelCount = nnz(cytoplasmMask);
zonalStats.perinuclearCoverage_cytoplasm = safeRatio( ...
    zonalStats.perinuclearPixelCount, cytoplasmPixelCount);
zonalStats.peripheralCoverage_cytoplasm = safeRatio( ...
    zonalStats.peripheralPixelCount, cytoplasmPixelCount);
zonalStats.hasPerinuclearSupport = zonalStats.perinuclearPixelCount > 0;
zonalStats.hasPeripheralSupport = zonalStats.peripheralPixelCount > 0;
zonalStats.hasNonOverlappingPairedSupport = ...
    zonalStats.hasPerinuclearSupport && zonalStats.hasPeripheralSupport && ...
    zonalStats.overlapPixelCount == 0;

% NADH intensity
[zonalStats.perinuclearNADH, zonalStats.peripheralNADH, zonalStats.NADHRatio] = ...
    zonalMeanAndRatio(nadhIntensity, perinuclearMask, peripheralMask);

% NADH lifetime
[zonalStats.perinuclearNADHLifetime, zonalStats.peripheralNADHLifetime, zonalStats.NADHLifetimeRatio] = ...
    zonalMeanAndRatio(nadhLifetime, perinuclearMask, peripheralMask);

% FAD intensity
[zonalStats.perinuclearFAD, zonalStats.peripheralFAD, zonalStats.FADRatio] = ...
    zonalMeanAndRatio(fadIntensity, perinuclearMask, peripheralMask);

% FAD lifetime
[zonalStats.perinuclearFADLifetime, zonalStats.peripheralFADLifetime, zonalStats.FADLifetimeRatio] = ...
    zonalMeanAndRatio(fadLifetime, perinuclearMask, peripheralMask);

% ORR
[zonalStats.perinuclearORR, zonalStats.peripheralORR, zonalStats.ORRRatio] = ...
    zonalMeanAndRatio(ORR, perinuclearMask, peripheralMask);

% NADH metabolic index
[zonalStats.perinuclearNMI, zonalStats.peripheralNMI, zonalStats.NMIRatio] = ...
    zonalMeanAndRatio(NADH_MetInd, perinuclearMask, peripheralMask);

% FLIRR - BUG FIX: correctly-spelled field names, see header above.
[zonalStats.perinuclearFLIRR, zonalStats.peripheralFLIRR, zonalStats.FLIRRRatio] = ...
    zonalMeanAndRatio(FLIRR, perinuclearMask, peripheralMask);

% Cell-level (non-mitochondrial) redox zonal index, computed directly
% from paired NADH/FAD intensity means (NADH/(NADH+FAD) convention - same
% as the main-loop ORR). Pairwise finite support prevents a NaN in one
% channel from being silently ignored in the other.
perinuclearRedoxRatio = zonalRedoxRatio(nadhIntensity, fadIntensity, perinuclearMask);
peripheralRedoxRatio = zonalRedoxRatio(nadhIntensity, fadIntensity, peripheralMask);
zonalStats.perinuclearRedoxRatio = perinuclearRedoxRatio;
zonalStats.peripheralRedoxRatio = peripheralRedoxRatio;
zonalStats.redoxRatioZonalIndex = safeRatio(perinuclearRedoxRatio, peripheralRedoxRatio);

end

% -------------------------------------------------------------------
function [perinuclearVal, peripheralVal, ratioVal] = zonalMeanAndRatio(img, perinuclearMask, peripheralMask)
%ZONALMEANANDRATIO Shared perinuclear/peripheral mean + ratio pattern.
%   Empty or non-finite-only support is NaN, not a biological zero.

perinuclearVal = finiteZoneMean(img, perinuclearMask);
peripheralVal = finiteZoneMean(img, peripheralMask);
ratioVal = safeRatio(perinuclearVal, peripheralVal);

end

% -------------------------------------------------------------------
function value = finiteZoneMean(img, mask)
%FINITEZONEMEAN Mean over finite values in a structural zone.

values = double(img(mask));
values = values(isfinite(values));
if isempty(values)
    value = NaN;
else
    value = mean(values);
end

end

% -------------------------------------------------------------------
function ratio = zonalRedoxRatio(nadhIntensity, fadIntensity, mask)
%ZONALREDOXRATIO Ratio of paired finite NADH/FAD zonal intensity means.

valid = mask & isfinite(nadhIntensity) & isfinite(fadIntensity);
if ~any(valid(:))
    ratio = NaN;
    return;
end

% Convert before addition so uint16 TIFF values cannot saturate.
nadhValues = double(nadhIntensity(valid));
fadValues = double(fadIntensity(valid));
meanNadh = mean(nadhValues);
meanTotal = mean(nadhValues + fadValues);
ratio = safeRatio(meanNadh, meanTotal);

end
