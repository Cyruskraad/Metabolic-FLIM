function [channelData, cellTruth] = simulateChannelParameters(cellField, channelName, conditionLabel, effectConfig, outlierAssignment, rngStream)
%SIMULATECHANNELPARAMETERS Simulate one channel's full FLIM parameter set.
%
%   CHANNELDATA = SIMULATECHANNELPARAMETERS(CELLFIELD, CHANNELNAME,
%   CONDITIONLABEL, EFFECTCONFIG, OUTLIERASSIGNMENT, RNGSTREAM) generates
%   per-pixel Events/I_Sum/A_rel(0)/A_rel(1)/Tau[1]/Tau[2]/tau_Av_Int/
%   tau_Av_Amp/Xi^2 images (plus a handful of non-functional filler tokens
%   - see below) for one channel ('NADH' or 'FAD') of one sample, given a
%   cell layout (CELLFIELD, from GENERATECELLFIELD), the sample's
%   experimental condition, and a shared outlier-cell assignment so that
%   QC-flaggable cells are consistent between the NADH and FAD channels of
%   the SAME sample (FLIM_Pipeline's QC step evaluates the mean of NADH_X2
%   and FAD_X2 together per cell - see computeFitQualitySummary.m - so an
%   outlier cell must be bad in both channels to reliably land in the
%   intended flag band).
%
%   BIOPHYSICAL MODEL (deliberately simple, internally consistent, and
%   parameterized - not a claim of biological accuracy):
%     - Each cell gets a per-cell mean photon count, "free fraction"
%       (fraction of amplitude in the fast/free lifetime component), and
%       Xi^2 fit quality, then per-pixel Poisson/Gaussian noise is added.
%     - A_rel(0)/A_rel(1) and Tau[1]/Tau[2] are assigned using
%       FLIM_Pipeline's own documented, REVERSED convention between
%       channels (see getFlimTokenMap.m in FLIM_Pipeline): for NADH,
%       aRel0/tau1 = free, aRel1/tau2 = bound; for FAD, aRel0/tau1 =
%       bound, aRel1/tau2 = free.
%     - tau_Av_Amp/tau_Av_Int are DERIVED from Tau[1]/Tau[2]/A_rel(0)/
%       A_rel(1) via the standard amplitude-/intensity-weighted mean
%       lifetime formulas, so the synthetic tokens are mutually
%       consistent rather than independently random.
%     - I_Sum is scaled per condition so that the NADH/FAD I_Sum ratio
%       (the pipeline's ORR, computeLowResMetrics.m) differs between
%       Control and Treated by EFFECTCONFIG.orrShift - the designed,
%       documented effect this whole dataset exists to let a downstream
%       run detect.
%
%   EXTRA (FILLER) TOKENS: A[1], A[2], A_Sum, "Average life time",
%   Bkgr_Dec, Bkgr_IRF, Intensity 1, Intensity 2, Shift_IRF are included
%   only so a generated raw-data folder is structurally indistinguishable
%   from a real acquisition folder (real folders contain this full token
%   superset regardless of branch - see detectResolutionMode.m). None of
%   these are read by FLIM_Pipeline. A[1]/A[2]/A_Sum/"Average life time"
%   are derived quantities (absolute amplitudes, intensity-weighted mean
%   lifetime) for at-least-plausible realism; Bkgr_Dec/Bkgr_IRF/
%   Intensity 1/Intensity 2/Shift_IRF are instrument-level artifacts this
%   generator does not model at all and are filled with low-magnitude
%   placeholder noise - NOT a biophysical simulation of those tokens.
%
%   INPUTS
%       cellField          - struct from GENERATECELLFIELD.
%       channelName        - 'NADH' | 'FAD'.
%       conditionLabel     - 'Control' | 'Treated'.
%       effectConfig       - struct (see GETSYNTHETICCONFIG): fields
%                            baselineOrr, orrShift,
%                            nadhBaselineFreeFraction, nadhFreeFractionShift,
%                            fadBaselineFreeFraction, fadFreeFractionShift.
%       outlierAssignment  - struct (see ASSIGNOUTLIERCELLS, called by
%                            GENERATESYNTHETICDATASET): fields
%                            xi2FailCells, xi2WarnCells, lowPhotonCells -
%                            row vectors of 1-indexed cell labels.
%       rngStream          - a RandStream, threaded through for full
%                            reproducibility given a fixed seed.
%
%   OUTPUTS
%       channelData - struct, one field per token, each a 2-D image the
%                    same size as cellField.labeledMask: events, iSum,
%                    aRel0, aRel1, tau1, tau2, tauAvInt, tauAvAmp, xi2,
%                    aAbs1, aAbs2, aSum, avgLifetime, bkgrDec, bkgrIrf,
%                    intensity1, intensity2, shiftIrf.
%       cellTruth   - struct, one field per per-CELL ground-truth value
%                    (numCells x 1, or numCells x 1 cellstr for
%                    xi2Band), for writing into the dataset's
%                    ground-truth manifest: eventBase, freeFraction,
%                    xi2Band ('good'|'warn'|'fail').
%
%   See also GENERATECELLFIELD, GENERATESYNTHETICDATASET,
%   WRITEFLIMPARAMETERTIFF.

mask = cellField.labeledMask;
sz = size(mask);
isCell = mask > 0;

isNadh = strcmpi(channelName, 'NADH');

targetOrr = effectConfig.baselineOrr;
if strcmpi(conditionLabel, 'Treated')
    targetOrr = targetOrr + effectConfig.orrShift;
end
if ~isfield(effectConfig, 'orrConvention') || ~strcmp(effectConfig.orrConvention, 'NAD(P)H/FAD')
    error('simulateChannelParameters:OrrConventionMismatch', ...
        'Synthetic ORR targets must declare NAD(P)H/FAD; historical targets are not relabeled.');
end
% Equal-mean-events assumption between channels: choose the gain ratio for
% the target ORR = NADH_iSum / FAD_iSum. The target is not bounded by one.
if ~isscalar(targetOrr) || ~isfinite(targetOrr) || targetOrr <= 0
    error('simulateChannelParameters:InvalidOrrTarget', 'The ORR target must be positive and finite.');
end
fadGainRelativeToNadh = 1 / targetOrr;
if isNadh
    isumGain = 1.0;
else
    isumGain = fadGainRelativeToNadh;
end

if isNadh
    muFree = effectConfig.nadhBaselineFreeFraction;
    if strcmpi(conditionLabel, 'Treated')
        muFree = muFree + effectConfig.nadhFreeFractionShift;
    end
else
    muFree = effectConfig.fadBaselineFreeFraction;
    if strcmpi(conditionLabel, 'Treated')
        muFree = muFree + effectConfig.fadFreeFractionShift;
    end
end

%% --- Per-cell base values (photon count, free fraction, fit quality) ----
numCells = cellField.numCells;
cellEventBase   = zeros(numCells, 1);
cellFreeFrac    = zeros(numCells, 1);
cellXi2Band     = repmat({'good'}, numCells, 1);

for k = 1:numCells
    if ismember(k, outlierAssignment.lowPhotonCells)
        cellEventBase(k) = clippedNormal(rngStream, [1 1], 65, 15, 20, 99);
    else
        cellEventBase(k) = clippedNormal(rngStream, [1 1], 1500, 600, 400, 3000);
    end
    cellFreeFrac(k) = clippedNormal(rngStream, [1 1], muFree, 0.05, 0.05, 0.95);

    if ismember(k, outlierAssignment.xi2FailCells)
        cellXi2Band{k} = 'fail';
    elseif ismember(k, outlierAssignment.xi2WarnCells)
        cellXi2Band{k} = 'warn';
    end
end

%% --- Per-pixel images ----------------------------------------------------
events   = zeros(sz);
freeFrac = zeros(sz);
xi2      = clippedNormal(rngStream, sz, 1.05, 0.10, 0.70, 1.30); % background default

backgroundLambda = clippedNormal(rngStream, sz, 85, 30, 10, 150);
events(~isCell) = poissonNoise(rngStream, backgroundLambda(~isCell));
freeFrac(~isCell) = clippedNormal(rngStream, [sum(~isCell(:)), 1], 0.5, 0.08, 0.02, 0.98);

for k = 1:numCells
    px = mask == k;
    nPx = nnz(px);

    events(px) = poissonNoise(rngStream, repmat(cellEventBase(k), nPx, 1));
    freeFrac(px) = clippedNormal(rngStream, [nPx 1], cellFreeFrac(k), 0.02, 0.02, 0.98);

    switch cellXi2Band{k}
        case 'fail'
            xi2(px) = clippedNormal(rngStream, [nPx 1], 4.0, 0.6, 3.0, 6.0);
        case 'warn'
            xi2(px) = clippedNormal(rngStream, [nPx 1], 2.0, 0.4, 1.3, 2.999);
        otherwise
            xi2(px) = clippedNormal(rngStream, [nPx 1], 1.05, 0.10, 0.70, 1.30);
    end
end

if isNadh
    aRel0 = freeFrac;           % NADH: aRel0 = free amplitude
    aRel1 = 1 - freeFrac;       % NADH: aRel1 = bound amplitude
    tau1 = clippedNormal(rngStream, sz, 0.40, 0.03, 0.25, 0.60); % free
    tau2 = clippedNormal(rngStream, sz, 2.50, 0.20, 1.80, 3.40); % bound
else
    aRel1 = freeFrac;           % FAD: aRel1 = free amplitude
    aRel0 = 1 - freeFrac;       % FAD: aRel0 = bound amplitude
    tau1 = clippedNormal(rngStream, sz, 0.80, 0.10, 0.20, 1.20); % bound
    tau2 = clippedNormal(rngStream, sz, 2.80, 0.10, 2.50, 3.20); % free
end

tauAvAmp = aRel0 .* tau1 + aRel1 .* tau2;
tauAvInt = (aRel0 .* tau1 .^ 2 + aRel1 .* tau2 .^ 2) ./ (tauAvAmp + eps);

noiseGain = clippedNormal(rngStream, sz, 1.0, 0.05, 0.80, 1.20);
iSum = events .* isumGain .* noiseGain;

%% --- Filler tokens (not part of the biophysical model - see header) -----
aAbs1 = aRel0 .* iSum;
aAbs2 = aRel1 .* iSum;
aSum  = aAbs1 + aAbs2;
avgLifetime = tauAvInt;
bkgrDec  = clippedNormal(rngStream, sz, 2, 1, 0, 8);
bkgrIrf  = clippedNormal(rngStream, sz, 2, 1, 0, 8);
shiftIrf = clippedNormal(rngStream, sz, 0, 0.05, -0.2, 0.2);
intensitySplit = clippedNormal(rngStream, sz, 0.5, 0.05, 0.35, 0.65);
intensity1 = events .* intensitySplit;
intensity2 = events - intensity1;

channelData = struct( ...
    'events', events, 'iSum', iSum, 'aRel0', aRel0, 'aRel1', aRel1, ...
    'tau1', tau1, 'tau2', tau2, 'tauAvInt', tauAvInt, 'tauAvAmp', tauAvAmp, ...
    'xi2', xi2, 'aAbs1', aAbs1, 'aAbs2', aAbs2, 'aSum', aSum, ...
    'avgLifetime', avgLifetime, 'bkgrDec', bkgrDec, 'bkgrIrf', bkgrIrf, ...
    'intensity1', intensity1, 'intensity2', intensity2, 'shiftIrf', shiftIrf);

% Built via direct field assignment (not struct(...) with a cellstr
% argument) - struct() treats a cell-array argument as "build a struct
% ARRAY", which is not what's wanted here (a single scalar struct whose
% xi2Band field IS a cellstr column).
cellTruth = struct();
cellTruth.eventBase = cellEventBase;
cellTruth.freeFraction = cellFreeFrac;
cellTruth.xi2Band = cellXi2Band;

end

function v = clippedNormal(rngStream, sz, mu, sigma, lo, hi)
u = rand(rngStream, sz);
v = norminv(u, mu, sigma);
v = min(max(v, lo), hi);
end

function v = poissonNoise(rngStream, lambdaColumn)
u = rand(rngStream, size(lambdaColumn));
v = poissinv(u, lambdaColumn);
end
