function config = getSyntheticExampleConfig(branch, variant)
%GETSYNTHETICEXAMPLECONFIG Settings of the synthetic example datasets.
%
%   CONFIG = GETSYNTHETICEXAMPLECONFIG(BRANCH) returns the settings of the
%   shipped example dataset for BRANCH ('highres' or 'lowres').
%   CONFIG = GETSYNTHETICEXAMPLECONFIG(BRANCH, VARIANT) returns a variant
%   that is generated on demand for verification and not shipped:
%
%     'example'      (default) the shipped compact dataset:
%                    highres 4 fields (2 per arm, one dish each);
%                    lowres 2 fields (1 per arm).
%     'dishDesign'   2 arms x 4 dishes x 2 fields with dish and field
%                    random effects and a designed difference, for the
%                    field- and dish-aware statistics; one field carries a
%                    known 1-pixel shift of the FAD maps for the
%                    registration check.
%     'signalSweep'  one geometry imaged at photon scales 1, 0.5, 0.25 and
%                    0.1; geometry and true lifetimes are identical in
%                    every field, only the photon count and noise change.
%
%   These datasets simulate the FITTED MAPS that SymPhoTime 64 exports
%   (Events, I_Sum, A_rel(0), A_rel(1), Tau[1], Tau[2], tau_Av_Amp,
%   tau_Av_Int, Xi^2): per-pixel values are drawn around per-cell and
%   per-compartment truths with photon-count-dependent noise. No decay is
%   simulated or fitted. They test the pipeline's input contract, scale
%   routing, segmentation overlap, lifetime recovery, mask export, QC flags
%   and statistics outputs, not the accuracy of lifetime fitting or any
%   biological effect.
%
%   Every number below is a documented choice made to resemble the two
%   real example fields of this repository (TIFF grid, calibration,
%   lifetime unit, approximate photon counts and cell size), not a
%   measurement.
%
%   See also GENERATEEXAMPLEDATASET, GENERATE_EXAMPLE_DATASETS,
%   SYNTHETICACCEPTANCECRITERIA.

if nargin < 2 || isempty(variant)
    variant = 'example';
end
branch = validatestring(branch, {'highres', 'lowres'});
variant = validatestring(variant, {'example', 'dishDesign', 'signalSweep'});

config = struct();
config.schema = 'metabolic-flim-synthetic-example/1';
config.branch = branch;
config.variant = variant;
config.lifetimeStorageUnit = 'seconds';   % as in the real SymPhoTime exports (values ~1e-9)
config.tiffSoftwareTag = 'Metabolic-FLIM SyntheticDataGenerator (synthetic fitted maps; not SymPhoTime)';
config.dishPattern = 'PD\s*(\d+)';         % stats.acquisitionAware.dishPattern for these labels

%% Geometry and photon counts per branch
switch branch
    case 'highres'
        config.pixelSize_um = 0.4;                 % 25000 pixels/cm, as the real 0.4-um fields
        config.imageSize_px = [200 200];           % 80 x 80 um
        config.labelPrefix = 'SynthHR';
        config.controlKeyword = 'Control';
        config.geometry = struct( ...
            'cellsPerField', 2, ...
            'cellMajor_um', [44 54], ...           % elongated spread HUVEC-like cells
            'cellMinor_um', [18 22], ...
            'cellRotation_deg', [-12 12], ...
            'nucleusMajorFraction', [0.30 0.36], ... % of the cell's major axis
            'nucleusMinorFraction', [0.52 0.60], ...
            'mitoSegmentsPerCell', [26 34], ...
            'mitoSegmentLength_um', [2.4 6.0], ...
            'mitoHalfWidth_px', 1, ...             % 3-pixel (1.2-um) tubes
            'mitoMinGap_px', 2, ...                % segments never touch: fragments are countable
            'mitoNucleusBuffer_px', 2, ...
            'mitoPerinuclearBias', 0.65, ...       % fraction of seeds drawn near the nucleus
            'zoneWidth_um', 3);                     % matches highRes zone width in getDefaultConfig
        % Expected Events per pixel by compartment at photonScale 1.
        config.photons = struct('background', 150, 'cytoplasm', 380, ...
            'mitochondria', 900, 'nucleus', 260);
    case 'lowres'
        config.pixelSize_um = 100 / 30;            % 3000 pixels/cm, as the real 3.33-um fields
        config.imageSize_px = [300 300];           % 1 x 1 mm
        config.labelPrefix = 'SynthLR';
        config.controlKeyword = 'Ctrl';
        config.geometry = struct( ...
            'cellsPerField', [125 150], ...        % real Large_FOV fields: 27-306 cells
            'cellDiameter_um', [28 44], ...        % 8.4-13 pixels; median real mask ~80 pixels
            'cellAspect', [0.6 1.0], ...
            'minGap_px', 2);                       % cells do not touch
        config.photons = struct('background', 200, 'cell', 620);
end
config.treatmentKeyword = 'PBM';

%% Photon-count-dependent pixel noise of the fitted maps
% Standard deviations at N photons: free amplitude fraction 1.0/sqrt(N);
% relative lifetime components 0.9/sqrt(N) (tau1) and 0.6/sqrt(N) (tau2);
% fitted intensity I_Sum = Events * gain * (1 + 0.5/sqrt(N) * z).
% A stand-in for fit precision chosen to give pixel tau_Av_Amp scatter
% similar to the real example maps; not a model of TCSPC fitting.
config.noise = struct('freeFraction', 1.0, 'tau1Relative', 0.9, ...
    'tau2Relative', 0.6, 'intensityRelative', 0.5, ...
    'xi2Mean', 1.05, 'xi2Sd', 0.06);

%% True lifetimes (ns) and amplitude fractions
% NAD(P)H: A_rel(0)/Tau[1] = free, A_rel(1)/Tau[2] = bound.
% FAD:     A_rel(0)/Tau[1] = bound, A_rel(1)/Tau[2] = free.
% (the pipeline's documented channel convention, getFlimTokenMap.m)
config.nadh = struct('tauFree_ns', 0.45, 'tauBound_ns', 3.2, ...
    'tauFreeCellSd_ns', 0.015, 'tauBoundCellSd_ns', 0.08);
config.fad = struct('tauBound_ns', 0.40, 'tauFree_ns', 2.6, ...
    'boundFraction', 0.70, 'boundFractionCellSd', 0.03);
switch branch
    case 'highres'
        % Free NAD(P)H fraction by compartment (higher bound share in
        % mitochondria gives a longer tau_Av_Amp there).
        config.nadh.freeFraction = struct('cytoplasm', 0.80, 'mitochondria', 0.73, ...
            'nucleus', 0.83, 'background', 0.80);
    case 'lowres'
        config.nadh.freeFraction = struct('cell', 0.79, 'background', 0.80);
end
config.nadh.freeFractionCellSd = 0.015;
config.orr = struct('mean', 2.0, 'cellSd', 0.15);   % NAD(P)H I_Sum / FAD I_Sum per cell

%% Design (fields), designed difference and random effects
% designedDifference_ns: PBM minus Control in the expected per-cell NAD(P)H
% tau_Av_Amp, realized through the free fraction:
% delta_a = -delta_tau / (tauBound - tauFree).
config.designedDifference_ns = 0.0;
config.dishSd_ns = 0.0;
config.fieldSd_ns = 0.0;
config.qcInjection = struct('lowPhotonFraction', 0, 'lowPhotonScale', 0.12, ...
    'xi2FailFraction', 0, 'xi2FailMean', 4.0);
config.fadShift_px = 0;          % applied only to fields with field.fadShift ~= 0
switch variant
    case 'example'
        if strcmp(branch, 'highres')
            fields = makeFields(config, {'Control', 'Control', 'PBM', 'PBM'}, [1 2 1 2], [1 1 1 1]);
            fields(2).edgeCell = true;   % one cell extends beyond the field edge
            config.randomSeed = 20261205;
        else
            fields = makeFields(config, {'Control', 'PBM'}, [1 1], [1 1]);
            config.qcInjection.lowPhotonFraction = 0.04;
            config.qcInjection.xi2FailFraction = 0.04;
            config.randomSeed = 20261206;
        end
        config.designedDifference_ns = 0.04;
    case 'dishDesign'
        arms = [repmat({'Control'}, 1, 8), repmat({'PBM'}, 1, 8)];
        dishes = repmat([1 1 2 2 3 3 4 4], 1, 2);
        fieldIdx = repmat([1 2], 1, 8);
        fields = makeFields(config, arms, dishes, fieldIdx);
        fields(3).fadShift = [1.0 0];      % [rows cols] pixels; registration check
        config.designedDifference_ns = 0.05;
        config.dishSd_ns = 0.02;
        config.fieldSd_ns = 0.015;
        config.randomSeed = 20261207 + strcmp(branch, 'highres');
    case 'signalSweep'
        scales = [1 0.5 0.25 0.1];
        fields = makeFields(config, repmat({'Control'}, 1, numel(scales)), ones(1, numel(scales)), 1:numel(scales));
        for k = 1:numel(scales)
            fields(k).photonScale = scales(k);
            fields(k).label = sprintf('%s-%s-PD1-S%03d_%d', config.labelPrefix, ...
                config.controlKeyword, round(100 * scales(k)), k);
        end
        config.sameGeometryForAllFields = true;
        config.randomSeed = 20261209 + strcmp(branch, 'highres');
end
config.fields = fields;
if ~isfield(config, 'sameGeometryForAllFields')
    config.sameGeometryForAllFields = false;
end
config.outputRoot = '';
end

function fields = makeFields(config, arms, dishes, fieldIdx)
fields = struct('label', {}, 'arm', {}, 'dish', {}, 'field', {}, ...
    'photonScale', {}, 'edgeCell', {}, 'fadShift', {});
for k = 1:numel(arms)
    if strcmp(arms{k}, 'Control')
        token = config.controlKeyword;
    else
        token = config.treatmentKeyword;
    end
    fields(end + 1) = struct( ... %#ok<AGROW>
        'label', sprintf('%s-%s-PD%d_%d', config.labelPrefix, token, dishes(k), fieldIdx(k)), ...
        'arm', arms{k}, 'dish', dishes(k), 'field', fieldIdx(k), ...
        'photonScale', 1, 'edgeCell', false, 'fadShift', [0 0]);
end
end
