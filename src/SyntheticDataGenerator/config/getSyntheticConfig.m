function config = getSyntheticConfig(branch)
%GETSYNTHETICCONFIG Default, documented configuration for the synthetic
%FLIM dataset generator.
%
%   CONFIG = GETSYNTHETICCONFIG(BRANCH) returns a struct holding every
%   adjustable parameter for generating one resolution branch's synthetic
%   dataset. BRANCH is 'highres' or 'lowres' - it sets the branch-specific
%   defaults (image size, physical pixel size, cell size range) to match
%   this project's own real datasets; every other field is branch-
%   independent and can be overridden after calling this function.
%
%   This mirrors FLIM_Pipeline's own GETDEFAULTCONFIG.m style
%   (documented struct, copy-and-edit) but is intentionally a separate,
%   standalone file - the synthetic-data generator does not depend on or
%   modify anything inside FLIM_Pipeline.
%
%   See also GENERATESYNTHETICDATASET, GENERATE_SYNTHETIC_DATASETS.

if ~ismember(branch, {'highres', 'lowres'})
    error('getSyntheticConfig:InvalidBranch', ...
        'branch must be ''highres'' or ''lowres'' (got "%s").', char(branch));
end

config = struct();
config.branch = branch;

%% --- Physical scale / image geometry -------------------------------------
% Verified against the real checked-in datasets (ENGINEERING_LOG.md /
% detectSpatialScale.m in FLIM_Pipeline): high-res ~0.4 um/px at 200x200 px,
% low-res ~3.3333 um/px at 300x300 px.
switch branch
    case 'highres'
        config.pixelSize_um         = 0.4;
        config.imageSize_px         = [200, 200];
        config.cellDiameterRange_um = [8, 18];
        config.numCellsRange        = [15, 25];
    case 'lowres'
        config.pixelSize_um         = 100/30; % 3.3333 um/px
        config.imageSize_px         = [300, 300];
        config.cellDiameterRange_um = [20, 45];
        config.numCellsRange        = [15, 25];
end

%% --- Experimental design --------------------------------------------------
% Two conditions per dataset, canonical labels matching FLIM_Pipeline's
% own default config.grouping keyword synonyms ({'Ctrl','Control'} /
% {'PBM'}) so grouping/stats/clustering/classification all work with zero
% config changes downstream. Sample labels are prefixed 'SynthHR'/'SynthLR'
% so synthetic samples can never be mistaken for real ones.
switch branch
    case 'highres'
        config.labelPrefix    = 'SynthHR';
        config.controlKeyword = 'Control';
    case 'lowres'
        config.labelPrefix    = 'SynthLR';
        config.controlKeyword = 'Ctrl';
end
config.treatmentKeyword       = 'PBM';
config.numReplicatesPerCondition = 8;

%% --- Designed biological effect (Control vs Treated) ----------------------
% Arbitrary, FIXED, and fully documented validation choices - not a
% biological claim. baselineOrr/orrShift move the pipeline's ORR
% (NADH_iSum/FAD_iSum); nadhFreeFractionShift/
% fadFreeFractionShift move NADH_MetInd (NADH_aRel0/NADH_aRel1) and the
% analogous FAD ratio. Every one of these is recorded verbatim in the
% generated dataset's ground_truth.json/DOCUMENTATION.md so a downstream
% pipeline run's grouped results can be checked against a known target.
% nadhBaselineFreeFraction/fadBaselineFreeFraction are the Control-group
% per-cell free-amplitude-fraction targets that nadhFreeFractionShift/
% fadFreeFractionShift are added to for the Treated group (see
% simulateChannelParameters.m) - kept here, not hardcoded inside that
% function, specifically so EVALUATEPIPELINEOUTPUT.m can compute an exact
% predicted NADH_MetInd/FAD ratio target from config alone, for a real
% quantitative (not just directional) comparison against pipeline output.
config.effect = struct( ...
    'orrConvention',              'NAD(P)H/FAD', ...
    'baselineOrr',                0.45, ...
    'orrShift',                    0.06, ...
    'nadhBaselineFreeFraction',    0.60, ...
    'nadhFreeFractionShift',       0.08, ...
    'fadBaselineFreeFraction',     0.55, ...
    'fadFreeFractionShift',       -0.05);

%% --- Injected QC-flaggable outliers ---------------------------------------
% Fractions of a sample's cells deliberately given bad fit quality (Xi^2)
% or low photon counts (Events), matching FLIM_Pipeline's own default QC
% thresholds (config.qc.xi2WarnThreshold=1.3, xi2FailThreshold=3.0,
% minPhotonCount=100 - see getDefaultConfig.m) so running the QC
% workstream against generated data should flag close to these exact
% fractions of cells - see runQualityControlReport.m.
config.qcOutlier = struct( ...
    'xi2FailFraction', 0.05, ...
    'xi2WarnFraction', 0.05, ...
    'lowPhotonFraction', 0.05);

%% --- Reproducibility / token completeness ---------------------------------
config.randomSeed = 42;

% true (default): also write the non-consumed acquisition tokens
% (A[1], A[2], A_Sum, "Average life time", Bkgr_Dec, Bkgr_IRF,
% Intensity 1, Intensity 2, Shift_IRF) that real SymPhoTime-exported
% folders contain regardless of resolution branch (see
% detectResolutionMode.m in FLIM_Pipeline) - makes the generated folder
% structurally indistinguishable from a real one, not just minimally
% sufficient for the pipeline to run. false = write only the tokens
% FLIM_Pipeline actually requires for this branch (getTokenList.m).
config.includeExtraAcquisitionTokens = true;

%% --- Output location -------------------------------------------------------
% '' -> GENERATE_SYNTHETIC_DATASETS.m defaults to
% Project data/Synthetic_FLIM/<HighRes|LowRes>/run_<timestamp>/, a sibling
% of the real HighRes_FLIM/LowRes_FLIM folders.
config.outputRoot = '';

end
