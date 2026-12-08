function config = getDefaultConfig()
%GETDEFAULTCONFIG Central, documented configuration for the FLIM pipeline.
%
%   CONFIG = GETDEFAULTCONFIG() returns a struct holding every adjustable
%   parameter used by the pipeline, grouped by stage. Copy the result,
%   edit the fields you need, and pass the modified struct into
%   RUN_FLIM_ANALYSIS instead of editing function internals.
%
%   Design rule: this file holds SCIENTIFIC/DEFAULT parameters (acquisition
%   settings, segmentation thresholds, statistical parameters) that were
%   hardcoded inside the original scripts. It does NOT hold spatial scale
%   (always auto-detected, see detectSpatialScale.m) or dataset-specific
%   values that must come from the actual data (see detectResolutionMode.m).
%
%   See also RUN_FLIM_ANALYSIS, VALIDATECONFIGURATION, DETECTSPATIALSCALE.

config = struct();

%% --- Dataset location ---------------------------------------------------
% No default path is provided on purpose (Phase 8: no machine-specific
% hardcoded paths). Set config.datasetRoot before running, or pass a path
% directly to run_flim_analysis.
config.datasetRoot = '';

% '' -> a timestamped folder is created next to datasetRoot.
config.outputRoot = '';

% The high-resolution branch depends on the existing (out-of-scope,
% unmodified) U-Net segmentation code in "Matlab Segmentation models and
% codes". '' -> RUN_FLIM_ANALYSIS falls back to its default assumption
% that this folder is a SIBLING of the FLIM_Pipeline folder (i.e. both
% live directly under the same parent, matching this project's checked-in
% layout). Set this explicitly if the deposit/checkout ever reorganizes
% that layout, or to point at a segmentation-code copy in a different
% location entirely - avoids hardcoding the sibling-folder assumption
% into RUN_FLIM_ANALYSIS itself.
config.segmentationDependencyDir = '';

%% --- Spatial scale -------------------------------------------------------
% Physical pixel size (um/pixel) is auto-detected per dataset from TIFF
% XResolution/YResolution/ResolutionUnit metadata - see
% detectSpatialScale.m. pixelSizeOverride_um is a manual escape hatch for
% a dataset whose acquisition metadata is missing or known-untrustworthy;
% leave empty to require detection (the pipeline errors clearly rather
% than silently guessing when scale cannot be determined and no override
% is supplied).
config.pixelSizeOverride_um = [];

% Unit used by lifetime-valued TIFFs. 'auto' is compatibility-preserving
% but fail-closed: it distinguishes raw seconds (~1e-9) from nanoseconds
% (~1) by magnitude, rejects the intervening ambiguous range, and requires
% every lifetime TIFF in the dataset to resolve identically. Set this to
% 'seconds' or 'nanoseconds' when the acquisition export unit is known.
% All exported pipeline lifetime metrics are converted to nanoseconds.
config.lifetimeInputUnit = 'auto';

%% --- Resolution / branch selection --------------------------------------
% 'auto' (default): choose the branch from the AUTO-DETECTED PHYSICAL
% PIXEL SIZE (see detectResolutionMode.m / detectSpatialScale.m), not
% from which TIFF filenames happen to exist. This was corrected during
% real-execution testing: an earlier version tried to infer the branch
% from which parameter TOKENS were present in the NADH folder, but real
% project data proved both branches' raw folders contain the full set of
% fitting-output files - the original analysis scripts just consumed
% different subsets of what's available, so token presence cannot
% distinguish them. Pixel size can and does (verified: ~0.4 um/px for
% every high-res sample checked, ~3.33 um/px for the low-res dataset - a
% genuine ~8x difference from a real acquisition-objective/zoom
% difference). Low-res uses Cellpose whole-cell segmentation and a
% 9-field metric set; high-res uses U-Net cell/nucleus/mitochondria
% segmentation and a richer per-cell feature set - these are genuinely
% different algorithms, not the same algorithm at different scale - see
% ENGINEERING_LOG.md.
% Set to 'lowres' or 'highres' to force a branch regardless of detected scale.
config.resolutionMode = 'auto';

% Pixel-size boundary (um/pixel) used by detectResolutionMode.m: datasets
% AT OR ABOVE this are 'lowres', below it 'highres'. Default 1.0 um/px -
% chosen centrally, in log-space, between the two verified real values
% (0.4 and 3.3333 um/px), with a large safety margin on both sides.
% Adjust only if a dataset acquired at a genuinely different, not-yet-seen
% scale needs reclassifying.
config.resolutionModeThresholdUm = 1.0;

%% --- Low-resolution branch: Cellpose whole-cell segmentation ------------
% Values preserved from the original Low_resolution_FLIM_Analysis_Code.m
% mainParams.segmentation_params (verified against source, ENGINEERING_LOG.md).
config.lowRes = struct( ...
    'cellposeModel',                'cyto', ...
    'cellposeDiameter_um',          35,   ...  % nominal cell diameter
    'cellposeMinSize_um',           3,    ...  % Cellpose internal min-size filter
    'cellposeFlowThreshold',        1.5,  ...
    'cellposeCellProbThreshold',    0.1,  ...
    'erosionDiskSize_px',           0,    ...
    'minCellArea_px',               12,   ...  % post-segmentation area filter
    'maxCellArea_px',               1000, ...
    'minCellIntensity_au',          100,  ...  % post-segmentation raw-intensity filter
    'maxCellIntensity_au',          8000, ...
    'claheClipLimit',               0.001, ...
    'claheTileGridSize',            [10 10], ...
    'bottomCropFraction',           0.20, ...
    'scaleBarLength_um',            20, ...
    'segmentationMethod',           'ai', ...
    'segmentationAdapter',          [], ...
    'segmentationOptions',          struct(), ...
    'segmentationFcn',              [], ...
    'preserveSegmenterInstances',   false, ... % keep Cellpose instance labels (2026-12; see filterAndPackageLowResSegmentation.m)
    'enableWatershedSplit',         true, ...
    'watershedHMinima',             5,   ...
    'watershedMinSplitArea_px',     100);
    % ^ enableWatershedSplit/watershedHMinima/watershedMinSplitArea_px
    % (2026-08-30): touching-cell splitting via watershed, restored from
    % Low_resolution_FLIM_Analysis_Code.m's own watershed algorithm
    % (written but left commented out/disabled there - see
    % filterAndPackageLowResSegmentation.m's header for the full
    % provenance). enableWatershedSplit=false reproduces the pre-2026-08-30
    % (and original-script-as-found) behavior exactly. watershedHMinima
    % controls how deep a "neck" between two touching cells must be to be
    % treated as a real boundary (the original left this literally as an
    % untuned placeholder, "adjust value if needed"). CORRECTED value
    % (2026-08-30, second pass): an initial validation pass against only 2
    % hand-picked real samples found 1 sufficient, but running the FULL
    % real low-res dataset (48 samples) at hMinima=1 revealed systemic
    % over-segmentation - 46/48 samples gained cells, some +20-30 (~10%
    % of the whole population), and visual inspection of the actual splits
    % (boundary-overlay comparison against the raw intensity image) showed
    % many were branching/elongated single cells being fragmented, not
    % genuine touching pairs. A real hMinima sweep (1/2/3/5/8/12) on 3
    % representative samples showed the split count drops sharply through
    % ~5 and then plateaus (e.g. one sample: +31 cells at hMinima=1 vs.
    % +3 at hMinima=5 vs. +2 at hMinima=8/12) - 5 was chosen as the first
    % value past the steep part of that curve, and re-inspecting the
    % remaining splits at hMinima=5 found them to be genuine narrow-neck
    % dumbbell shapes, not branching-cell fragmentation. See
    % VALIDATION_REPORT.md for the full tuning evidence (both passes).
    % watershedMinSplitArea_px guards against over-segmenting a single
    % small/irregular cell - a component smaller than this is never split
    % even if the distance transform finds a ridge in it.
    % ^ segmentationMethod: 'ai' (publication default) requires Cellpose
    % and fails closed if it is unavailable. 'auto' tries Cellpose and
    % automatically falls back to a classical Otsu+morphology method
    % (segmentLowResCellsClassical.m) if Cellpose is unavailable or
    % errors - the fallback is always logged, never silent. 'ai' requires
    % Cellpose and errors clearly if unavailable (this branch's original,
    % pre-2026-08-30 behavior). 'classical' forces the fallback even when
    % Cellpose is available (e.g. for testing/comparison). See
    % segmentLowResCells.m.
    % ^ segmentationAdapter is the preferred custom-model hook. It uses
    % the common contract result = adapter(context), including integer
    % instanceLabels, capabilities and required model provenance. Options
    % are passed in segmentationOptions. See docs/SEGMENTATION_ADAPTERS.md
    % and examples/. segmentationFcn retains the older branch-specific
    % callback contract for backward compatibility. The two hooks cannot
    % be set together; both bypass segmentationMethod when configured.
    % ^ bottomCropFraction: Fraction of image height RETAINED from the
    % bottom edge, applied only to labels whose name contains both
    % 'Start' and 'PBM'. This is an acquisition-specific correction
    % present in the original script (not an arbitrary constant) - see
    % HARDCODING_AUDIT.md. Preserved as a named, documented config field
    % instead of an inline literal.
    % ^ scaleBarLength_um: matches the original low-res CreateOMIOverlay's
    % actual hardcoded value (20 um) - its adjacent code comment claimed
    % "100 um scale bar" (a stale/wrong comment, see HARDCODING_AUDIT.md
    % and BUG_REPORT.md B24), but the value actually used was 20. Named
    % here explicitly so no comment can ever drift out of sync with it
    % again.

%% --- High-resolution branch: U-Net cell/nucleus/mito segmentation -------
% Segmentation thresholds preserved from segmentCellsEnhanced.m /
% segmentFLIMImagesPro.m defaults (the trained U-Net model itself is
% out of scope for this refactor - deep learning is not modified).
% minNucleusArea_px: see HARDCODING_AUDIT.md - the original segmentation
% wrapper's docstring said its default was 100, but its actual inputParser
% default was 200; this refactor makes 100 explicit here and lets it be
% overridden via config like every other parameter.
config.highRes = struct( ...
    'minCellArea_px',        500,  ...
    'minNucleusArea_px',     100,  ...
    'maxNucleusArea_px',     Inf,  ...
    'cleanMasks',            true, ...
    'minBranchLength_um',    1.2,  ...  % mitochondrial skeleton min branch length
    'perinuclearZoneWidth_um', 3,  ...  % cytoplasm-within-X-um-of-nucleus
    'peripheralZoneWidth_um',  3,  ...  % cytoplasm-within-X-um-of-cell-boundary
    'zonePartition',           'independent', ... % 'independent' | 'exclusive' (see buildIntracellularZones.m)
    'scaleBarLength_um',       10, ...
    'segmentationMethod',      'ai', ...
    'segmentationAdapter',     [], ...
    'segmentationOptions',     struct(), ...
    'segmentationFcn',         [], ...
    'enableWatershedSplit',    true);
    % ^ enableWatershedSplit (2026-08-30): nucleus-seeded marker-controlled
    % watershed splitting of touching-cell blobs in the AI (U-Net) path -
    % see segmentHighResCells.m's SPLITTOUCHINGCELLSBYNUCLEUS for the
    % full method and tuning evidence. false reproduces the
    % pre-2026-08-30 behavior exactly (touching cells left as one merged
    % blob). No low-res-style HMinima-equivalent parameter is needed here:
    % the number of nucleus markers directly controls the number of
    % resulting basins, unlike the low-res branch's shape-only approach.
    % ^ segmentationMethod/segmentationAdapter/segmentationFcn: same
    % meanings as the low-resolution fields above -
    % 'auto' tries the U-Net dependency and automatically falls back to a
    % classical cell-mask-only method (segmentHighResCellsClassical.m) if
    % unavailable; segmentationAdapter lets a researcher wire in their own
    % model through the shared context/result contract. UNLIKE the low-res
    % branch, a custom high-res model
    % does not have to provide all 4 mask classes (cell/nucleus/mito/
    % cytoplasm) - computeHighResMetrics.m gracefully NaN-flags whichever
    % metrics depend on a class the model's `capabilities` field doesn't
    % include (see its header, "GRACEFUL DEGRADATION"), rather than
    % requiring a full 4-class model or crashing. See segmentHighResCells.m
    % and README.md's "Custom or fallback segmentation" section.

%% --- Grouping / experimental design --------------------------------------
% Controls how sample labels (e.g. "Ctrl-PD1-50%-00h_1",
% "PBM-PD2-90%-808nm-18h_1") are parsed into experimental groups.
% controlKeyword/treatmentKeyword accept a cellstr of synonyms, matched
% case-insensitively as a TOKEN PREFIX by groupSamplesByCondition.m.
% Synonyms are needed because low-res labels use "Ctrl" while high-res
% sample folders use "Control" (often fused with a replicate digit, e.g.
% "ExampleCells_Control2"); prefix matching is what handles that fusion. Canonical
% output casing is always the FIRST entry in each list ('Ctrl'/'PBM').
config.grouping = struct( ...
    'delimiter',            '-', ...
    'controlKeyword',       {{'Ctrl', 'Control'}}, ...
    'treatmentKeyword',     {{'PBM'}}, ...
    'stripReplicateSuffix', true,  ...    % drop trailing "_<digits>"
    'stripDonorTokens',     true,  ...    % drop "PD<digits>" tokens
    'preserveWavelength',   true, ...
    'treatmentOnlyComparisonTokenPatterns', {{'^\d+nm$'}});
    % ^ FIX for a confirmed bug (ENGINEERING_LOG.md): the original
    % concatDataByGroup silently dropped wavelength tokens (e.g. "808nm")
    % from the group key, which would pool samples differing only in
    % wavelength into the same group. Default here is corrected behavior
    % (wavelength retained as part of the group identity). Set false only
    % to reproduce the original (buggy) pooling behavior for direct
    % regression comparison against historical results.
    % ^ treatmentOnlyComparisonTokenPatterns: retain wavelength in every
    %   reported treatment group, but permit a wavelength-unspecified
    %   control (e.g. Ctrl-90%-00h) to serve as the comparator for each
    %   wavelength-specific treatment (e.g. PBM-90%-808nm-00h). The
    %   matching rule is explicit and provenance-recorded by
    %   findComparisonPairs; a wavelength-specific control is matched
    %   exactly and is never cross-matched to a different wavelength.
    %   Set {} to require exact condition-suffix equality only.

%% --- Statistics ------------------------------------------------------------
% randomSeed: FIX - the original had no seed at all (non-reproducible
% bootstrap/GMM); with the default numeric seed the pipeline calls
% rng(randomSeed) once before any resampling. Set [] only when the caller
% deliberately manages the current random stream. removeOutliers: opt-in; ported from the (incomplete)
% Statsiscs_V2_C2_outlire_10May25.m prototype's validated Tukey-fence
% logic, wired into the canonical V2_C2 statistics implementation.
% testMethod: 'automatic' runs pre-assumption tests for every comparison:
% Shapiro-Wilk independently in both groups (Lilliefors only if Shapiro-
% Wilk cannot execute), followed by an absolute-deviation Levene test.
% It selects Student's t-test for normal/equal-variance data, Welch's
% t-test for normal/unequal-variance data, and Mann-Whitney otherwise.
% Expert overrides are 'student-t', 'welch-t', 'mann-whitney', and
% 'ks-two-sample'; assumption evidence remains reported when forced.
% multipleComparisonCorrection defaults to 'none' for compatibility with
% this project's original cell-level analysis. BH-FDR and Bonferroni are
% available explicitly for a user-defined comparison family.
% Valid values: 'none' | 'bonferroni' | 'benjamini-hochberg'.
% statisticalUnit: 'cell' is the project default because the supplied
% experiments define each segmented cell as the statistical observation,
% matching the intended original analysis. 'sample' remains selectable
% and first collapses cells to one mean per image/FOV. Neither label alone
% asserts a donor/animal hierarchy; users must choose the unit encoded by
% their study design.
% Valid values: 'cell' | 'sample'.
config.stats = struct( ...
    'alpha',                 0.05, ...
    'bootstrapIterations',   1000, ...
    'randomSeed',            42,   ...
    'removeOutliers',        false, ...
    'outlierIqrMultiplier',  1.5,  ...
    'testMethod',            'automatic', ...
    'multipleComparisonCorrection', 'none', ...
    'statisticalUnit',       'cell', ...
    'includeLegacyWithinImageOmiInInference', true, ...
    'includeChannelIntensityEndpoints', false, ...
    'acquisitionAware',      struct( ...
        'enabled',               true, ...
        'bootstrapIterations',   2000, ...
        'minAcquisitionsPerArm', 2, ...
        'blockOnRepetitionRate', true, ...
        'repetitionRatePattern', '(\d+)\s*MHz', ...
        'dishPattern',           ''));
    % ^ acquisitionAware (2026-12): in addition to the legacy cell- or
    %   sample-level tests, fit value ~ treatment + (1 | acquisition) for
    %   every endpoint and pair (REML, Satterthwaite df), plus a Welch test
    %   on acquisition medians and an acquisition-cluster bootstrap. The
    %   result also reports the intraclass correlation and design effect.
    %   Written to AcquisitionAwareStatistics.csv/.mat; it never changes the
    %   legacy StatisticalResults outputs. When blockOnRepetitionRate is true
    %   and labels encode different laser repetition rates within a pair
    %   (repetitionRatePattern), the rate is added as a blocking fixed
    %   effect. See runAcquisitionAwareContrast.m.
    % ^ dishPattern (2026-12): when treatment is assigned to dishes and the
    %   image labels name the dish, set a regular expression whose first
    %   token (or whole match) identifies the dish within each condition
    %   group, e.g. 'PD\s*(\d+)' for labels like 'Ctrl-PD1-50%-00h_3' or
    %   '(1st|2nd|3rd|4th)' for 'Control_2nd PD_40 MHz_7'. Labels without a
    %   match form one 'unlabelled' dish per group. The statistics table then
    %   adds dish-level contrasts (cells -> field median -> dish mean, t-test
    %   on dish means, nested mixed-model cross-check). Empty (default) = off,
    %   and the outputs are unchanged. See runDishLevelContrast.m.
    % ^ includeChannelIntensityEndpoints (December 2026): false (default)
    %   keeps per-channel fitted-intensity (I_Sum) and photon-count (Events)
    %   columns in the canonical per-cell tables but leaves them out of the
    %   statistics panels, the acquisition-aware statistics and the
    %   group-summary workbooks; see CHANNELINTENSITYENDPOINTNAMES for the
    %   list. Two-channel derived measures (ORR, NMI, FLIRR) are unaffected.
    %   true restores the panel of runs made before this setting existed; a
    %   saved configuration without the field behaves as true.
    % ^ The legacy OMI is normalized separately inside every image, which
    %   constrains each image mean to approximately one. It is exported
    %   for compatibility/within-image heterogeneity, but is not a valid
    %   generic between-image mean endpoint. It is included by default to
    %   preserve the original cell-level analysis panel; set false to
    %   exclude it from automatic inference while retaining the column.

%% --- Quality control / consensus-guidelines disclosure (optional) --------
% Opt-in (disabled by default) - surfaces already-computed fit-quality
% (Xi^2) and photon-count (Events) data as a QC report, and auto-generates
% a run-level methods/compliance summary declaring the ORR convention this
% pipeline uses. Targets the Nov-2025 consensus guidelines for cellular
% label-free optical metabolic imaging (Georgakoudi et al., J. Biomed.
% Opt. 30(S2):S23901, 2025): (a) explicitly declare which ORR convention
% is used, (b) report fit-quality (chi-square) distributions, (c) report
% photon-count/SNR information. Low-res Xi^2 is already computed
% unconditionally by computeLowResMetrics.m; enabling this option adds
% NEW per-cell Events-mean (photon-count) columns to both branches, and
% NEW Xi^2 columns to the high-res branch specifically (gracefully
% degrading to "not available" if a real dataset lacks the underlying
% Tau[1]/Tau[2]/Xi^2 files - see loadOptionalHighResFitQualityTokens.m).
% enabled=false by construction never changes any existing pipeline
% output. EVERY field below is a CATEGORY C methodological default.
config.qc = struct( ...
    'enabled',                 false, ...
    'xi2WarnThreshold',        1.3, ...
    'xi2FailThreshold',        3.0, ...
    'minPhotonCount',          100, ...
    'flagOnly',                true, ...
    'excludeFailedFitPixels',  false, ...
    'declaredOrrConvention',   'NAD(P)H/FAD');
    % ^ excludeFailedFitPixels (version 1.0.1): when true (and enabled is
    %   true), pixels whose chi-squared is at or above xi2FailThreshold are
    %   removed, channel by channel, from every fitted map after segmentation
    %   and before measurement (applyFitQualityPixelExclusion.m). Areas and
    %   the photon-count image are unchanged; NADH_X2_FracFail and
    %   FAD_X2_FracFail give the excluded fraction per cell. Default false.
    %   From 1.0.1, NADH_X2 and FAD_X2 are per-cell medians of the pixel
    %   chi-squared (1.0.0: means, which isolated failed pixels can dominate).
    % ^ enabled: opt-in; running QC/compliance reporting never happens
    %   unless a researcher explicitly turns it on.
    % ^ xi2WarnThreshold: 1.3 - a commonly cited soft threshold in TCSPC
    %   literature for a multi-exponential fit's quality starting to
    %   degrade; flags cells for review only, never excludes them.
    % ^ xi2FailThreshold: 3.0 - a commonly cited hard threshold for an
    %   unreliable multi-exponential fit; flagged cells are reported, and
    %   only ever excluded from statistics if flagOnly=false (see below) -
    %   never silently dropped.
    % ^ minPhotonCount: 100 - an adjustable floor on mean per-cell photon
    %   count (the Events channel, a raw per-pixel photon-count map) below
    %   which SNR is considered too low for a reliable fit-derived metric;
    %   a stated, adjustable floor, not a physical constant.
    % ^ flagOnly: true (default) = QC thresholds only annotate/report,
    %   never filter mainTable/cellNetworkTable or grouped/statistical
    %   analysis. false = exclude Xi^2-fail/below-min-photon cells from
    %   grouped point estimates and the statistics-input table - a
    %   materially stronger, deliberate
    %   opt-in behavior change a researcher must choose explicitly.
    % ^ declaredOrrConvention: records, verbatim, which ORR formula this
    %   pipeline already uses in code (computeLowResMetrics.m/
    %   computeMetabolicFormulaImages.m: NADH_iSum/FAD_iSum) so
    %   the auto-generated compliance report can state it without
    %   re-deriving it from source - a documentation field, not a
    %   computational one; do not change this without also changing the
    %   actual ORR formula in code (which uses safeRatio and records an
    %   unsupported zero/nonfinite denominator as NaN; they must stay in sync).

%% --- Phasor-coordinate analysis (optional) --------------------------------
% Opt-in (disabled by default) - derives phasor (g,s) coordinates from
% ALREADY-COMPUTED bi-exponential fit parameters (tau1/tau2/aRel0/aRel1) -
% no raw TCSPC decay data required. Phasor analysis is a near-universally
% recognized complementary FLIM representation in this literature
% (dedicated open-source tools: PhasorPy, napari-phasors, FLIMPA), giving
% a model-independent visual cross-check of the fit-based metabolic-state
% assignment. enabled=false by construction never changes any existing
% pipeline output. EVERY field below is a CATEGORY C methodological
% default.
config.phasor = struct( ...
    'enabled',                     false, ...
    'laserRepRateMHz',             [], ...
    'laserRepRateSource',          'config', ...
    'laserRepRateLabelPattern',    '(\d+)\s*MHz', ...
    'referenceMonoLifetimes_ns',   [0.4 4]);
    % ^ enabled: opt-in; running phasor analysis never happens unless a
    %   researcher explicitly turns it on.
    % ^ laserRepRateMHz: [] (NO default, deliberately) - the laser pulse
    %   repetition rate is REQUIRED for the phasor transform (omega =
    %   2*pi*rate); real high-res sample labels in this project's own
    %   dataset show BOTH 40 MHz and 80 MHz within the SAME dataset folder
    %   (verified, not assumed) - an assumed single default would silently
    %   mis-compute phasor coordinates for whichever samples used the
    %   other rate. Errors clearly (does not guess) when enabled=true and
    %   no rate is resolvable for a given sample - matches
    %   pixelSizeOverride_um's own "error clearly rather than silently
    %   guess" precedent (see above).
    % ^ laserRepRateSource: 'config' (default) = always use
    %   laserRepRateMHz for every sample. 'labelToken' = parse a per-
    %   sample rate from that sample's own label via
    %   laserRepRateLabelPattern first (this project's real high-res
    %   labels carry a genuine, confirmed MHz token), falling back to
    %   laserRepRateMHz (with a logged warning) when the pattern does not
    %   match - e.g. this project's real low-res labels, which carry no
    %   MHz token at all.
    % ^ laserRepRateLabelPattern: a CONFIGURABLE regex (not hardcoded),
    %   default matches this project's own real confirmed label
    %   convention ("<digits> MHz", e.g. "80 MHz") - a different lab's
    %   label convention can be supported by changing this one field
    %   instead of editing code, per an explicit user requirement that
    %   this whole pipeline stay modular for other researchers'
    %   experimental/labeling conventions.
    % ^ referenceMonoLifetimes_ns: [0.4 4] - single-exponential reference
    %   lifetimes (approximate free/bound NADH literature range) drawn as
    %   markers on the phasor plot for visual orientation - a display
    %   convenience, not a computation input; adjustable to whatever
    %   reference values a researcher prefers.

%% --- Cell phenotype clustering & metric modularity (optional) ------------
% Opt-in (disabled by default) unsupervised analysis layer: (A) clusters
% cells into metabolic phenotypes, (B) groups co-varying metrics into
% correlation "modules" (WGCNA-style) and tests module eigenscores between
% groups, (C) a whole-panel MANOVA - see functions/clustering/ and
% runCellPhenotypeClustering.m. Runs on EITHER resolution branch via one
% shared, branch-agnostic core (BUILDMETRICMATRIX handles the low-res
% per-sample-cell-array-vs-high-res-per-cell-row shape difference).
% enabled=false by construction never changes any existing pipeline
% output - run_flim_analysis.m only calls into this module when true.
% EVERY field below is a CATEGORY C methodological default (a stated
% choice with a rationale, not "the" way to do this analysis) - see each
% comment.
config.clustering = struct( ...
    'enabled',                 false, ...
    'branches',                {{'highres', 'lowres'}}, ...
    'metricPanel',             {{}}, ...
    'method',                  'kmeans', ...
    'kRange',                  [2 8], ...
    'criterion',                'silhouette', ...
    'forcedK',                 [], ...
    'randomSeed',               42, ...
    'embeddingMethod',          'pca', ...
    'moduleCorrelationMethod',  'spearman', ...
    'moduleEdgeThreshold',      0, ...
    'moduleMinSize',            3);
    % ^ enabled: opt-in; running this analysis never happens unless a
    %   researcher explicitly turns it on.
    % ^ branches: which resolution branch(es) this analysis runs on, IF
    %   that branch is the one actually detected/processed for a given
    %   run (a single run_flim_analysis.m execution only ever processes
    %   ONE branch - see detectResolutionMode.m); listing both here by
    %   default just means "run it regardless of which branch this
    %   dataset turns out to be", not "run it twice per execution".
    % ^ metricPanel: {} (default) = auto-select every numeric non-ID,
    %   non-flag column for the detected branch (see BUILDMETRICMATRIX.m).
    %   Set to a cellstr of specific column names to restrict clustering/
    %   modularity to a chosen metric subset instead.
    % ^ method: 'kmeans' (default, fast, well-understood) | 'gmm'
    %   (soft/elliptical clusters, via fitgmdist) | 'hierarchical' (via
    %   clusterdata) - kmeans chosen as the default for its simplicity and
    %   because it is the most commonly reported method in this
    %   literature; the other two are supported, not deprecated,
    %   alternatives.
    % ^ kRange: [2 8] - the candidate cluster-count search range passed to
    %   evalclusters when forcedK is empty. Chosen as a broad-but-bounded
    %   default (2 = the minimum meaningful partition; 8 = a ceiling
    %   judged unlikely to be exceeded by genuinely distinct metabolic
    %   phenotypes in a single-cell-type dataset like this one, without
    %   being so large the search becomes slow or the result
    %   over-fragmented) - adjust per dataset via config.clustering.kRange.
    % ^ criterion: 'silhouette' (default) - evalclusters' criterion for
    %   selecting K; a standard, interpretable choice (bounded in
    %   [-1, 1], works across all 3 supported methods) over the
    %   alternatives ('CalinskiHarabasz', 'DaviesBouldin', 'gap').
    % ^ forcedK: [] (default) = auto-select K via criterion above. Set to
    %   a positive integer to skip the search and force a specific K
    %   (e.g. to match a hypothesis-driven number of expected phenotypes).
    % ^ randomSeed: 42 - FIX/consistency with the rest of this pipeline
    %   (see config.stats.randomSeed's own doc): kmeans/gmm/evalclusters
    %   internally use randomized initialization; this pipeline never
    %   leaves a randomized analysis unseeded.
    % ^ embeddingMethod: 'pca' (default) - deterministic, fast 2-D
    %   projection for the cluster scatter plot. 'tsne' is a documented,
    %   opt-in alternative (can reveal nonlinear structure PCA misses,
    %   but is non-deterministic run-to-run and slower) - see
    %   clusterCellPhenotypes.m.
    % ^ moduleCorrelationMethod: 'spearman' (default) - more robust than
    %   Pearson to the many nonlinear ratio-type metrics in this panel
    %   (e.g. zonal ratios, enrichment ratios); 'pearson'/'kendall' are
    %   also valid values (passed straight through to corr()).
    % ^ moduleEdgeThreshold: 0 (default) = a dense weighted graph (every
    %   nonzero |correlation| is an edge) fed to community detection - the
    %   most information-preserving default. Set to a value in (0, 1] to
    %   zero out weak edges below that |correlation| before community
    %   detection (a sparser graph, faster and sometimes cleaner modules
    %   on a very large metric panel, at the cost of discarding weak
    %   real correlation structure).
    % ^ moduleMinSize: 3 (default) - a module smaller than this many
    %   metrics is still assigned in the module table (so nothing is
    %   silently dropped) but flagged not reportable and does not get a
    %   module eigenscore (a 1-2 metric "module" is not a meaningfully
    %   distinct biological grouping worth reporting/testing on its own).

%% --- Supervised classification / feature importance (optional) -----------
% Opt-in (disabled by default) - trains a Ctrl-vs-treatment classifier
% (TreeBagger by default) on the SAME per-cell metric panel
% BUILDMETRICMATRIX.m already assembles for clustering. Classification uses
% its unstandardized values and fits centering/scaling inside each
% held-out-image training fold, reports group-aware cross-validated
% accuracy/AUC and feature
% importance - a natural, moderate-effort complement to the unsupervised
% clustering/MANOVA work, matching the established literature precedent
% of ML-based classification of metabolic phenotype from FLIM/
% segmentation features. enabled=false by construction never changes any
% existing pipeline output. EVERY field below is a CATEGORY C
% methodological default.
config.classification = struct( ...
    'enabled',              false, ...
    'method',                'treebagger', ...
    'numTrees',              200, ...
    'kFolds',                5, ...
    'randomSeed',            42, ...
    'minCellsPerGroup',      20);
    % ^ enabled: opt-in; running classification never happens unless a
    %   researcher explicitly turns it on.
    % ^ method: 'treebagger' (default) - the most commonly reported method
    %   in the cited FLIM+ML literature; gives built-in out-of-bag
    %   permutation feature importance for free (no held-out validation
    %   set needed beyond the CV folds already being computed).
    %   'fitcensemble' (bagged trees) is a documented, supported
    %   alternative.
    % ^ numTrees: 200 - a standard, well-tested random-forest size for
    %   stable out-of-bag error estimates on a dataset this size without
    %   being needlessly slow.
    % ^ kFolds: 5 - requested number of stratified, whole-ImageLabel
    %   cross-validation folds. The classifier transparently reduces this
    %   to the number of independent images in the smaller class (and
    %   skips if fewer than two images per class exist); cells from one
    %   image never cross train/test partitions.
    % ^ randomSeed: 42 - same reproducibility convention as
    %   config.stats.randomSeed/config.clustering.randomSeed.
    % ^ minCellsPerGroup: 20 - below this, cross-validated classification
    %   metrics are unstable/uninformative for a binary task; the
    %   orchestrator also requires at least two independent images per
    %   class. It skips (logged, not erroring) rather than reporting a
    %   misleadingly precise-looking number from too few independent
    %   units - same "skip with a clear log message" precedent as
    %   runCellPhenotypeClustering.m's own TooFewCells guard.

%% --- Output / execution ------------------------------------------------
% Timestamped output-folder naming (Results_dd-mmm-yyyy_HHhMMmSSs, matching
% the original scripts' convention) is built directly in run_flim_analysis.m
% via datetime component accessors - not a configurable format string here,
% since MATLAB's datestr() cannot parse that literal-character pattern
% (found via real execution; removed a dead config field that looked
% functional but wasn't actually wired to anything after that fix).
% allowReuseOutputRoot (2026-08-30, external review - "the script can
% retain a previous base-workspace outputRoot, risking output reuse or
% overwrite"): RUN_FLIM_ANALYSIS.m only auto-generates a fresh timestamped
% outputRoot when the base-workspace variable is EMPTY - a stale non-empty
% value left over from a previous run in the same MATLAB session would
% otherwise be silently reused, mixing or overwriting that prior run's
% output. Nonempty-root reuse is now rejected even when this legacy field
% is true; the field remains in the schema so saved configurations fail
% with an actionable migration message rather than a missing-field error.
config.output = struct( ...
    'saveFigures',           true, ...
    'saveOverlays',          true, ...
    'saveLabelMasks',        true, ...
    'verbose',               true, ...
    'allowReuseOutputRoot',  false);
% saveLabelMasks (2026-12): write the segmentation actually used for the
% measurements as lossless label images next to the rendered overlays
% (uint16 cell labels; uint8 nucleus/cytoplasm/mitochondrion masks in the
% high-resolution branch) with a JSON sidecar of SHA-256 digests. This
% allows re-analysis, manual correction and accuracy scoring without
% re-running segmentation. See saveSegmentationLabelMasks.m.

%% --- Display of saved overlays (December 2026) ---------------------------
% channelIntensityViews: false (default) renders every saved overlay from
% the NAD(P)H amplitude-weighted lifetime map (tau_Av_Amp, ns) and the
% measurement masks, and the ORR and OMI views on a neutral background.
% true restores the earlier backgrounds, which are the processed NAD(P)H
% (and, for ORR/OMI, NAD(P)H+FAD) photon-count (Events) images; those
% views are labelled as photon counts. Events is also the image the
% built-in segmenters receive. A saved configuration without this section
% behaves as true, so older runs replay unchanged.
% lifetimeRange_ns: fixed colour range of the lifetime maps, recorded with
% every overlay in <sample>_Overlay_display.json so that colours mean the
% same lifetime in every field of a run.
config.display = struct( ...
    'channelIntensityViews', false, ...
    'lifetimeRange_ns',      [0.5 1.5], ...
    'lifetimeColormap',      'parula');

%% --- Inter-channel registration check (2026-12) --------------------------
% Estimates the translation between the NAD(P)H and FAD intensity images of
% every acquisition by sub-pixel cross-correlation and writes
% ChannelRegistrationQC.csv. This is an image-based consistency check, not
% a physical calibration: it never changes measurements and never sets
% ColocalizationRegistrationVerified. A pair whose shift magnitude is at
% most tolerance_px is labelled registration-consistent.
config.registration = struct( ...
    'estimate',            true, ...
    'tolerance_px',        0.5, ...
    'minPeakCorrelation',  0.2, ...
    'upsampleFactor',      20);
% minPeakCorrelation: below this inter-channel correlation the shift is
% reported as undetermined (observed on real data: one acquisition with a
% very weak FAD image gave a correlation of 0.05 and a spurious 80-pixel
% shift; two further weak-FAD acquisitions had correlations near 0.1 and all
% others 0.35-0.87).

end
