function summary = generateSyntheticDataset(config)
%GENERATESYNTHETICDATASET Generate one full synthetic FLIM dataset run.
%
%   SUMMARY = GENERATESYNTHETICDATASET(CONFIG) generates CONFIG.branch's
%   ('highres'|'lowres') synthetic dataset under CONFIG.outputRoot (a
%   single run folder - see GENERATE_SYNTHETIC_DATASETS.m for how this is
%   normally chosen): writes the NADH/FAD raw-TIFF tree, a ground-truth
%   manifest, and a human-readable documentation file.
%
%   Two conditions (Control, Treated) x CONFIG.numReplicatesPerCondition
%   replicate samples are generated, each with its own random cell layout,
%   a designed Control-vs-Treated effect (CONFIG.effect), and a known set
%   of injected QC-flaggable outlier cells (CONFIG.qcOutlier) - see
%   GENERATECELLFIELD, SIMULATECHANNELPARAMETERS.
%
%   A single RandStream, seeded from CONFIG.randomSeed, is threaded
%   through every random draw (cell placement, outlier assignment, both
%   channels' pixel simulation) in a fixed sample/channel order, so the
%   SAME config + seed always reproduces byte-identical output.
%
%   INPUT
%       config - struct from GETSYNTHETICCONFIG (optionally edited).
%                Requires config.outputRoot to be a non-empty path (the
%                RUN folder - RawData/GroundTruth/DOCUMENTATION.md are
%                written directly under it).
%
%   OUTPUT
%       summary - struct: branch, outputRoot, config (echoed), samples
%                (struct array: label, condition, numCells, per-channel
%                cellTruth - see SIMULATECHANNELPARAMETERS).
%
%   See also GETSYNTHETICCONFIG, GENERATECELLFIELD,
%   SIMULATECHANNELPARAMETERS, WRITEFLIMPARAMETERTIFF,
%   WRITEDATASETDOCUMENTATION.

if isempty(config.outputRoot)
    error('generateSyntheticDataset:NoOutputRoot', ...
        'config.outputRoot must be set to the run''s output folder.');
end

rawDataRoot = fullfile(config.outputRoot, 'RawData');
nadhRoot = fullfile(rawDataRoot, 'NADH');
fadRoot  = fullfile(rawDataRoot, 'FAD');
if ~isfolder(nadhRoot); mkdir(nadhRoot); end
if ~isfolder(fadRoot);  mkdir(fadRoot);  end

rngStream = RandStream('mt19937ar', 'Seed', config.randomSeed);

conditions = struct('label', {config.controlKeyword, config.treatmentKeyword}, ...
                     'kind',  {'Control', 'Treated'});

tokenPlan = buildTokenPlan(config);

samples = struct('label', {}, 'condition', {}, 'numCells', {}, 'cellMaskRelativePath', {}, ...
    'nadhCellTruth', {}, 'fadCellTruth', {});

for c = 1:numel(conditions)
    for r = 1:config.numReplicatesPerCondition
        label = sprintf('%s_%s%02d', config.labelPrefix, conditions(c).label, r);

        cellField = generateCellField(config.imageSize_px, config.pixelSize_um, ...
            config.numCellsRange, config.cellDiameterRange_um, rngStream);

        outlierAssignment = assignOutlierCells(cellField.numCells, config.qcOutlier, rngStream);

        [nadhData, nadhTruth] = simulateChannelParameters(cellField, 'NADH', ...
            conditions(c).kind, config.effect, outlierAssignment, rngStream);
        [fadData, fadTruth] = simulateChannelParameters(cellField, 'FAD', ...
            conditions(c).kind, config.effect, outlierAssignment, rngStream);

        writeChannelTokens(fullfile(nadhRoot, label), label, nadhData, tokenPlan, config.pixelSize_um);
        writeChannelTokens(fullfile(fadRoot, label), label, fadData, tokenPlan, config.pixelSize_um);

        % Preserve synthetic cell interiors for direct map validation. No
        % nucleus is programmed by this generator; these are not AI masks.
        maskDir = fullfile(config.outputRoot, 'GroundTruth', 'Masks');
        if ~isfolder(maskDir); mkdir(maskDir); end
        if cellField.numCells > intmax('uint16')
            error('generateSyntheticDataset:TooManyCells', 'Synthetic mask exceeds uint16 labels.');
        end
        maskRelativePath = fullfile('GroundTruth', 'Masks', [label, '_cell_labels.tiff']);
        imwrite(uint16(cellField.labeledMask), fullfile(config.outputRoot, maskRelativePath));

        samples(end + 1) = struct( ...                                    %#ok<AGROW>
            'label', label, 'condition', conditions(c).kind, ...
            'numCells', cellField.numCells, ...
            'cellMaskRelativePath', maskRelativePath, ...
            'nadhCellTruth', nadhTruth, 'fadCellTruth', fadTruth);
    end
end

summary = struct();
summary.branch = config.branch;
summary.outputRoot = config.outputRoot;
summary.config = config;
summary.samples = samples;

writeDatasetDocumentation(config.outputRoot, config, samples);

end

%% ------------------------------------------------------------------------
function tokenPlan = buildTokenPlan(config)
% Maps internal field names (simulateChannelParameters' output struct) to
% the exact filename token FLIM_Pipeline's getTokenList.m/
% getFlimTokenMap.m expect, plus a cosmetic ImageDescription tag. Fields
% are included/excluded per branch and config.includeExtraAcquisitionTokens
% - see GETSYNTHETICCONFIG.m's header for the exact inclusion rule.

required = { ...
    'events',   'Events',      'Events[Cnts]'; ...
    'iSum',     'I_Sum',       'I_Sum[a.u.]'; ...
    'aRel0',    'A_rel(0)',    'A_rel(0)[]'; ...
    'aRel1',    'A_rel(1)',    'A_rel(1)[]'; ...
    'tauAvAmp', 'tau_Av_Amp',  'tau_Av_Amp[ns]'};

lowResExtra = { ...
    'tau1',     'Tau[1]',      'Tau[1][ns]'; ...
    'tau2',     'Tau[2]',      'Tau[2][ns]'; ...
    'tauAvInt', 'tau_Av_Int',  'tau_Av_Int[ns]'; ...
    'xi2',      'Xi^2',        'Xi^2[]'};

fillerTokens = { ...
    'aAbs1',       'A[1]',               'A[1][a.u.]'; ...
    'aAbs2',       'A[2]',               'A[2][a.u.]'; ...
    'aSum',        'A_Sum',              'A_Sum[a.u.]'; ...
    'avgLifetime', 'Average life time',  'Average life time[ns]'; ...
    'bkgrDec',     'Bkgr_Dec',           'Bkgr_Dec[Cnts]'; ...
    'bkgrIrf',     'Bkgr_IRF',           'Bkgr_IRF[Cnts]'; ...
    'intensity1',  'Intensity 1',        'Intensity 1[Cnts]'; ...
    'intensity2',  'Intensity 2',        'Intensity 2[Cnts]'; ...
    'shiftIrf',    'Shift_IRF',          'Shift_IRF[ns]'};

tokenPlan = required;
if strcmp(config.branch, 'lowres') || config.includeExtraAcquisitionTokens
    tokenPlan = [tokenPlan; lowResExtra];
end
if config.includeExtraAcquisitionTokens
    tokenPlan = [tokenPlan; fillerTokens];
end

end

%% ------------------------------------------------------------------------
function writeChannelTokens(sampleDir, label, channelData, tokenPlan, pixelSize_um)
for i = 1:size(tokenPlan, 1)
    fieldName = tokenPlan{i, 1};
    fileToken = tokenPlan{i, 2};
    description = tokenPlan{i, 3};
    filePath = fullfile(sampleDir, sprintf('%s_%s.tiff', label, fileToken));
    writeFlimParameterTiff(filePath, channelData.(fieldName), pixelSize_um, description);
end
end

%% ------------------------------------------------------------------------
function outlierAssignment = assignOutlierCells(numCells, qcOutlierConfig, rngStream)
% Disjoint sets of 1-indexed cell labels drawn without replacement (via a
% stream-seeded sort-of-random-keys shuffle, since randperm has no
% stream-argument form), sized by the configured fractions of numCells.

sortKeys = rand(rngStream, 1, numCells);
[~, shuffled] = sort(sortKeys);

nFail = round(qcOutlierConfig.xi2FailFraction * numCells);
nWarn = round(qcOutlierConfig.xi2WarnFraction * numCells);
nLowPhoton = round(qcOutlierConfig.lowPhotonFraction * numCells);

idx = 1;
xi2FailCells = shuffled(idx:idx + nFail - 1); idx = idx + nFail;
xi2WarnCells = shuffled(idx:idx + nWarn - 1); idx = idx + nWarn;
lowPhotonCells = shuffled(idx:min(idx + nLowPhoton - 1, numCells));

outlierAssignment = struct( ...
    'xi2FailCells', xi2FailCells, ...
    'xi2WarnCells', xi2WarnCells, ...
    'lowPhotonCells', lowPhotonCells);
end
