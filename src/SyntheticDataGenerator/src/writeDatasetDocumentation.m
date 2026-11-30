function writeDatasetDocumentation(runOutputDir, config, samples)
%WRITEDATASETDOCUMENTATION Write ground-truth manifest + human-readable
%documentation for one generated synthetic dataset run.
%
%   WRITEDATASETDOCUMENTATION(RUNOUTPUTDIR, CONFIG, SAMPLES) writes, under
%   RUNOUTPUTDIR:
%       GroundTruth/ground_truth.mat  - config + full per-sample/per-cell
%                                       ground truth (CONFIG, SAMPLES
%                                       as-is).
%       GroundTruth/ground_truth.json - the same, JSON-encoded, for
%                                       reading from any language/script
%                                       without MATLAB.
%       DOCUMENTATION.md              - a human-readable summary: what
%                                       was generated, the designed
%                                       Control-vs-Treated effect and
%                                       what it should look like once
%                                       run through FLIM_Pipeline, the
%                                       injected QC-outlier design and
%                                       expected flag counts, known
%                                       limitations, and how to point
%                                       run_flim_analysis.m at this
%                                       dataset.
%
%   This is called automatically by GENERATESYNTHETICDATASET.m at the end
%   of generation - it is not normally called directly.
%
%   INPUTS
%       runOutputDir - path to the run folder (RawData/ is its sibling).
%       config       - struct from GETSYNTHETICCONFIG (as used for this run).
%       samples      - struct array from GENERATESYNTHETICDATASET.m:
%                     label, condition, numCells, nadhCellTruth,
%                     fadCellTruth.
%
%   See also GENERATESYNTHETICDATASET, GETSYNTHETICCONFIG.

groundTruthDir = fullfile(runOutputDir, 'GroundTruth');
if ~isfolder(groundTruthDir)
    mkdir(groundTruthDir);
end

save(fullfile(groundTruthDir, 'ground_truth.mat'), 'config', 'samples');

jsonPayload = struct('config', config, 'samples', samples);
jsonText = jsonencode(jsonPayload, 'PrettyPrint', true);
fid = fopen(fullfile(groundTruthDir, 'ground_truth.json'), 'w');
fwrite(fid, jsonText, 'char');
fclose(fid);

writeMarkdownDoc(runOutputDir, config, samples);

end

%% ------------------------------------------------------------------------
function writeMarkdownDoc(runOutputDir, config, samples)

conditions = unique({samples.condition}, 'stable');
[~, runName] = fileparts(runOutputDir);

lines = {};
lines{end+1} = sprintf('# Synthetic FLIM dataset - %s (%s)', config.branch, runName); %#ok<AGROW>
lines{end+1} = '';
lines{end+1} = sprintf('Generated %s by SyntheticDataGenerator (`generate_synthetic_datasets.m`).', datestr(now, 'yyyy-mm-dd HH:MM:SS')); %#ok<TNOW1,DATST>
lines{end+1} = ...
    ['This dataset is entirely synthetic, for validating FLIM_Pipeline ' ...
     'end-to-end against a KNOWN ground truth - it does not represent ' ...
     'real biological data. Every parameter used to generate it is ' ...
     'recorded below and in `GroundTruth/ground_truth.json`.'];
lines{end+1} = '';

lines{end+1} = '## Generation parameters';
lines{end+1} = '';
lines{end+1} = sprintf('- Resolution branch: `%s`', config.branch);
lines{end+1} = sprintf('- Physical pixel size: %.4f um/px', config.pixelSize_um);
lines{end+1} = sprintf('- Image size: %d x %d px (%.1f x %.1f um field of view)', ...
    config.imageSize_px(1), config.imageSize_px(2), ...
    config.imageSize_px(1) * config.pixelSize_um, config.imageSize_px(2) * config.pixelSize_um);
lines{end+1} = sprintf('- Cells per image: %d-%d (diameter %.0f-%.0f um)', ...
    config.numCellsRange(1), config.numCellsRange(2), ...
    config.cellDiameterRange_um(1), config.cellDiameterRange_um(2));
lines{end+1} = sprintf('- Conditions: %s', strjoin(conditions, ', '));
lines{end+1} = sprintf('- Replicates per condition: %d', config.numReplicatesPerCondition);
lines{end+1} = sprintf('- Sample naming: `%s_<Condition><NN>` (e.g. `%s_%s01`)', ...
    config.labelPrefix, config.labelPrefix, conditions{1});
lines{end+1} = sprintf('- Random seed: %d (same config + seed reproduces identical output)', config.randomSeed);
lines{end+1} = sprintf('- Extra (non-consumed) acquisition tokens included: %s', ...
    tf2str(config.includeExtraAcquisitionTokens));
lines{end+1} = '';

lines{end+1} = '## Designed Control-vs-Treated effect';
lines{end+1} = '';
lines{end+1} = ...
    ['Arbitrary, FIXED validation values - not a biological claim. Chosen ' ...
     'so a correctly-working pipeline run should recover a measurable, ' ...
     'documented difference between groups:'];
lines{end+1} = '';
lines{end+1} = sprintf(['- ORR (`NADH_iSum/FAD_iSum`) target: Control ~%.2f, ' ...
    'Treated ~%.2f (shift +%.2f).'], config.effect.baselineOrr, ...
    config.effect.baselineOrr + config.effect.orrShift, config.effect.orrShift);
lines{end+1} = sprintf(['- NADH free-amplitude fraction shift (moves `NADH_MetInd = ' ...
    'NADH_aRel0/NADH_aRel1`): %+.2f for Treated vs Control.'], config.effect.nadhFreeFractionShift);
lines{end+1} = sprintf(['- FAD free-amplitude fraction shift (moves the analogous FAD ratio): ' ...
    '%+.2f for Treated vs Control.'], config.effect.fadFreeFractionShift);
lines{end+1} = ...
    ['These are per-pixel/per-cell TARGETS with added noise, then reduced ' ...
     'to per-cell means by segmentation - a correct pipeline run should ' ...
     'recover group-level differences CLOSE to these targets, not exact ' ...
     'to the decimal. Check `MainTable` group means and high-resolution ' ...
     'shared ORR maps over the programmed cell interiors, ' ...
     'the statistics workstream''s group-comparison output, and (if ' ...
     'enabled) clustering/classification group separation.'];
lines{end+1} = '';

lines{end+1} = '## Injected QC-flaggable outliers';
lines{end+1} = '';
lines{end+1} = sprintf(['FLIM_Pipeline''s QC workstream (default thresholds: Xi^2 warn ' ...
    '>= 1.3, fail >= 3.0; min photon count 100) should flag close to these ' ...
    'fractions of cells per sample: %.0f%% Xi^2-fail, %.0f%% Xi^2-warn, ' ...
    '%.0f%% below the photon-count floor.'], ...
    100 * config.qcOutlier.xi2FailFraction, 100 * config.qcOutlier.xi2WarnFraction, ...
    100 * config.qcOutlier.lowPhotonFraction);
lines{end+1} = 'Exact per-sample counts are in `GroundTruth/ground_truth.json` (`nadhCellTruth.xi2Band`/`eventBase` per cell).';
lines{end+1} = 'Programmed cell-label masks are saved under `GroundTruth/Masks/`; the generator does not simulate nuclei.';
lines{end+1} = '';

lines{end+1} = '## Known limitations';
lines{end+1} = '';
lines{end+1} = ['- Synthetic "cells" are simple non-overlapping ellipses with per-cell ' ...
    'mean photon count/lifetime/amplitude values plus pixel noise - not a model of real cell ' ...
    'morphology or texture. They are designed to segment cleanly via Otsu ' ...
    'thresholding on the Events image (the classical fallback FLIM_Pipeline ' ...
    'uses automatically when Cellpose/U-Net are unavailable), not to visually ' ...
    'resemble a real fluorescence image.'];
if strcmp(config.branch, 'highres')
    lines{end+1} = ['- High-res mitochondrial-network and zonal (perinuclear/peripheral) ' ...
        'metrics require the U-Net nucleus/mito segmentation model (out of scope for ' ...
        'this generator). Running the classical fallback against this dataset will ' ...
        'correctly NaN-flag those metrics rather than compute them - this is expected, ' ...
        'not a bug in either the pipeline or this generator.'];
end
lines{end+1} = ['- The 9 filler tokens (A[1], A[2], A_Sum, "Average life time", Bkgr_Dec, ' ...
    'Bkgr_IRF, Intensity 1, Intensity 2, Shift_IRF), if included, exist only for folder-structure ' ...
    'realism (real acquisition folders contain them regardless of branch); FLIM_Pipeline never ' ...
    'reads them, and several are unmodeled placeholder noise, not simulated instrument behavior.'];
lines{end+1} = '';

lines{end+1} = '## Running the pipeline against this dataset';
lines{end+1} = '';
lines{end+1} = '```matlab';
lines{end+1} = sprintf('datasetRoot = ''%s'';', fullfile(runOutputDir, 'RawData'));
lines{end+1} = 'config = getDefaultConfig();  % FLIM_Pipeline''s own config';
lines{end+1} = 'config.qc.enabled = true;             % to check the injected outlier counts above';
lines{end+1} = 'run_flim_analysis';
lines{end+1} = '```';
lines{end+1} = '';

lines{end+1} = '## Samples';
lines{end+1} = '';
lines{end+1} = '| Label | Condition | Cells | Xi2-fail | Xi2-warn | Low-photon |';
lines{end+1} = '|---|---|---|---|---|---|';
for i = 1:numel(samples)
    s = samples(i);
    nFail = sum(strcmp(s.nadhCellTruth.xi2Band, 'fail'));
    nWarn = sum(strcmp(s.nadhCellTruth.xi2Band, 'warn'));
    nLow = sum(s.nadhCellTruth.eventBase < 100);
    lines{end+1} = sprintf('| %s | %s | %d | %d | %d | %d |', ...
        s.label, s.condition, s.numCells, nFail, nWarn, nLow); %#ok<AGROW>
end
lines{end+1} = '';
lines{end+1} = 'Full per-cell ground truth: `GroundTruth/ground_truth.json` / `ground_truth.mat`.';

fid = fopen(fullfile(runOutputDir, 'DOCUMENTATION.md'), 'w');
fprintf(fid, '%s\n', lines{:});
fclose(fid);

end

function s = tf2str(tf)
if tf
    s = 'yes';
else
    s = 'no';
end
end
