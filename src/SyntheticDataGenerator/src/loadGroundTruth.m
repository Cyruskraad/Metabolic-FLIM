function [config, samples, labelToCondition] = loadGroundTruth(runOutputDir)
%LOADGROUNDTRUTH Load a generated run's ground-truth manifest.
%
%   [CONFIG, SAMPLES, LABELTOCONDITION] = LOADGROUNDTRUTH(RUNOUTPUTDIR)
%   loads RUNOUTPUTDIR/GroundTruth/ground_truth.mat (written by
%   WRITEDATASETDOCUMENTATION.m during generation) and returns the
%   generation CONFIG, the per-sample SAMPLES struct array (see
%   GENERATESYNTHETICDATASET.m), and a convenience containers.Map from
%   sample label to condition ('Control'|'Treated') - used by
%   EVALUATEPIPELINEOUTPUT.m to split pipeline output rows/cells by
%   condition using the ACTUAL generation ground truth, rather than
%   re-deriving group membership from label text the way
%   FLIM_Pipeline's own groupSamplesByCondition.m does (a separate,
%   independent cross-check).
%
%   INPUT
%       runOutputDir - path to a run folder (the same one passed as
%                     config.outputRoot to GENERATESYNTHETICDATASET.m).
%
%   See also GENERATESYNTHETICDATASET, EVALUATEPIPELINEOUTPUT.

groundTruthFile = fullfile(runOutputDir, 'GroundTruth', 'ground_truth.mat');
if ~isfile(groundTruthFile)
    error('loadGroundTruth:NotFound', ...
        'No ground_truth.mat found at:\n  %s\nIs this a SyntheticDataGenerator run folder?', ...
        groundTruthFile);
end

loaded = load(groundTruthFile, 'config', 'samples');
config = loaded.config;
samples = loaded.samples;

labelToCondition = containers.Map({samples.label}, {samples.condition});

end
