%EVALUATE_SYNTHETIC_RUN Quantitatively test whether a FLIM_Pipeline run
%recovered a synthetic dataset's known ground truth.
%
%   Set RUNOUTPUTDIR (required) to a SyntheticDataGenerator run folder
%   (the same path you passed as config.outputRoot when generating - see
%   GENERATE_SYNTHETIC_DATASETS.m) and run this script. It:
%       1. Loads that run's ground truth (GroundTruth/ground_truth.mat).
%       2. Loads FLIM_Pipeline's real output from PIPELINEOUTPUTDIR
%          (default: RUNOUTPUTDIR/PipelineOutput).
%       3. Computes quantitative checks (designed vs recovered effect,
%          QC-outlier recovery, segmentation yield) - see
%          EVALUATEPIPELINEOUTPUT.m for the full list.
%       4. Writes EVALUATIONDIR/EVALUATION_REPORT.md +
%          evaluation_results.json (default EVALUATIONDIR:
%          RUNOUTPUTDIR/Evaluation).
%
%   USAGE
%       runOutputDir = '/path/to/Synthetic_FLIM/LowRes/run_.../';
%       evaluate_synthetic_run
%
%   This assumes you have ALREADY run FLIM_Pipeline's run_flim_analysis.m
%   against RUNOUTPUTDIR/RawData and saved its output to
%   PIPELINEOUTPUTDIR - this script only evaluates, it does not run the
%   pipeline itself.
%
%   See also EVALUATEPIPELINEOUTPUT, WRITEEVALUATIONREPORT,
%   GENERATE_SYNTHETIC_DATASETS.

thisFile = mfilename('fullpath');
toolDir = fileparts(thisFile);
addpath(genpath(fullfile(toolDir, 'src')));

if ~exist('runOutputDir', 'var') || isempty(runOutputDir)
    error('evaluate_synthetic_run:NoRunOutputDir', ...
        ['Set runOutputDir to a SyntheticDataGenerator run folder before running ' ...
         'this script, e.g.:\n  runOutputDir = ''/path/to/Synthetic_FLIM/LowRes/run_...'';']);
end
if ~exist('pipelineOutputDir', 'var') || isempty(pipelineOutputDir)
    pipelineOutputDir = fullfile(runOutputDir, 'PipelineOutput');
end
if ~exist('evaluationDir', 'var') || isempty(evaluationDir)
    evaluationDir = fullfile(runOutputDir, 'Evaluation');
end

fprintf('Evaluating pipeline output in %s\nagainst ground truth in %s ...\n', ...
    pipelineOutputDir, fullfile(runOutputDir, 'GroundTruth'));

evalReport = evaluatePipelineOutput(runOutputDir, pipelineOutputDir);
writeEvaluationReport(evalReport, evaluationDir);

fprintf('\n--- Evaluation summary (%s) ---\n', evalReport.branch);
for i = 1:numel(evalReport.checks)
    c = evalReport.checks(i);
    fprintf('  [%s] %s - %s\n', c.verdict, c.name, c.notes);
end
fprintf('\nOverall verdict: %s\n', evalReport.overallVerdict);
fprintf('Report written to: %s\n', evaluationDir);
