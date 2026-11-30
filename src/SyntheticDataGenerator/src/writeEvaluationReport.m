function writeEvaluationReport(evalReport, evaluationDir)
%WRITEEVALUATIONREPORT Write a human-readable + machine-readable
%evaluation report from EVALUATEPIPELINEOUTPUT.m's output.
%
%   WRITEEVALUATIONREPORT(EVALREPORT, EVALUATIONDIR) writes, under
%   EVALUATIONDIR:
%       EVALUATION_REPORT.md   - a markdown table of every check (target,
%                                observed, p-value, Cohen's d, verdict,
%                                notes) plus an overall verdict, meant to
%                                be read by a person deciding whether a
%                                FLIM_Pipeline run behaved as expected.
%       evaluation_results.json - the same data, JSON-encoded, for
%                                scripted consumption (e.g. a CI check
%                                that fails the build on overallVerdict
%                                == "FAIL").
%
%   INPUTS
%       evalReport    - struct from EVALUATEPIPELINEOUTPUT.m.
%       evaluationDir - destination folder (created if missing).
%
%   See also EVALUATEPIPELINEOUTPUT, EVALUATE_SYNTHETIC_RUN.

if ~isfolder(evaluationDir)
    mkdir(evaluationDir);
end

jsonText = jsonencode(evalReport, 'PrettyPrint', true);
fid = fopen(fullfile(evaluationDir, 'evaluation_results.json'), 'w');
fwrite(fid, jsonText, 'char');
fclose(fid);

lines = {};
lines{end+1} = sprintf('# FLIM_Pipeline evaluation - %s branch', evalReport.branch); %#ok<AGROW>
lines{end+1} = '';
lines{end+1} = sprintf('**Overall verdict: %s**', evalReport.overallVerdict);
lines{end+1} = '';
lines{end+1} = sprintf('- Synthetic dataset: `%s`', evalReport.runOutputDir);
lines{end+1} = sprintf('- Pipeline output:   `%s`', evalReport.pipelineOutputDir);
lines{end+1} = '';
lines{end+1} = ['Compares FLIM_Pipeline''s actual output against the KNOWN ground truth ' ...
    'this dataset was generated with (see `GroundTruth/ground_truth.json` and ' ...
    '`DOCUMENTATION.md` in the run folder). "Target" is computed directly from the ' ...
    'generation config (not re-guessed); "Observed" is the pipeline''s actual output. ' ...
    'Effect checks use a two-sample Welch t-test (p < 0.05) and Cohen''s d for ' ...
    'statistical rigor, not just a raw difference in means.'];
lines{end+1} = '';

lines{end+1} = '## Checks';
lines{end+1} = '';
lines{end+1} = '| Check | Category | Target (shift) | Observed (shift) | n (Ctrl/Treat) | p-value | Cohen''s d | Verdict | Notes |';
lines{end+1} = '|---|---|---|---|---|---|---|---|---|';

checks = evalReport.checks;
for i = 1:numel(checks)
    c = checks(i);
    targetStr = formatShift(c.target);
    observedStr = formatShift(c.observed);
    nStr = formatN(c.nControl, c.nTreated);
    pStr = formatScalar(c.pValue, '%.4g');
    dStr = formatScalar(c.cohensD, '%.3f');
    lines{end+1} = sprintf('| %s | %s | %s | %s | %s | %s | %s | %s | %s |', ...
        c.name, c.category, targetStr, observedStr, nStr, pStr, dStr, c.verdict, c.notes); %#ok<AGROW>
end
lines{end+1} = '';

nFail = sum(strcmp({checks.verdict}, 'FAIL'));
nWarn = sum(strcmp({checks.verdict}, 'WARN'));
nPass = sum(strcmp({checks.verdict}, 'PASS'));
nSkip = sum(strcmp({checks.verdict}, 'SKIP'));
lines{end+1} = sprintf('%d PASS, %d WARN, %d FAIL, %d SKIP (of %d checks).', ...
    nPass, nWarn, nFail, nSkip, numel(checks));
lines{end+1} = '';

lines{end+1} = '## How to interpret';
lines{end+1} = '';
lines{end+1} = ['- **PASS**: statistically significant (p<0.05) effect in the designed ' ...
    'direction, or an identity/informational check that held.'];
lines{end+1} = ['- **WARN**: right direction but not significant, a QC-outlier fraction off ' ...
    'by more than 3x from its design target, or unusually low segmentation yield - worth a ' ...
    'look, not necessarily a bug (segmentation stochasticity and small per-cell-type ' ...
    'sample sizes can both produce this honestly).'];
lines{end+1} = ['- **FAIL**: significant effect in the WRONG direction, an identity check ' ...
    'that should always hold but didn''t, or a QC-outlier fraction off by more than 6x/20x - ' ...
    'this is the signal that something is actually broken and should be investigated before ' ...
    'trusting this pipeline run.'];
lines{end+1} = ['- **SKIP**: not enough data to run the check (e.g. fewer than 2 cells in a ' ...
    'group).'];

fid = fopen(fullfile(evaluationDir, 'EVALUATION_REPORT.md'), 'w');
fprintf(fid, '%s\n', lines{:});
fclose(fid);

end

function s = formatShift(targetOrObserved)
if isnan(targetOrObserved.control) && isnan(targetOrObserved.treated)
    s = formatScalar(targetOrObserved.shift, '%.4g');
else
    s = sprintf('%.4g -> %.4g (%+.4g)', targetOrObserved.control, targetOrObserved.treated, targetOrObserved.shift);
end
end

function s = formatN(nControl, nTreated)
if isnan(nControl)
    s = 'n/a';
else
    s = sprintf('%d/%d', nControl, nTreated);
end
end

function s = formatScalar(v, fmt)
if isnan(v)
    s = 'n/a';
else
    s = sprintf(fmt, v);
end
end
