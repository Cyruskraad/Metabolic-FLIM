function overallVerdict = determineSyntheticEvaluationVerdict(checks)
%DETERMINESYNTHETICEVALUATIONVERDICT Aggregate checks without hiding skips.
%   PASS requires at least one check and every check to be PASS. SKIP is
%   surfaced as WARN because an unevaluable endpoint is not validation
%   evidence. FAIL takes precedence over WARN/SKIP.

if ~isstruct(checks) || isempty(checks) || ~isfield(checks, 'verdict')
    error('determineSyntheticEvaluationVerdict:InvalidChecks', ...
        'checks must be a nonempty struct array with a verdict field.');
end
verdicts = upper(string({checks.verdict}));
allowed = ["PASS", "WARN", "FAIL", "SKIP"];
if any(ismissing(verdicts)) || any(~ismember(verdicts, allowed))
    error('determineSyntheticEvaluationVerdict:InvalidVerdict', ...
        'Every check verdict must be PASS, WARN, FAIL, or SKIP.');
end

if any(verdicts == "FAIL")
    overallVerdict = 'FAIL';
elseif any(verdicts == "WARN") || any(verdicts == "SKIP")
    overallVerdict = 'WARN';
else
    overallVerdict = 'PASS';
end
end
