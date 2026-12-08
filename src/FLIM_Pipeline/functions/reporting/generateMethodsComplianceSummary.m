function lines = generateMethodsComplianceSummary(config, mode, qcSummary)
%GENERATEMETHODSCOMPLIANCESUMMARY Auto-generate a manuscript-methods-ready
%Markdown summary of this run's redox-ratio convention and fit-quality/
%photon-count QC results - Workstream 1 of the QC/consensus-guidelines-
%compliance feature.
%
%   LINES = GENERATEMETHODSCOMPLIANCESUMMARY(CONFIG, MODE, QCSUMMARY)
%
%   Targets the Nov-2025 JBO consensus guidelines' ("Consensus guidelines
%   for cellular label-free optical metabolic imaging", Georgakoudi et al.,
%   J. Biomed. Opt. 30(S2):S23901) requirement to explicitly declare which
%   ORR convention is used, and to report fit-quality/photon-count QC
%   results - by generating the actual text from this run's real config
%   and real QC numbers, not hand-authored/copy-pasted prose that can
%   silently drift out of sync with what the code actually does.
%
%   Pure function, no file I/O - see WRITEMETHODSCOMPLIANCEREPORT.m for
%   the orchestrator that writes this to disk.
%
%   INPUTS
%       config    - full pipeline config struct. Uses config.qc.* (all
%                   fields) and config.grouping.* (for context).
%       mode      - 'lowres' | 'highres' - which branch this run processed.
%       qcSummary - COMPUTEFITQUALITYSUMMARY.m's result struct.
%
%   OUTPUT
%       lines - 1xN cellstr, one Markdown line per entry. Caller decides
%               how to persist it (WRITEMETHODSCOMPLIANCEREPORT.m writes
%               it as MethodsComplianceSummary.md).
%
%   See also WRITEMETHODSCOMPLIANCEREPORT, COMPUTEFITQUALITYSUMMARY,
%   RUNQUALITYCONTROLREPORT, GETDEFAULTCONFIG.

qc = config.qc;
lines = {};

lines{end+1} = '# Methods & QC compliance summary (auto-generated)';
lines{end+1} = '';
lines{end+1} = sprintf('Resolution branch: **%s**.', mode);
lines{end+1} = '';
lines{end+1} = '## Optical redox ratio (ORR) convention';
lines{end+1} = sprintf(['This pipeline computes the optical redox ratio as **%s** ' ...
    '(the implemented NAD(P)H-to-flavin fitted-intensity ratio). Unsupported ' ...
    'zero or nonfinite denominators are recorded as missing values rather than ' ...
    'epsilon-inflated biological measurements.'], qc.declaredOrrConvention);
lines{end+1} = '';
lines{end+1} = '## Fit-quality (Xi^2) quality control';
if qcSummary.xi2DataAvailable
    lines{end+1} = sprintf(['Of %d cell(s) inspected, %d (%.1f%%) had a median pixel Xi^2 in ' ...
        '[%.2f, %.2f) (flagged for review) and %d (%.1f%%) had a median pixel Xi^2 >= %.2f ' ...
        '(flagged as an unreliable fit).'], ...
        qcSummary.nCellsTotal, qcSummary.nCellsFlaggedWarn, ...
        100 * qcSummary.nCellsFlaggedWarn / max(qcSummary.nCellsTotal, 1), ...
        qc.xi2WarnThreshold, qc.xi2FailThreshold, ...
        qcSummary.nCellsFlaggedFail, 100 * qcSummary.nCellsFlaggedFail / max(qcSummary.nCellsTotal, 1), ...
        qc.xi2FailThreshold);
else
    lines{end+1} = 'Xi^2 fit-quality data was not available for this run.';
end
if isfield(qcSummary, 'nCellsXi2Assessed')
    lines{end+1} = sprintf('Xi^2 QC coverage: %d/%d cell(s) had finite values in both channels.', ...
        qcSummary.nCellsXi2Assessed, qcSummary.nCellsTotal);
end
if isfield(qcSummary, 'exclusionApplied') && qcSummary.exclusionApplied
    lines{end+1} = sprintf(['QC exclusion was applied before grouped point estimates and ' ...
        'inferential statistics; %d cell(s) were excluded.'], qcSummary.nCellsExcluded);
else
    lines{end+1} = ['QC flags were NOT excluded from grouped point estimates or inferential ' ...
        'statistics for this run.'];
end
lines{end+1} = '';
lines{end+1} = '## Photon-count / SNR quality control';
if qcSummary.photonDataAvailable
    lines{end+1} = sprintf(['Of %d cell(s) inspected, %d (%.1f%%) had mean Events intensity ' ...
        'per cell pixel below the configured minimum of %d in at least one channel.'], ...
        qcSummary.nCellsTotal, qcSummary.nCellsBelowMinPhoton, ...
        100 * qcSummary.nCellsBelowMinPhoton / max(qcSummary.nCellsTotal, 1), qc.minPhotonCount);
else
    lines{end+1} = 'Photon-count data was not available for this run.';
end
if isfield(qcSummary, 'nCellsPhotonAssessed')
    lines{end+1} = sprintf('Events QC coverage: %d/%d cell(s) had finite values in both channels.', ...
        qcSummary.nCellsPhotonAssessed, qcSummary.nCellsTotal);
end

end
