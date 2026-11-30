function writeMethodsComplianceReport(config, mode, qcSummary, outputRoot)
%WRITEMETHODSCOMPLIANCEREPORT Orchestrator: generate and save
%MethodsComplianceSummary.md - Workstream 1 of the QC/consensus-
%guidelines-compliance feature.
%
%   WRITEMETHODSCOMPLIANCEREPORT(CONFIG, MODE, QCSUMMARY, OUTPUTROOT)
%
%   Calls GENERATEMETHODSCOMPLIANCESUMMARY.m and writes its returned lines
%   as OUTPUTROOT/MethodsComplianceSummary.md.
%
%   See also GENERATEMETHODSCOMPLIANCESUMMARY, RUNQUALITYCONTROLREPORT.

lines = generateMethodsComplianceSummary(config, mode, qcSummary);

if ~isfolder(outputRoot)
    mkdir(outputRoot);
end

fid = fopen(fullfile(outputRoot, 'MethodsComplianceSummary.md'), 'w');
if fid == -1
    error('writeMethodsComplianceReport:CannotOpenFile', ...
        'Could not open MethodsComplianceSummary.md for writing in:\n  %s', outputRoot);
end
cleanupObj = onCleanup(@() fclose(fid));
for i = 1:numel(lines)
    fprintf(fid, '%s\n', lines{i});
end

end
