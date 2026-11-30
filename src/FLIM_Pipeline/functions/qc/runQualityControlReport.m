function summary = runQualityControlReport(dataTable, tableKind, config, outputRoot, precomputedSummary)
%RUNQUALITYCONTROLREPORT Orchestrator: compute and save the fit-quality/
%photon-count QC report - Workstream 1 of the QC/consensus-guidelines-
%compliance feature.
%
%   SUMMARY = RUNQUALITYCONTROLREPORT(DATATABLE, TABLEKIND, CONFIG, OUTPUTROOT)
%
%   Calls COMPUTEFITQUALITYSUMMARY.m, then saves QCReport.mat (full
%   summary struct, via SAVERESULTS.m) and QCReport.xlsx (the two
%   per-sample summary tables, via EXPORTTABLES.m) into OUTPUTROOT.
%   Returns the summary struct too, so a caller (e.g. RUN_FLIM_ANALYSIS.m)
%   can pass it straight into GENERATEMETHODSCOMPLIANCESUMMARY.m without
%   recomputing or re-reading it from disk.
%
%   Gated entirely behind config.qc.enabled (default false) by the
%   caller - this function itself does not check that flag, so it can
%   also be called directly/standalone, matching
%   RUNCELLPHENOTYPECLUSTERING.m's own convention.
%
%   INPUTS
%       dataTable  - 'lowres': mainTable. 'highres': cellNetworkTable.
%       tableKind  - 'lowres' | 'highres'.
%       config     - full pipeline config struct (config.qc.*).
%       outputRoot - folder to save artifacts into (created if missing).
%
%   OUTPUT
%       summary - the COMPUTEFITQUALITYSUMMARY.m result struct.
%
%   See also COMPUTEFITQUALITYSUMMARY, GETDEFAULTCONFIG.

if nargin < 5 || isempty(precomputedSummary)
    summary = computeFitQualitySummary(dataTable, tableKind, config);
else
    summary = precomputedSummary;
end

if ~isfolder(outputRoot)
    mkdir(outputRoot);
end

saveResults(outputRoot, 'QCReport.mat', struct('qcSummary', summary));

sheets = struct();
if summary.xi2DataAvailable
    sheets.FitQuality = summary.perSampleXi2Table;
else
    sheets.FitQuality = table("Xi^2 data not available for this run.", 'VariableNames', {'Note'});
end
if summary.photonDataAvailable
    sheets.PhotonCounts = summary.perSamplePhotonTable;
else
    sheets.PhotonCounts = table("Photon-count data not available for this run.", 'VariableNames', {'Note'});
end
exportTables(outputRoot, 'QCReport.xlsx', sheets);

end
