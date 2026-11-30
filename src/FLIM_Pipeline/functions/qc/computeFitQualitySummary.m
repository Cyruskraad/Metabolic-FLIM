function summary = computeFitQualitySummary(dataTable, tableKind, config)
%COMPUTEFITQUALITYSUMMARY Per-cell/per-sample fit-quality (Xi^2) and
%photon-count (Events) QC summary - Workstream 1 of the QC/consensus-
%guidelines-compliance feature.
%
%   SUMMARY = COMPUTEFITQUALITYSUMMARY(DATATABLE, TABLEKIND, CONFIG)
%
%   Targets the Nov-2025 JBO consensus guidelines' ("Consensus guidelines
%   for cellular label-free optical metabolic imaging", Georgakoudi et al.,
%   J. Biomed. Opt. 30(S2):S23901) fit-quality (chi-square) and
%   photon-count/SNR reporting requirements. Pure function - no file I/O;
%   see RUNQUALITYCONTROLREPORT.m for the orchestrator that writes this to
%   disk.
%
%   INPUTS
%       dataTable - 'lowres': mainTable (one row per SAMPLE). NADH_X2/
%                   FAD_X2 are ALWAYS present there - COMPUTELOWRESMETRICS.m
%                   computes them unconditionally, regardless of
%                   config.qc.enabled. NADH_Events_mean/FAD_Events_mean are
%                   present only if this table was produced with
%                   config.qc.enabled=true (see PROCESSLOWRESSAMPLE.m).
%                   'highres': cellNetworkTable (one row per CELL already).
%                   NADH_X2/FAD_X2/NADH_Events_mean/FAD_Events_mean are
%                   present only if this table was produced with
%                   config.qc.enabled=true AND the real dataset actually
%                   had Xi^2 files available (see PROCESSHIGHRESSAMPLE.m,
%                   LOADOPTIONALHIGHRESFITQUALITYTOKENS.m).
%       tableKind - 'lowres' | 'highres'.
%       config    - full pipeline config struct. Uses
%                   config.qc.xi2WarnThreshold/.xi2FailThreshold/.minPhotonCount.
%
%   OUTPUT (SUMMARY struct)
%       xi2DataAvailable     - true iff NADH_X2/FAD_X2 columns are present.
%       photonDataAvailable  - true iff NADH_Events_mean/FAD_Events_mean
%                              columns are present.
%       nCellsTotal          - total cell count inspected.
%       nCellsFlaggedWarn    - cells with either finite channel in
%                              [xi2WarnThreshold, xi2FailThreshold), and
%                              neither channel failing - only
%                              meaningful if xi2DataAvailable.
%       nCellsFlaggedFail    - cells with either channel >=
%                              xi2FailThreshold - only meaningful if
%                              xi2DataAvailable.
%       nCellsBelowMinPhoton - cells with either channel's mean Events
%                              intensity/pixel < minPhotonCount - only
%                              meaningful if photonDataAvailable.
%       flagVector           - logical, nCellsTotal x 1; true iff a cell
%                              fails xi2FailThreshold OR falls below
%                              minPhotonCount (whichever data is
%                              available; all-false if neither is).
%       perSampleXi2Table    - table, one row per sample (RowNames =
%                              ImageLabel): MeanXi2_NADH, MeanXi2_FAD,
%                              PctCellsWarn, PctCellsFail. Empty (0 rows)
%                              if xi2DataAvailable is false.
%       perSamplePhotonTable - table, one row per sample: MeanEvents_NADH,
%                              MeanEvents_FAD, PctCellsBelowMinPhoton.
%                              Empty if photonDataAvailable is false.
%
%   See also RUNQUALITYCONTROLREPORT, GENERATEMETHODSCOMPLIANCESUMMARY,
%   LOADOPTIONALHIGHRESFITQUALITYTOKENS, GETDEFAULTCONFIG.

qc = config.qc;

switch tableKind
    case 'lowres'
        cellTable = flattenQcColumnsLowRes(dataTable);
    case 'highres'
        cellTable = dataTable;
    otherwise
        error('computeFitQualitySummary:InvalidTableKind', ...
            'tableKind must be ''lowres'' or ''highres'' (got "%s").', char(tableKind));
end

xi2DataAvailable = all(ismember({'NADH_X2', 'FAD_X2'}, cellTable.Properties.VariableNames));
photonDataAvailable = all(ismember({'NADH_Events_mean', 'FAD_Events_mean'}, cellTable.Properties.VariableNames));

nCellsTotal = height(cellTable);
flagVector = false(nCellsTotal, 1);

perSampleXi2Table = table();
nCellsFlaggedWarn = 0;
nCellsFlaggedFail = 0;
if xi2DataAvailable && nCellsTotal > 0
    xi2Values = [cellTable.NADH_X2, cellTable.FAD_X2];
    xi2Assessed = all(isfinite(xi2Values), 2);
    % Evaluate each fluorophore independently. Averaging channels can hide
    % a failed NAD(P)H fit behind a good FAD fit (or vice versa).
    isFail = xi2Assessed & any(xi2Values >= qc.xi2FailThreshold, 2);
    isWarn = xi2Assessed & ~isFail & any(xi2Values >= qc.xi2WarnThreshold, 2);
    nCellsFlaggedWarn = sum(isWarn);
    nCellsFlaggedFail = sum(isFail);
    flagVector = flagVector | isFail;

    [uImages, ~, imgIdx] = unique(cellstr(cellTable.ImageLabel), 'stable');
    nImages = numel(uImages);
    meanXi2NADH = accumarray(imgIdx, cellTable.NADH_X2, [nImages, 1], @(x) mean(x, 'omitnan'));
    meanXi2FAD = accumarray(imgIdx, cellTable.FAD_X2, [nImages, 1], @(x) mean(x, 'omitnan'));
    nAssessed = accumarray(imgIdx, double(xi2Assessed), [nImages, 1], @sum);
    nWarn = accumarray(imgIdx, double(isWarn), [nImages, 1], @sum);
    nFail = accumarray(imgIdx, double(isFail), [nImages, 1], @sum);
    nTotal = accumarray(imgIdx, 1, [nImages, 1], @sum);
    pctWarn = safePercent(nWarn, nAssessed);
    pctFail = safePercent(nFail, nAssessed);
    pctAssessed = safePercent(nAssessed, nTotal);
    perSampleXi2Table = table(meanXi2NADH, meanXi2FAD, pctWarn, pctFail, pctAssessed, ...
        'VariableNames', {'MeanXi2_NADH', 'MeanXi2_FAD', 'PctCellsWarn', 'PctCellsFail', 'PctCellsAssessed'}, ...
        'RowNames', uImages);
else
    xi2Assessed = false(nCellsTotal, 1);
end

perSamplePhotonTable = table();
nCellsBelowMinPhoton = 0;
if photonDataAvailable && nCellsTotal > 0
    eventValues = [cellTable.NADH_Events_mean, cellTable.FAD_Events_mean];
    photonAssessed = all(isfinite(eventValues), 2);
    % Both channels must independently meet the declared photon floor.
    isBelowMin = photonAssessed & any(eventValues < qc.minPhotonCount, 2);
    nCellsBelowMinPhoton = sum(isBelowMin);
    flagVector = flagVector | isBelowMin;

    [uImages, ~, imgIdx] = unique(cellstr(cellTable.ImageLabel), 'stable');
    nImages = numel(uImages);
    meanEventsNADH = accumarray(imgIdx, cellTable.NADH_Events_mean, [nImages, 1], @(x) mean(x, 'omitnan'));
    meanEventsFAD = accumarray(imgIdx, cellTable.FAD_Events_mean, [nImages, 1], @(x) mean(x, 'omitnan'));
    nAssessed = accumarray(imgIdx, double(photonAssessed), [nImages, 1], @sum);
    nBelow = accumarray(imgIdx, double(isBelowMin), [nImages, 1], @sum);
    nTotal = accumarray(imgIdx, 1, [nImages, 1], @sum);
    pctBelowMin = safePercent(nBelow, nAssessed);
    pctAssessed = safePercent(nAssessed, nTotal);
    perSamplePhotonTable = table(meanEventsNADH, meanEventsFAD, pctBelowMin, pctAssessed, ...
        'VariableNames', {'MeanEvents_NADH', 'MeanEvents_FAD', 'PctCellsBelowMinPhoton', 'PctCellsAssessed'}, ...
        'RowNames', uImages);
else
    photonAssessed = false(nCellsTotal, 1);
end

summary = struct();
summary.xi2DataAvailable = xi2DataAvailable;
summary.photonDataAvailable = photonDataAvailable;
summary.nCellsTotal = nCellsTotal;
summary.nCellsFlaggedWarn = nCellsFlaggedWarn;
summary.nCellsFlaggedFail = nCellsFlaggedFail;
summary.nCellsBelowMinPhoton = nCellsBelowMinPhoton;
summary.nCellsXi2Assessed = sum(xi2Assessed);
summary.nCellsXi2Unavailable = nCellsTotal - sum(xi2Assessed);
summary.nCellsPhotonAssessed = sum(photonAssessed);
summary.nCellsPhotonUnavailable = nCellsTotal - sum(photonAssessed);
summary.flagVector = flagVector;
summary.exclusionApplied = false;
summary.nCellsExcluded = 0;
summary.perSampleXi2Table = perSampleXi2Table;
summary.perSamplePhotonTable = perSamplePhotonTable;

end

function pct = safePercent(numerator, denominator)
%SAFEPERCENT Return NaN rather than a false 0% when nothing was assessed.
pct = nan(size(numerator));
valid = denominator > 0;
pct(valid) = 100 .* numerator(valid) ./ denominator(valid);
end

function cellTable = flattenQcColumnsLowRes(mainTable)
%FLATTENQCCOLUMNSLOWRES Flatten mainTable's QC-relevant per-sample
%cell-array columns to one row per cell, reusing
%FLATTENLOWRESCELLTABLE.m (functions/clustering/) rather than
%reimplementing the same unwrap logic a third time in this codebase.
qcCols = {'NADH_X2', 'FAD_X2', 'NADH_Events_mean', 'FAD_Events_mean'};
qcCols = qcCols(ismember(qcCols, mainTable.Properties.VariableNames));
if isempty(qcCols) || height(mainTable) == 0
    cellTable = table();
    cellTable.ImageLabel = strings(0, 1);
    return;
end
cellTable = flattenLowResCellTable(mainTable, qcCols);
end
