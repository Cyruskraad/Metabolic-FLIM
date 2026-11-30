function runPhasorAnalysis(dataTable, tableKind, groupIDs, config, outputRoot)
%RUNPHASORANALYSIS Orchestrator: assemble, save, and plot derived
%phasor (g,s) coordinates - Workstream 2 of the FLIM pipeline expansion.
%
%   RUNPHASORANALYSIS(DATATABLE, TABLEKIND, GROUPIDS, CONFIG, OUTPUTROOT)
%
%   Reads the ALREADY-COMPUTED per-cell NADH_Phasor_G/S, FAD_Phasor_G/S
%   columns (see PROCESSLOWRESSAMPLE.m/PROCESSHIGHRESSAMPLE.m, both gated
%   behind config.phasor.enabled) - this function does NOT recompute
%   phasor coordinates itself, only assembles/reports/plots them, matching
%   RUNCELLPHENOTYPECLUSTERING.m's own orchestrator convention.
%
%   Gated entirely behind config.phasor.enabled (default false) by the
%   caller - this function itself does not check that flag.
%
%   INPUTS
%       dataTable  - 'lowres': mainTable. 'highres': cellNetworkTable.
%                    Must have been produced with config.phasor.enabled=true
%                    (errors clearly otherwise, rather than silently
%                    reporting nothing).
%       tableKind  - 'lowres' | 'highres'.
%       groupIDs   - cellstr, aligned row-for-row with dataTable as given
%                    (same contract as BUILDMETRICMATRIX.m: per-SAMPLE for
%                    'lowres', per-CELL for 'highres' - the caller is
%                    responsible for supplying only non-empty/valid
%                    entries, matching CALCULATEGROUPMEANS.m's contract).
%       config     - full pipeline config struct (config.phasor.*,
%                    config.output.saveFigures).
%       outputRoot - folder to save artifacts into (created if missing).
%
%   OUTPUTS (written to outputRoot; nothing returned)
%       PhasorCoordinates.mat/.xlsx - sheets/fields NADH, FAD: one row per
%                                     surviving cell (G, S, ImageLabel,
%                                     CellID, GroupID).
%       PhasorPlot_NADH_<branch>.tiff / PhasorPlot_FAD_<branch>.tiff -
%                                     PLOTPHASORPLOT.m figures (only if
%                                     config.output.saveFigures).
%
%   See also COMPUTEPHASORCOORDINATES, PLOTPHASORPLOT,
%   RESOLVELASERREPRATEFORSAMPLE, GETDEFAULTCONFIG.

phasorCols = {'NADH_Phasor_G', 'NADH_Phasor_S', 'FAD_Phasor_G', 'FAD_Phasor_S'};

groupIDs = groupIDs(:);
if numel(groupIDs) ~= height(dataTable)
    error('runPhasorAnalysis:GroupIDLengthMismatch', ...
        'groupIDs (%d entries) must have exactly one entry per row of dataTable (%d rows) for tableKind=''%s''.', ...
        numel(groupIDs), height(dataTable), tableKind);
end

switch tableKind
    case 'lowres'
        if ~all(ismember(phasorCols, dataTable.Properties.VariableNames))
            error('runPhasorAnalysis:PhasorColumnsMissing', ...
                ['mainTable does not contain the phasor columns (%s) - was it produced with ' ...
                 'config.phasor.enabled=true?'], strjoin(phasorCols, ', '));
        end
        cellTable = flattenLowResCellTable(dataTable, phasorCols);
        labelToGroup = containers.Map(dataTable.Properties.RowNames, groupIDs);
        cellTable.GroupID = cellfun(@(lbl) labelToGroup(lbl), cellstr(cellTable.ImageLabel), 'UniformOutput', false);
    case 'highres'
        if ~all(ismember(phasorCols, dataTable.Properties.VariableNames))
            error('runPhasorAnalysis:PhasorColumnsMissing', ...
                ['cellNetworkTable does not contain the phasor columns (%s) - was it produced with ' ...
                 'config.phasor.enabled=true?'], strjoin(phasorCols, ', '));
        end
        cellTable = dataTable(:, [{'CellID', 'ImageLabel'}, phasorCols]);
        cellTable.CellID = string(cellTable.CellID);
        cellTable.ImageLabel = string(cellTable.ImageLabel);
        cellTable.GroupID = groupIDs;
    otherwise
        error('runPhasorAnalysis:InvalidTableKind', ...
            'tableKind must be ''lowres'' or ''highres'' (got "%s").', char(tableKind));
end

if ~isfolder(outputRoot)
    mkdir(outputRoot);
end

channels = {'NADH', 'FAD'};
sheets = struct();
for c = 1:numel(channels)
    ch = channels{c};
    gCol = sprintf('%s_Phasor_G', ch);
    sCol = sprintf('%s_Phasor_S', ch);
    isComplete = isfinite(cellTable.(gCol)) & isfinite(cellTable.(sCol));

    channelTable = table(cellTable.ImageLabel(isComplete), cellTable.CellID(isComplete), ...
        cellTable.GroupID(isComplete), cellTable.(gCol)(isComplete), cellTable.(sCol)(isComplete), ...
        'VariableNames', {'ImageLabel', 'CellID', 'GroupID', 'G', 'S'});
    sheets.(ch) = channelTable;

    if config.output.saveFigures && height(channelTable) > 0
        fig = plotPhasorPlot(channelTable.G, channelTable.S, channelTable.GroupID, ...
            'ReferenceMonoLifetimes_ns', config.phasor.referenceMonoLifetimes_ns, ...
            'LaserRepRateMHz', config.phasor.laserRepRateMHz, ...
            'Title', sprintf('%s phasor plot (%s)', ch, tableKind));
        exportFlimFigure(fig, fullfile(outputRoot, sprintf('PhasorPlot_%s_%s.tiff', ch, tableKind)));
        close(fig);
    end
end

saveResults(outputRoot, 'PhasorCoordinates.mat', struct('phasorNADH', sheets.NADH, 'phasorFAD', sheets.FAD));
exportTables(outputRoot, 'PhasorCoordinates.xlsx', sheets);

end
