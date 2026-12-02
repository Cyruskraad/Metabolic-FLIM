function [filteredTable, details] = applyQcExclusions(dataTable, tableKind, qcSummary)
%APPLYQCEXCLUSIONS Apply an already-computed QC flag vector without losing alignment.
%
% This pure helper never changes the full results table.  It returns the
% table that may be used for QC-filtered descriptive and inferential
% analysis when config.qc.flagOnly=false.  The flag vector must come from
% COMPUTEFITQUALITYSUMMARY for the same table.

if ~isstruct(qcSummary) || ~isfield(qcSummary, 'flagVector')
    error('applyQcExclusions:MissingFlagVector', ...
        'qcSummary.flagVector is required.');
end
flags = logical(qcSummary.flagVector(:));

switch tableKind
    case 'highres'
        if numel(flags) ~= height(dataTable)
            error('applyQcExclusions:FlagLengthMismatch', ...
                'High-resolution QC has %d flags for %d cell rows.', ...
                numel(flags), height(dataTable));
        end
        filteredTable = dataTable(~flags, :);
        nBefore = height(dataTable);

    case 'lowres'
        if ~ismember('CellIDs', dataTable.Properties.VariableNames)
            error('applyQcExclusions:MissingCellIDs', ...
                'Low-resolution mainTable must contain CellIDs.');
        end

        filteredTable = dataTable;
        nBefore = 0;
        flagOffset = 0;
        % BUG FIX (2026-12): the segmentation-provenance columns added with
        % the adapter interface are per-sample text, not per-cell vectors.
        % Omitting them made every real low-resolution exclusion run fail
        % with PerCellLengthMismatch.
        perSampleColumns = {'CellNumber', 'SegmentationMethodUsed', ...
            'SegmentationFallbackReason', 'LifetimeInputUnitResolved', ...
            'LifetimeScaleToNanoseconds', 'SegmentationAdapterName', ...
            'SegmentationAdapterVersion', 'SegmentationModelId', ...
            'SegmentationModelSHA256'};

        for row = 1:height(dataTable)
            cellIDs = dataTable.CellIDs{row};
            if ~iscell(cellIDs)
                cellIDs = cellstr(cellIDs);
            end
            nCells = numel(cellIDs);
            nBefore = nBefore + nCells;
            rowFlagIdx = flagOffset + (1:nCells);
            if ~isempty(rowFlagIdx) && rowFlagIdx(end) > numel(flags)
                error('applyQcExclusions:FlagLengthMismatch', ...
                    'Low-resolution QC flag vector ends before sample row %d.', row);
            end
            keep = ~flags(rowFlagIdx).';

            allColumns = dataTable.Properties.VariableNames;
            for c = 1:numel(allColumns)
                name = allColumns{c};
                if ismember(name, perSampleColumns)
                    continue;
                end
                value = dataTable.(name){row};
                if numel(value) ~= nCells
                    error('applyQcExclusions:PerCellLengthMismatch', ...
                        ['Sample row %d has %d CellIDs but candidate per-cell ' ...
                         'column %s has %d values.'], ...
                        row, nCells, name, numel(value));
                end
                filteredTable.(name){row} = reshape(value(keep), 1, []);
            end
            if ismember('CellNumber', allColumns)
                filteredTable.CellNumber{row} = sum(keep);
            end
            flagOffset = flagOffset + nCells;
        end

        if flagOffset ~= numel(flags)
            error('applyQcExclusions:FlagLengthMismatch', ...
                'Low-resolution QC has %d flags for %d flattened cells.', ...
                numel(flags), flagOffset);
        end

    otherwise
        error('applyQcExclusions:InvalidTableKind', ...
            'tableKind must be ''lowres'' or ''highres'' (got "%s").', char(tableKind));
end

details = struct( ...
    'nCellsBefore', nBefore, ...
    'nCellsExcluded', sum(flags), ...
    'nCellsAfter', nBefore - sum(flags));

end
