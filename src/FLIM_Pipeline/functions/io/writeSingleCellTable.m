function info = writeSingleCellTable(outputRoot, cellTable, dictionary)
%WRITESINGLECELLTABLE Write SingleCellTable.csv and its data dictionary.
%
%   INFO = WRITESINGLECELLTABLE(OUTPUTROOT, CELLTABLE, DICTIONARY) writes
%   the tidy single-cell table from BUILDSINGLECELLTABLE to
%   OUTPUTROOT/SingleCellTable.csv (one row per cell, one column per
%   identifier, metadata field or measurement; missing values as NaN) and
%   its dictionary to OUTPUTROOT/SingleCellTable_dictionary.csv (column,
%   role, unit, definition). INFO records the file names, the numbers of
%   cells, fields and columns, and the SHA-256 digest of each file, for the
%   run manifest.
%
%   The table can be opened by any software that reads a CSV file with a
%   header row, including table-based single-cell FLIM tools that expect
%   one row per cell with cell_id and image_name columns.
%
%   See also BUILDSINGLECELLTABLE.

if ~isfolder(outputRoot)
    mkdir(outputRoot);
end
tableFile = 'SingleCellTable.csv';
dictionaryFile = 'SingleCellTable_dictionary.csv';
writetable(cellTable, fullfile(outputRoot, tableFile), 'QuoteStrings', 'minimal');
writetable(dictionary, fullfile(outputRoot, dictionaryFile), 'QuoteStrings', 'minimal');

info = struct();
info.file = tableFile;
info.dictionaryFile = dictionaryFile;
info.nCells = height(cellTable);
if ismember('image_name', cellTable.Properties.VariableNames)
    info.nFields = numel(unique(cellTable.image_name));
else
    info.nFields = 0;
end
info.nColumns = width(cellTable);
info.measurementColumns = cellstr(dictionary.column(dictionary.role == "measurement"))';
info.sha256 = computeFileSHA256(fullfile(outputRoot, tableFile));
info.dictionarySha256 = computeFileSHA256(fullfile(outputRoot, dictionaryFile));
end
