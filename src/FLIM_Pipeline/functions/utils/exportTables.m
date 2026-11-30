function exportTables(outputDir, filename, tableStruct)
%EXPORTTABLES Export a struct of tables to one Excel workbook, one sheet each.
%
%   exportTables(outputDir, filename, tableStruct)
%
%   tableStruct is a struct where each field is a MATLAB table to be
%   written as one sheet of a single Excel workbook - the field name
%   becomes the sheet name (e.g. tableStruct.Summary, .Detailed_Stats,
%   .Raw_Data become sheets "Summary", "Detailed_Stats", "Raw_Data" in
%   the same file).
%
%   INPUTS
%     outputDir   - folder to save into; created via mkdir if it does
%                   not already exist.
%     filename    - name of the Excel workbook to write (e.g.
%                   'results.xlsx').
%     tableStruct - struct whose fields are all MATLAB table objects.
%
%   OUTPUTS
%     none - writes a single .xlsx (or other spreadsheet-type) file to
%     disk with one sheet per field of tableStruct.
%
%   Bug fix: the original low-resolution statistics script had a
%   confirmed bug where a .txt companion export called writetable
%   repeatedly INSIDE A LOOP targeting the same filename (separate from
%   an already-open fopen file handle), so each loop iteration silently
%   truncated and overwrote the whole file, and only the last-written
%   table actually survived to disk. This function instead writes each
%   table to its OWN NAMED SHEET of a single workbook (never re-opening
%   or truncating the same target file within the loop), which
%   structurally avoids that class of bug - every table given in
%   tableStruct is preserved, each on its own sheet.

    if ~isfolder(outputDir)
        mkdir(outputDir);
    end

    fullPath = fullfile(outputDir, filename);

    fields = fieldnames(tableStruct);
    for i = 1:numel(fields)
        sheetName = fields{i};
        tbl = tableStruct.(sheetName);
        if ~istable(tbl)
            error('exportTables:InvalidField', ...
                'Field "%s" of tableStruct is not a MATLAB table.', sheetName);
        end
        writetable(tbl, fullPath, 'Sheet', sheetName, 'WriteRowNames', true, ...
            'FileType', 'spreadsheet', 'UseExcel', false);
    end
end
