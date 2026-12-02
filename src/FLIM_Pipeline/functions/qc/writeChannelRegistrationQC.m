function qcTable = writeChannelRegistrationQC(outputRoot, rows)
%WRITECHANNELREGISTRATIONQC Write ChannelRegistrationQC.csv/.mat for a run.
%   rows is a cell array of structs from BUILDCHANNELREGISTRATIONROW (empty
%   entries are skipped). Returns the table, or an empty table when the
%   check was disabled.
rows = rows(~cellfun(@isempty, rows));
if isempty(rows)
    qcTable = table();
    return;
end
qcTable = struct2table(vertcat(rows{:}));
writetable(qcTable, fullfile(outputRoot, 'ChannelRegistrationQC.csv'));
save(fullfile(outputRoot, 'ChannelRegistrationQC.mat'), 'qcTable');
end
