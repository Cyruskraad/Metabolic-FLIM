function groupAssignments = saveGroupAssignments(outputRoot, labels, groupIDs)
%SAVEGROUPASSIGNMENTS Persist the canonical sample-to-condition mapping.

labels = cellstr(string(labels(:)));
groupIDs = cellstr(string(groupIDs(:)));
if numel(labels) ~= numel(groupIDs)
    error('saveGroupAssignments:LengthMismatch', ...
        'labels and groupIDs must have the same number of elements.');
end
isAssigned = ~cellfun(@isempty, groupIDs);
groupAssignments = table(string(labels), string(groupIDs), isAssigned, ...
    'VariableNames', {'SampleLabel', 'GroupID', 'IsAssigned'});
saveResults(outputRoot, 'GroupAssignments.mat', ...
    struct('groupAssignments', groupAssignments));
writetable(groupAssignments, fullfile(outputRoot, 'GroupAssignments.xlsx'), ...
    'FileType', 'spreadsheet', 'UseExcel', false);
end
