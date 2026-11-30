function manifest = markRunManifestCancelled(outputRoot, manifest, checkpoint, completedLabels, runStartTime)
%MARKRUNMANIFESTCANCELLED Atomically finalize cooperative cancellation.

if nargin < 5 || isempty(runStartTime)
    runStartTime = datetime('now');
end
if nargin < 4
    completedLabels = {};
end
endTime = datetime('now');
manifest.status = 'cancelled';
manifest.completionState = 'partial';
manifest.lastUpdatedTime = string(endTime);
manifest.endTime = string(endTime);
manifest.durationSeconds = seconds(endTime - runStartTime);
manifest.cancellation = struct( ...
    'checkpoint', char(checkpoint), ...
    'completedSampleCount', numel(completedLabels), ...
    'completedSampleLabels', {cellstr(string(completedLabels(:)))'});
saveRunManifest(outputRoot, manifest);
end
