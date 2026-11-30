function manifest = markRunManifestFailed(outputDir, manifest, cause, runStartTime)
%MARKRUNMANIFESTFAILED Persist a terminal failure state, then return it.
%
%   This small lifecycle helper is intentionally separate from the main
%   script so normal caught MATLAB errors can be tested without executing
%   image analysis.  It must be called from a catch block that immediately
%   rethrows the original exception after this function succeeds/fails.

if ~isa(cause, 'MException')
    error('markRunManifestFailed:InvalidCause', 'cause must be an MException.');
end
if ~isdatetime(runStartTime) || ~isscalar(runStartTime)
    error('markRunManifestFailed:InvalidStartTime', ...
        'runStartTime must be a scalar datetime.');
end
if ~isstruct(manifest) || ~isscalar(manifest)
    error('markRunManifestFailed:InvalidManifest', 'manifest must be a scalar struct.');
end

failureTime = datetime('now');
manifest.status = 'failed';
manifest.completionState = 'failed';
manifest.lastUpdatedTime = string(failureTime);
manifest.endTime = string(failureTime);
manifest.durationSeconds = seconds(failureTime - runStartTime);
manifest.error = struct( ...
    'identifier', char(cause.identifier), ...
    'message', char(cause.message));
saveRunManifest(outputDir, manifest);
end
