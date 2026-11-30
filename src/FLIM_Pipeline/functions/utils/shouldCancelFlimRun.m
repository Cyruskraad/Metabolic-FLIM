function shouldCancel = shouldCancelFlimRun(config, checkpointName, completedLabels)
%SHOULDCANCELFLIMRUN Invoke the optional cooperative cancellation hook.
%   Hooks are advisory UI integration only. A hook failure is logged and
%   ignored so callback code cannot silently redefine a scientific run.

shouldCancel = false;
if ~isstruct(config) || ~isfield(config, 'runtime') || ...
        ~isfield(config.runtime, 'CancelFcn') || isempty(config.runtime.CancelFcn)
    return;
end
if nargin < 3
    completedLabels = {};
end
checkpoint = struct( ...
    'schemaVersion', 1, ...
    'name', char(checkpointName), ...
    'timestamp', string(datetime('now')), ...
    'completedSampleCount', numel(completedLabels), ...
    'completedSampleLabels', {cellstr(string(completedLabels(:)))'});
try
    response = config.runtime.CancelFcn(checkpoint);
    if ~(islogical(response) || isnumeric(response)) || ~isscalar(response)
        warning('runFlimAnalysis:InvalidCancellationResponse', ...
            'CancelFcn must return one logical scalar; cancellation was ignored.');
        return;
    end
    shouldCancel = logical(response);
catch cause
    warning('runFlimAnalysis:CancellationHookFailed', ...
        'CancelFcn failed at checkpoint "%s" and was ignored: %s', ...
        checkpointName, cause.message);
end
end
