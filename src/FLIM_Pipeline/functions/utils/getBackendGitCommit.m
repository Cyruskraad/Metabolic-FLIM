function hash = getBackendGitCommit(pipelineRoot)
%GETBACKENDGITCOMMIT Return HEAD only when it contains this backend source.
% An extracted copy inside another repository must not inherit that
% repository's commit. Empty means no verified Git identity is available;
% the source fingerprint remains the identity of the actual executable files.

hash = '';
if ~(ischar(pipelineRoot) || (isstring(pipelineRoot) && isscalar(pipelineRoot)))
    return;
end
pipelineRoot = char(pipelineRoot);
if ~isfile(fullfile(pipelineRoot, 'run_flim_analysis.m'))
    return;
end
try
    [status, candidate] = invokeGit(pipelineRoot, {'rev-parse', 'HEAD'});
    candidate = strtrim(candidate);
    if status ~= 0 || isempty(regexp(candidate, '^([0-9a-f]{40}|[0-9a-f]{64})$', 'once'))
        return;
    end
    % Check the actual path in both the index and the captured commit.
    % The latter excludes a freshly staged file absent from HEAD.
    [status, ~] = invokeGit(pipelineRoot, {'ls-files', '--error-unmatch', '--', 'run_flim_analysis.m'});
    if status ~= 0
        return;
    end
    [status, ~] = invokeGit(pipelineRoot, {'cat-file', '-e', [candidate ':./run_flim_analysis.m']});
    if status == 0
        hash = candidate;
    end
catch
    % Git, Java, or repository metadata may be unavailable. Provenance is
    % best effort and must not prevent the analysis from running.
end
end

function [status, output] = invokeGit(root, args)
% ProcessBuilder passes each argument literally, without a shell.
parts = [{'git', '-C', root}, args];
command = javaArray('java.lang.String', numel(parts));
for k = 1:numel(parts)
    command(k) = java.lang.String(parts{k});
end
builder = java.lang.ProcessBuilder(command);
builder.redirectErrorStream(true);
process = builder.start();
reader = java.io.BufferedReader(java.io.InputStreamReader(process.getInputStream()));
cleaner = onCleanup(@() reader.close());
line = reader.readLine();
if isempty(line)
    output = '';
else
    output = char(line);
end
status = double(process.waitFor());
end
