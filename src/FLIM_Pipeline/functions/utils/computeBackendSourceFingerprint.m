function fingerprint = computeBackendSourceFingerprint(pipelineRoot)
%COMPUTEBACKENDSOURCEFINGERPRINT Hash the executable MATLAB source tree.
%   The digest covers root entry-point .m files and every .m file beneath
%   functions/. Each normalized relative path is hashed before its bytes,
%   so renames and content changes both alter the fingerprint. Tests and
%   documentation are intentionally excluded from this executable-source
%   identity.

if ~(ischar(pipelineRoot) || (isstring(pipelineRoot) && isscalar(pipelineRoot)))
    error('computeBackendSourceFingerprint:InvalidRoot', ...
        'pipelineRoot must be a character vector or scalar string.');
end
pipelineRoot = char(pipelineRoot);
if ~isfolder(pipelineRoot)
    error('computeBackendSourceFingerprint:RootNotFound', ...
        'Pipeline root not found: %s', pipelineRoot);
end

rootFiles = dir(fullfile(pipelineRoot, '*.m'));
functionFiles = dir(fullfile(pipelineRoot, 'functions', '**', '*.m'));
files = [rootFiles; functionFiles];
if isempty(files)
    error('computeBackendSourceFingerprint:NoSources', ...
        'No executable MATLAB source files were found under: %s', pipelineRoot);
end

canonicalRoot = char(java.io.File(pipelineRoot).getCanonicalPath());
fullPaths = arrayfun(@(entry) fullfile(entry.folder, entry.name), files, ...
    'UniformOutput', false);
canonicalPaths = cellfun(@(filePath) ...
    char(java.io.File(filePath).getCanonicalPath()), fullPaths, ...
    'UniformOutput', false);
relativePaths = cellfun(@(filePath) filePath(numel(canonicalRoot) + 2:end), ...
    canonicalPaths, 'UniformOutput', false);
relativePaths = strrep(relativePaths, filesep, '/');
[relativePaths, order] = sort(relativePaths);
canonicalPaths = canonicalPaths(order);

digest = java.security.MessageDigest.getInstance('SHA-256');
for idx = 1:numel(canonicalPaths)
    relativeBytes = uint8(unicode2native(relativePaths{idx}, 'UTF-8'));
    digest.update(typecast(relativeBytes(:), 'int8'));
    digest.update(int8(0));

    fileId = fopen(canonicalPaths{idx}, 'r');
    if fileId == -1
        error('computeBackendSourceFingerprint:CannotOpenSource', ...
            'Cannot open executable source file: %s', canonicalPaths{idx});
    end
    fileCleaner = onCleanup(@() fclose(fileId));
    while true
        bytes = fread(fileId, 1024 * 1024, '*uint8');
        if isempty(bytes)
            break;
        end
        digest.update(typecast(bytes, 'int8'));
    end
    clear fileCleaner;
    digest.update(int8(0));
end

digestBytes = typecast(digest.digest(), 'uint8');
fingerprint = struct( ...
    'algorithm', 'SHA-256', ...
    'sha256', lower(reshape(dec2hex(digestBytes, 2).', 1, [])), ...
    'fileCount', numel(canonicalPaths), ...
    'available', true, ...
    'error', '');
end
