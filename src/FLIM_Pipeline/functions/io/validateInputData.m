function report = validateInputData(dataset, mode)
%VALIDATEINPUTDATA Pre-flight validation of a discovered FLIM dataset.
%
%   REPORT = VALIDATEINPUTDATA(DATASET, MODE) checks, for every sample in
%   DATASET (as returned by DISCOVERDATASET), that both the NADH and FAD
%   folders contain exactly one file per required token for MODE
%   ('lowres'/'highres', see GETTOKENLIST), and that the corresponding
%   NADH/FAD image pairs have matching pixel dimensions.
%
%   This runs BEFORE any processing begins, so a malformed dataset fails
%   with one clear report instead of crashing partway through a long
%   batch run (Phase 8/12 requirement - descriptive errors, safe handling
%   of missing/malformed files). Neither original script performed this
%   check up front.
%
%   Output REPORT fields:
%       ok            - true if every sample passed all checks
%       nSamples      - number of samples checked
%       issues        - struct array (one row per problem found), fields
%                       .label, .channel, .problem (human-readable)
%
%   VALIDATEINPUTDATA does not throw on a failed sample by default - it
%   collects every issue across the whole dataset so the caller can
%   report them all at once. The main script (RUN_FLIM_ANALYSIS) treats
%   any non-empty REPORT.issues as fatal and stops before processing.
%
%   See also DISCOVERDATASET, GETTOKENLIST, LOADCHANNELIMAGES.

tokens = getTokenList(mode);
issues = struct('label', {}, 'channel', {}, 'problem', {});

for i = 1:numel(dataset.labelDirs)
    entry = dataset.labelDirs(i);
    issues = checkChannelFolder(entry.label, 'NADH', entry.nadhPath, tokens, issues);
    issues = checkChannelFolder(entry.label, 'FAD',  entry.fadPath,  tokens, issues);
    issues = checkDimensionMatch(entry.label, entry.nadhPath, entry.fadPath, tokens, issues);
end

report = struct();
report.ok       = isempty(issues);
report.nSamples  = numel(dataset.labelDirs);
report.issues    = issues;

end

function issues = checkChannelFolder(label, channelName, folderPath, tokens, issues)
if ~isfolder(folderPath)
    issues(end+1) = struct('label', label, 'channel', channelName, ...
        'problem', sprintf('Folder not found: %s', folderPath));
    return;
end
filePrefix = '';
for t = 1:numel(tokens)
    try
        [~, thisPrefix] = resolveFlimTokenFile(folderPath, tokens{t}, filePrefix);
        if isempty(filePrefix)
            filePrefix = thisPrefix;
        end
    catch ME
        if strcmp(ME.identifier, 'resolveFlimTokenFile:TokenNotFound')
            issues(end+1) = struct('label', label, 'channel', channelName, ...
                'problem', sprintf('Missing required token "%s" (no exact label-prefixed TIFF found)', tokens{t})); %#ok<AGROW>
        elseif strcmp(ME.identifier, 'resolveFlimTokenFile:AmbiguousToken')
            issues(end+1) = struct('label', label, 'channel', channelName, ...
                'problem', sprintf('Ambiguous token "%s": %s', tokens{t}, ME.message)); %#ok<AGROW>
        elseif strcmp(ME.identifier, 'resolveFlimTokenFile:PrefixMismatch')
            issues(end+1) = struct('label', label, 'channel', channelName, ...
                'problem', sprintf('Inconsistent file prefix for token "%s": %s', tokens{t}, ME.message)); %#ok<AGROW>
        else
            issues(end+1) = struct('label', label, 'channel', channelName, ...
                'problem', sprintf('Could not resolve token "%s": %s', tokens{t}, ME.message)); %#ok<AGROW>
        end
    end
end
end

function issues = checkDimensionMatch(label, nadhPath, fadPath, tokens, issues)
% Compares dimensions between channels for EVERY required token (BUG FIX,
% 2026-08-30, external review - "preflight dimension validation checks
% only one required image token"; previously only TOKENS{1} was checked,
% so a dimension mismatch on any OTHER token - e.g. a partially
% re-exported/corrupted single file within an otherwise-consistent
% sample - would silently pass preflight and only surface as a cryptic
% crash deep inside processing) - catches the "registration/dimension
% mismatch" risk flagged in the docx audit (section 3.1: "neither script
% validates ... file dimensions, registration ... before processing").
if ~isfolder(nadhPath) || ~isfolder(fadPath)
    return;  % already reported by checkChannelFolder
end
referenceSizes = struct('NADH', [], 'FAD', []);
for t = 1:numel(tokens)
    token = tokens{t};
    try
        nadhFile = resolveFlimTokenFile(nadhPath, token);
        fadFile = resolveFlimTokenFile(fadPath, token);
    catch
        continue;  % missing-token issue already reported by checkChannelFolder
    end
    try
        nadhInfo = imfinfo(nadhFile);
        fadInfo  = imfinfo(fadFile);
        if numel(nadhInfo) ~= 1 || numel(fadInfo) ~= 1
            issues(end+1) = struct('label', label, 'channel', 'NADH/FAD', ...
                'problem', sprintf('Required token "%s" must be a single-page 2-D TIFF', token)); %#ok<AGROW>
            continue;
        end
        nadhSize = [nadhInfo(1).Height, nadhInfo(1).Width];
        fadSize  = [fadInfo(1).Height, fadInfo(1).Width];

        if isempty(referenceSizes.NADH)
            referenceSizes.NADH = nadhSize;
            referenceSizes.FAD = fadSize;
        else
            if ~isequal(nadhSize, referenceSizes.NADH)
                issues(end+1) = struct('label', label, 'channel', 'NADH', ...
                    'problem', sprintf(['Dimension mismatch within NADH: token "%s" is %dx%d, ' ...
                    'reference token "%s" is %dx%d'], token, nadhSize(1), nadhSize(2), ...
                    tokens{1}, referenceSizes.NADH(1), referenceSizes.NADH(2))); %#ok<AGROW>
            end
            if ~isequal(fadSize, referenceSizes.FAD)
                issues(end+1) = struct('label', label, 'channel', 'FAD', ...
                    'problem', sprintf(['Dimension mismatch within FAD: token "%s" is %dx%d, ' ...
                    'reference token "%s" is %dx%d'], token, fadSize(1), fadSize(2), ...
                    tokens{1}, referenceSizes.FAD(1), referenceSizes.FAD(2))); %#ok<AGROW>
            end
        end
        if ~isequal(nadhSize, fadSize)
            issues(end+1) = struct('label', label, 'channel', 'NADH/FAD', ...
                'problem', sprintf('Dimension mismatch: NADH %dx%d vs FAD %dx%d (token "%s")', ...
                nadhSize(1), nadhSize(2), fadSize(1), fadSize(2), token)); %#ok<AGROW>
        end
    catch ME
        issues(end+1) = struct('label', label, 'channel', 'NADH/FAD', ...
            'problem', sprintf('Could not read image metadata to compare dimensions (token "%s"): %s', ...
            token, ME.message)); %#ok<AGROW>
    end
end
end
