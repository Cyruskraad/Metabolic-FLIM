function [filePath, filePrefix] = resolveFlimTokenFile(labelDir, token, expectedPrefix)
%RESOLVEFLIMTOKENFILE Resolve one exact <prefix>_<token>.tif[f] input.
%
% Matching is case-insensitive for cross-platform TIFF compatibility. The
% checked-in real data contain at least one folder whose internal export
% prefix (`sample_2`) differs from its folder label (`ExampleCells_PBM11`), so the
% prefix is discovered rather than assumed to equal the directory name.
% Callers must enforce one consistent prefix across all tokens. Non-TIFF
% files and filenames that merely contain TOKEN are never accepted.

if nargin < 3
    expectedPrefix = '';
end

if ~isfolder(labelDir)
    error('resolveFlimTokenFile:FolderNotFound', ...
        'Sample folder not found:\n  %s', labelDir);
end

entries = dir(labelDir);
entries = entries(~[entries.isdir]);
names = {entries.name};

suffixTif = sprintf('_%s.tif', token);
suffixTiff = sprintf('_%s.tiff', token);
isMatch = endsWith(names, suffixTif, 'IgnoreCase', true) | ...
    endsWith(names, suffixTiff, 'IgnoreCase', true);
matches = names(isMatch);
prefixes = cell(size(matches));
for i = 1:numel(matches)
    if endsWith(matches{i}, suffixTiff, 'IgnoreCase', true)
        suffixLength = strlength(suffixTiff);
    else
        suffixLength = strlength(suffixTif);
    end
    prefixes{i} = matches{i}(1:end-suffixLength);
end
nonEmpty = ~cellfun(@isempty, prefixes);
matches = matches(nonEmpty);
prefixes = prefixes(nonEmpty);

if ~isempty(expectedPrefix)
    prefixMatch = strcmpi(prefixes, expectedPrefix);
    if ~any(prefixMatch) && ~isempty(matches)
        error('resolveFlimTokenFile:PrefixMismatch', ...
            ['Token "%s" does not use the sample''s established file prefix "%s" in:\n  %s\n' ...
             'Found prefixes: %s'], token, expectedPrefix, labelDir, ...
            strjoin(unique(prefixes), ', '));
    end
    matches = matches(prefixMatch);
    prefixes = prefixes(prefixMatch);
end

if isempty(matches)
    error('resolveFlimTokenFile:TokenNotFound', ...
        ['Required TIFF for token "%s" was not found in:\n  %s\n' ...
         'Expected exactly one filename ending in "%s" or "%s".'], ...
        token, labelDir, suffixTif, suffixTiff);
elseif numel(matches) > 1
    error('resolveFlimTokenFile:AmbiguousToken', ...
        ['Token "%s" has more than one exact TIFF in:\n  %s\n' ...
         'Matches: %s'], token, labelDir, strjoin(matches, ', '));
end

filePath = fullfile(labelDir, matches{1});
filePrefix = prefixes{1};
end
