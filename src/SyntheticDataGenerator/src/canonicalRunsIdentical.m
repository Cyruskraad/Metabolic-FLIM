function same = canonicalRunsIdentical(a, b)
%CANONICALRUNSIDENTICAL True when two run folders hold identical canonical
%   tables and label masks.
%
%   SAME = CANONICALRUNSIDENTICAL(A, B) compares MainTable.mat,
%   GroupedTable.mat, AcquisitionAwareStatistics.mat and
%   ChannelRegistrationQC.mat with ISEQUALN, and every *_CellLabels.tif under
%   A with the file at the same relative path under B, pixel by pixel.
%
%   Relative paths are taken from the symlink-resolved (canonical) form of A,
%   because a recursive DIR returns resolved folders. A run reached through a
%   symbolic link, such as macOS /tmp or a short alias for a long volume path,
%   is therefore compared correctly. (Before 8 December 2026 this comparison was
%   a local function of verify_example_datasets.m that subtracted the length of
%   the unresolved path, which produced a wrong relative path in that case.)
same = true;
for f = {'MainTable.mat', 'GroupedTable.mat', 'AcquisitionAwareStatistics.mat', 'ChannelRegistrationQC.mat'}
    if isfile(fullfile(a, f{1})) || isfile(fullfile(b, f{1}))
        same = same && isequaln(load(fullfile(a, f{1})), load(fullfile(b, f{1})));
    end
end
rootA = canonicalPath(a);
masks = dir(fullfile(a, '**', '*_CellLabels.tif'));
for i = 1:numel(masks)
    fullA = canonicalPath(fullfile(masks(i).folder, masks(i).name));
    if ~startsWith(fullA, [rootA filesep])
        error('canonicalRunsIdentical:OutsideRun', ...
            'Mask %s does not resolve inside run folder %s.', fullA, rootA);
    end
    rel = extractAfter(fullA, strlength(rootA) + 1);
    same = same && isequal(imread(fullfile(a, rel)), imread(fullfile(b, rel)));
end
end

function p = canonicalPath(p)
p = char(java.io.File(char(p)).getCanonicalPath());
end
