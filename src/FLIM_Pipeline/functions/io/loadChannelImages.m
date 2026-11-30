function channelData = loadChannelImages(labelDir, mode)
%LOADCHANNELIMAGES Load named FLIM parameter TIFFs for one sample/channel folder.
%
%   CHANNELDATA = LOADCHANNELIMAGES(LABELDIR, MODE) reads one TIFF file
%   per required token (see GETTOKENLIST) from LABELDIR - a single
%   sample-label folder, e.g. <datasetRoot>/NADH/ExampleCells_Control2/ - and
%   returns a struct with one NAMED field per token (see
%   GETFLIMTOKENMAP), holding the loaded image matrix.
%
%   This replaces the positionally-indexed cell array used by both
%   original scripts (NADH{1}, NADH{2}, ...), which silently shifted
%   every later index when a single token's file was missing, corrupting
%   every downstream formula with no error (confirmed bug,
%   ENGINEERING_LOG.md). With a named struct, a missing token instead
%   raises a clear error at the point where that field is first needed.
%
%   Each token must match EXACTLY ONE file in LABELDIR (substring match,
%   consistent with the original naming convention
%   <sample-label>_<token>.tiff). Zero matches or more than one match for
%   a token raises a descriptive error instead of silently guessing.
%
%   Inputs:
%       labelDir - path to one sample-label folder (NADH or FAD side).
%       mode     - 'lowres' | 'highres' (selects the required token set,
%                  see GETTOKENLIST).
%
%   Output:
%       channelData - struct with fields named per GETFLIMTOKENMAP
%                     (e.g. .events, .iSum, .aRel0, .aRel1, .tauAvAmp,
%                     plus .tau1/.tau2/.tauAvInt/.xi2 for 'lowres'),
%                     each holding the loaded 2-D image matrix (class as
%                     read from disk, typically single/double).
%
%   See also GETTOKENLIST, GETFLIMTOKENMAP, DETECTRESOLUTIONMODE.

if ~isfolder(labelDir)
    error('loadChannelImages:FolderNotFound', 'Sample folder not found:\n  %s', labelDir);
end

tokens   = getTokenList(mode);
tokenMap = getFlimTokenMap();

channelData = struct();
filePrefix = '';
for i = 1:numel(tokens)
    token = tokens{i};
    fieldName = tokenMap(token);
    try
        [filePath, thisPrefix] = resolveFlimTokenFile(labelDir, token, filePrefix);
        if isempty(filePrefix)
            filePrefix = thisPrefix;
        end
    catch ME
        if strcmp(ME.identifier, 'resolveFlimTokenFile:TokenNotFound')
            error('loadChannelImages:TokenNotFound', '%s', ME.message);
        elseif strcmp(ME.identifier, 'resolveFlimTokenFile:AmbiguousToken')
            error('loadChannelImages:AmbiguousToken', '%s', ME.message);
        elseif strcmp(ME.identifier, 'resolveFlimTokenFile:PrefixMismatch')
            error('loadChannelImages:InconsistentPrefix', '%s', ME.message);
        else
            rethrow(ME);
        end
    end
    imageData = imread(filePath);
    if ~ismatrix(imageData) || ~isnumeric(imageData)
        error('loadChannelImages:InvalidImage', ...
            'Required token "%s" must contain one numeric 2-D image: %s', ...
            token, filePath);
    end
    channelData.(fieldName) = imageData;
end

end
