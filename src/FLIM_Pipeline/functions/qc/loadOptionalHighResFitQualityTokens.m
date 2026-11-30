function [hasXi2, hasTauForPhasor, xi2Images, tauImages] = loadOptionalHighResFitQualityTokens(labelDir, config) %#ok<INUSD>
%LOADOPTIONALHIGHRESFITQUALITYTOKENS Gracefully attempt to load Xi^2 and
%Tau[1]/Tau[2] TIFFs for one high-res sample's NADH/FAD channel folders.
%
%   [HASXI2, HASTAUFORPHASOR, XI2IMAGES, TAUIMAGES] = ...
%       LOADOPTIONALHIGHRESFITQUALITYTOKENS(LABELDIR, CONFIG)
%
%   The high-res branch's required token set (GETTOKENLIST('highres')) does
%   NOT include Xi^2/Tau[1]/Tau[2] - LOADCHANNELIMAGES.m errors hard if any
%   REQUIRED token's file is missing, so it cannot be reused here (adding
%   these tokens to GETTOKENLIST('highres') would make every existing
%   high-res run start erroring on any real dataset that lacks them - not
%   acceptable for an opt-in QC/phasor feature). This function instead
%   tries each token independently via a try/catch, using the same
%   filename-substring-match convention as LOADCHANNELIMAGES.m/
%   GETFLIMTOKENMAP.m, and reports what it found rather than erroring.
%
%   Shared by the QC module (Xi^2, config.qc.enabled) and the phasor module
%   (Tau[1]/Tau[2], config.phasor.enabled) - built once, here.
%
%   INPUTS
%       labelDir - struct with fields .nadhPath, .fadPath (as in
%                  DISCOVERDATASET's dataset.labelDirs entries).
%       config   - full pipeline config struct (unused today; accepted for
%                  interface consistency with every other per-sample
%                  loader in this pipeline, in case a future override
%                  becomes necessary).
%
%   OUTPUTS
%       hasXi2          - true iff BOTH nadh and fad 'Xi^2' files were found.
%       hasTauForPhasor - true iff ALL FOUR of nadh/fad Tau[1]/Tau[2] files
%                         were found.
%       xi2Images       - struct, fields .nadh, .fad - each the loaded 2-D
%                         image, or [] if that file was not found.
%       tauImages       - struct, fields .nadhTau1, .nadhTau2, .fadTau1,
%                         .fadTau2 - each the loaded 2-D image, or [] if
%                         not found.
%
%   See also GETFLIMTOKENMAP, LOADCHANNELIMAGES, COMPUTEFITQUALITYSUMMARY,
%   RUNPHASORANALYSIS.

[nadhXi2, hasNadhXi2] = tryLoadToken(labelDir.nadhPath, 'Xi^2');
[fadXi2, hasFadXi2] = tryLoadToken(labelDir.fadPath, 'Xi^2');
hasXi2 = hasNadhXi2 && hasFadXi2;
xi2Images = struct('nadh', nadhXi2, 'fad', fadXi2);

[nadhTau1, hasNadhTau1] = tryLoadToken(labelDir.nadhPath, 'Tau[1]');
[nadhTau2, hasNadhTau2] = tryLoadToken(labelDir.nadhPath, 'Tau[2]');
[fadTau1, hasFadTau1] = tryLoadToken(labelDir.fadPath, 'Tau[1]');
[fadTau2, hasFadTau2] = tryLoadToken(labelDir.fadPath, 'Tau[2]');
hasTauForPhasor = hasNadhTau1 && hasNadhTau2 && hasFadTau1 && hasFadTau2;
tauImages = struct('nadhTau1', nadhTau1, 'nadhTau2', nadhTau2, ...
    'fadTau1', fadTau1, 'fadTau2', fadTau2);

end

function [img, found] = tryLoadToken(channelDir, token)
%TRYLOADTOKEN Best-effort single-token load, matching LOADCHANNELIMAGES.m's
%own substring-match/ambiguity-check contract, but returning found=false
%instead of erroring on zero, ambiguous, or unreadable matches.
img = [];
found = false;
if ~isfolder(channelDir)
    return;
end
fileEntries = dir(fullfile(channelDir, '*.*'));
fileEntries = fileEntries(~[fileEntries.isdir]);
fileNames = {fileEntries.name};
matches = fileNames(contains(fileNames, token));
if numel(matches) ~= 1
    return; % zero or ambiguous matches - treat as "not available", not an error
end
try
    img = imread(fullfile(channelDir, matches{1}));
    found = true;
catch
    img = [];
    found = false;
end
end
