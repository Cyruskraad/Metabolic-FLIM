function modeInfo = detectResolutionMode(pixelSize_um, varargin)
%DETECTRESOLUTIONMODE Determine which acquisition/analysis branch a dataset needs.
%
%   MODEINFO = DETECTRESOLUTIONMODE(PIXELSIZE_UM) uses the auto-detected
%   physical pixel size (see DETECTSPATIALSCALE.m) to choose between the
%   low-resolution (Cellpose whole-cell segmentation) and high-resolution
%   (U-Net cell/nucleus/mitochondria segmentation) processing branches.
%
%   DESIGN CORRECTION (found via real execution, not just static
%   analysis - see ENGINEERING_LOG.md): an earlier version of this
%   function attempted to detect the branch by checking which TIFF
%   parameter TOKENS were present in the dataset's NADH folder (the
%   low-res analysis script consumes 9 named tokens, the high-res script
%   consumes only 5). Running this against the real checked-in datasets
%   revealed that assumption was wrong: BOTH the low- and high-resolution
%   raw data folders actually contain the full set of fitting-output
%   files (Events, I_Sum, A_rel(0), A_rel(1), Tau[1], Tau[2],
%   tau_Av_Int, tau_Av_Amp, Xi^2, plus several others neither script
%   uses) - the original scripts simply chose to CONSUME different
%   subsets of what the acquisition software exports; they never
%   differed in what files exist. Token presence therefore cannot
%   distinguish the branches, and always misclassified the real
%   high-resolution dataset as low-resolution during testing.
%
%   Physical pixel size DOES distinguish them, reliably: verified during
%   baseline reconstruction (independently, via Python) and reconfirmed
%   by real MATLAB execution against every checked-in sample to be
%   0.4 um/pixel for every high-resolution condition and 3.3333 um/pixel
%   for the low-resolution dataset - a genuine ~8x difference reflecting
%   a real difference in acquisition objective/zoom between the two
%   protocols, not an artifact of file naming. This also matches the
%   literal meaning of "detect the resolution" the pipeline was asked to
%   implement.
%
%   Inputs:
%       pixelSize_um - scalar, physical pixel size in micrometers per
%                      pixel, from DETECTSPATIALSCALE(...).pixelSize_um.
%
%   Name-Value pairs:
%       'ForceMode'   - 'lowres' | 'highres' | '' (default ''). When
%                       non-empty, detection is skipped and this value is
%                       returned directly. Mirrors config.resolutionMode
%                       ~= 'auto'.
%       'ThresholdUm' - scalar, the pixel-size boundary (um/pixel):
%                       datasets AT OR ABOVE this are classified
%                       'lowres', below it 'highres'. Default 1.0
%                       um/pixel - chosen centrally, in log-space,
%                       between the two verified real values (0.4 and
%                       3.3333 um/pixel), leaving a large safety margin
%                       (2.5x below, 3.3x above) on each side. Exposed
%                       as config.resolutionModeThresholdUm for datasets
%                       acquired at a different, not-yet-seen scale.
%
%   Output MODEINFO fields:
%       mode           - 'lowres' | 'highres'
%       source         - 'forced' | 'pixel-size-threshold'
%       pixelSize_um   - the input value, echoed for the run summary/log.
%       thresholdUm    - the threshold actually used.
%
%   See also GETDEFAULTCONFIG, DETECTSPATIALSCALE, DISCOVERDATASET.

p = inputParser;
addRequired(p, 'pixelSize_um', @(x) isnumeric(x) && isscalar(x));
addParameter(p, 'ForceMode', '', @(x) ismember(char(x), {'', 'lowres', 'highres'}));
addParameter(p, 'ThresholdUm', 1.0, @(x) isnumeric(x) && isscalar(x));
parse(p, pixelSize_um, varargin{:});
pixelSize_um = p.Results.pixelSize_um;
forceMode    = char(p.Results.ForceMode);
thresholdUm  = p.Results.ThresholdUm;

% Validate explicitly rather than relying on InputParser's generic
% ArgumentFailedValidation identifier. NaN compares false in MATLAB and
% would otherwise pass a simple `x > 0` predicate; Inf would also pass and
% silently force a low-resolution branch. Both are invalid physical scales.
if ~isnumeric(pixelSize_um) || ~isscalar(pixelSize_um) || ~isreal(pixelSize_um) || ...
        ~isfinite(pixelSize_um) || pixelSize_um <= 0
    error('detectResolutionMode:InvalidPixelSize', ...
        'pixelSize_um must be a finite, real, positive numeric scalar (got %s).', ...
        mat2str(pixelSize_um));
end
if ~isnumeric(thresholdUm) || ~isscalar(thresholdUm) || ~isreal(thresholdUm) || ...
        ~isfinite(thresholdUm) || thresholdUm <= 0
    error('detectResolutionMode:InvalidThreshold', ...
        'ThresholdUm must be a finite, real, positive numeric scalar (got %s).', ...
        mat2str(thresholdUm));
end

if ~isempty(forceMode)
    modeInfo = struct('mode', forceMode, 'source', 'forced', ...
        'pixelSize_um', pixelSize_um, 'thresholdUm', thresholdUm);
    return;
end

if pixelSize_um < thresholdUm
    mode = 'highres';
else
    mode = 'lowres';
end

modeInfo = struct('mode', mode, 'source', 'pixel-size-threshold', ...
    'pixelSize_um', pixelSize_um, 'thresholdUm', thresholdUm);

end
