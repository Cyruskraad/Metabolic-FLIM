function tokens = getTokenList(mode)
%GETTOKENLIST Canonical, ordered list of FLIM TIFF parameter tokens per branch.
%
%   TOKENS = GETTOKENLIST(MODE) returns the cellstr of parameter-file
%   tokens required for MODE ('lowres' or 'highres'), as exported by the
%   SymPhoTime acquisition software (filenames of the form
%   <sample-label>_<token>.tiff).
%
%   This is the SINGLE SOURCE OF TRUTH for both branches' file contracts,
%   used by detectResolutionMode.m (to auto-detect which branch a dataset
%   matches) and loadChannelImages.m (to know which files to load). The
%   original scripts each hardcoded their own copy of this list as a
%   positionally-indexed array (var = ["Events", "I_Sum", ...]); centralizing
%   it here, keyed by name rather than position, is what fixes the
%   confirmed "missing token silently shifts every later index" bug
%   documented in ENGINEERING_LOG.md.
%
%   See also GETFLIMTOKENMAP, LOADCHANNELIMAGES, DETECTRESOLUTIONMODE.

switch mode
    case 'lowres'
        tokens = {'Events', 'I_Sum', 'A_rel(0)', 'A_rel(1)', ...
                  'Tau[1]', 'Tau[2]', 'tau_Av_Int', 'tau_Av_Amp', 'Xi^2'};
    case 'highres'
        tokens = {'Events', 'I_Sum', 'A_rel(0)', 'A_rel(1)', 'tau_Av_Amp'};
    otherwise
        error('getTokenList:UnknownMode', ...
            'Unknown resolution mode "%s". Expected ''lowres'' or ''highres''.', mode);
end
end
