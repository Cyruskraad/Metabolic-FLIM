function logMessage(config, level, varargin)
%LOGMESSAGE Centralized, timestamped console logging for the pipeline.
%
%   logMessage(config, 'info', format, ...)
%   logMessage(config, 'warning', id, format, ...)
%   logMessage(config, 'error', id, format, ...)
%
%   Writes a single timestamped, leveled log line. 'info' messages are
%   suppressed when verbose logging is turned off; 'warning' and 'error'
%   messages are always emitted (warnings go through MATLAB's warning()
%   system, errors are actually thrown via error()).
%
%   This function centralizes the ad-hoc fprintf/disp calls scattered
%   throughout both original scripts into one consistent, greppable
%   logging convention.
%
%   IDENTIFIER FIX (found during a publication-readiness audit): every
%   other error()/warning() call site in this pipeline uses a
%   'component:mnemonic' identifier (so callers can filter/handle by
%   err.identifier), but this function's warning/error branches
%   previously did not accept or pass one through, breaking that
%   convention for anything routed through logMessage. 'warning'/'error'
%   levels now REQUIRE an explicit id as the argument immediately after
%   the level (matching MATLAB's own warning(id, format, ...) / error(id,
%   format, ...) convention); 'info' is unaffected (plain fprintf has no
%   identifier concept, so none is required there).
%
%   INPUTS
%     config  - EITHER a full pipeline config struct, in which case
%               config.output.verbose (logical) controls whether 'info'
%               messages are printed, OR a plain logical scalar verbose
%               flag. Detected via isstruct(config).
%     level   - one of 'info', 'warning', 'error' (case-insensitive).
%     id      - (warning/error only) a 'component:mnemonic' identifier
%               string, e.g. 'run_flim_analysis:noValidCells'.
%     format  - sprintf-style format string for the message body.
%     ...     - arguments substituted into format via sprintf.
%
%   OUTPUTS
%     none - prints to the console (info/warning) or throws an error
%     (error level).

    if isstruct(config)
        verbose = config.output.verbose;
    else
        verbose = logical(config);
    end

    timestamp = datestr(now, 'HH:MM:SS'); %#ok<TNOW1,DATST>

    switch lower(level)
        case 'info'
            msg = sprintf(varargin{1}, varargin{2:end});
            if verbose
                fprintf('[%s] INFO: %s\n', timestamp, msg);
            end
            emitRuntimeLog(config, 'info', '', msg, timestamp);
        case 'warning'
            id = varargin{1};
            msg = sprintf(varargin{2}, varargin{3:end});
            emitRuntimeLog(config, 'warning', id, msg, timestamp);
            warning(id, '[%s] WARNING: %s', timestamp, msg);
        case 'error'
            id = varargin{1};
            msg = sprintf(varargin{2}, varargin{3:end});
            emitRuntimeLog(config, 'error', id, msg, timestamp);
            error(id, '[%s] ERROR: %s', timestamp, msg);
        otherwise
            error('logMessage:InvalidLevel', ...
                'Unknown log level ''%s''. Valid options: info, warning, error.', level);
    end
end

function emitRuntimeLog(config, level, identifier, message, timestamp)
if ~isstruct(config) || ~isfield(config, 'runtime') || ...
        ~isfield(config.runtime, 'LogFcn') || isempty(config.runtime.LogFcn)
    return;
end
event = struct( ...
    'schemaVersion', 1, ...
    'level', char(level), ...
    'identifier', char(identifier), ...
    'message', char(message), ...
    'timestamp', char(timestamp));
try
    config.runtime.LogFcn(event);
catch cause
    warning('runFlimAnalysis:LogHookFailed', ...
        'LogFcn failed and was ignored: %s', cause.message);
end
end
