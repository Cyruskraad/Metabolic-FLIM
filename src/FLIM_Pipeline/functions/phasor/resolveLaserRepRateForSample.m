function [rateMHz, warningMsg] = resolveLaserRepRateForSample(label, config)
%RESOLVELASERREPRATEFORSAMPLE Resolve the laser pulse repetition rate (MHz)
%to use for ONE sample's phasor computation, per
%config.phasor.laserRepRateSource.
%
%   [RATEMHZ, WARNINGMSG] = RESOLVELASERREPRATEFORSAMPLE(LABEL, CONFIG)
%
%   'config' (default): always config.phasor.laserRepRateMHz.
%   'labelToken': tries PARSELASERREPRATEFROMLABEL(LABEL,
%   config.phasor.laserRepRateLabelPattern) first; falls back to
%   config.phasor.laserRepRateMHz (with WARNINGMSG set, non-empty) if the
%   label does not match - e.g. this project's real low-res labels, which
%   have no MHz token at all.
%
%   Errors clearly (does not guess) if the resolved rate is empty - see
%   config.phasor.laserRepRateMHz's own "no default" rationale
%   (GETDEFAULTCONFIG.m): a wrong assumed rate would silently produce
%   wrong phasor coordinates, so this pipeline never guesses one.
%
%   INPUTS
%       label  - char/string, one sample label.
%       config - full pipeline config struct. Uses config.phasor.*.
%
%   OUTPUTS
%       rateMHz    - scalar, the resolved rate (MHz).
%       warningMsg - '' normally; a non-empty message when a
%                    'labelToken' lookup fell back to the config scalar -
%                    caller should log this via LOGMESSAGE.m.
%
%   See also PARSELASERREPRATEFROMLABEL, COMPUTEPHASORCOORDINATES,
%   GETDEFAULTCONFIG.

warningMsg = '';
phasorCfg = config.phasor;

switch phasorCfg.laserRepRateSource
    case 'labelToken'
        [rateMHz, matched] = parseLaserRepRateFromLabel(label, phasorCfg.laserRepRateLabelPattern);
        if ~matched
            rateMHz = phasorCfg.laserRepRateMHz;
            warningMsg = sprintf(['No laser-repetition-rate token matched in label "%s" ' ...
                '(pattern: %s) - falling back to config.phasor.laserRepRateMHz.'], ...
                char(label), phasorCfg.laserRepRateLabelPattern);
        end
    case 'config'
        rateMHz = phasorCfg.laserRepRateMHz;
    otherwise
        error('resolveLaserRepRateForSample:InvalidSource', ...
            'config.phasor.laserRepRateSource must be ''config'' or ''labelToken'' (got "%s").', ...
            char(phasorCfg.laserRepRateSource));
end

if isempty(rateMHz)
    error('resolveLaserRepRateForSample:NoRateAvailable', ...
        ['config.phasor.laserRepRateMHz is empty and no per-sample rate could be resolved ' ...
         'for label "%s" - the laser pulse repetition rate is required for phasor analysis ' ...
         'and is never guessed. Set config.phasor.laserRepRateMHz explicitly, or ensure ' ...
         'config.phasor.laserRepRateLabelPattern matches this dataset''s real labels.'], char(label));
end

end
