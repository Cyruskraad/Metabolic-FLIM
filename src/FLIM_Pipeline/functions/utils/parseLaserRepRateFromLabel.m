function [rateMHz, matched] = parseLaserRepRateFromLabel(label, pattern)
%PARSELASERREPRATEFROMLABEL Extract a laser pulse repetition rate (MHz)
%from a sample label, using a caller-supplied, CONFIGURABLE regex pattern.
%
%   [RATEMHZ, MATCHED] = PARSELASERREPRATEFROMLABEL(LABEL, PATTERN)
%
%   Real high-res sample labels in this project's dataset contain a
%   confirmed laser-pulse-repetition-rate token, e.g. "80 MHz" in
%   "Control_4th PD2_80 MHz_1" - but PATTERN is deliberately a caller-
%   supplied argument (config.phasor.laserRepRateLabelPattern), not a
%   hardcoded literal here, so a different lab's label convention can be
%   supported by changing one config field rather than editing code - see
%   the clustering-plan-derived phasor plan's explicit "modular for other
%   researchers' conventions" requirement.
%
%   Never throws: a label that does not match PATTERN returns
%   MATCHED=false, RATEMHZ=NaN (e.g. low-res labels, which have no MHz
%   token at all in this project's real data) - the caller
%   (RUNPHASORANALYSIS.m) falls back to config.phasor.laserRepRateMHz with
%   a logged warning in that case.
%
%   INPUTS
%       label   - char/string, one sample label.
%       pattern - regexp pattern with EXACTLY ONE capturing group around
%                 the numeric rate, e.g. '(\d+)\s*MHz' (the default,
%                 config.phasor.laserRepRateLabelPattern).
%
%   OUTPUTS
%       rateMHz - the captured numeric rate, or NaN if no match.
%       matched - true iff PATTERN matched LABEL and the captured group
%                 parsed as a valid number.
%
%   See also RUNPHASORANALYSIS, GETDEFAULTCONFIG.

rateMHz = NaN;
matched = false;

tokens = regexp(char(label), pattern, 'tokens', 'once');
if isempty(tokens)
    return;
end

value = str2double(tokens{1});
if isnan(value)
    return;
end

rateMHz = value;
matched = true;

end
