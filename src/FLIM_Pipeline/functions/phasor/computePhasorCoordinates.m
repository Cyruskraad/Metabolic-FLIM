function [g, s] = computePhasorCoordinates(tau1, tau2, aRel0, aRel1, laserRepRateMHz)
%COMPUTEPHASORCOORDINATES Derive phasor (g,s) coordinates from existing
%bi-exponential fit parameters - Workstream 2 of the FLIM pipeline
%expansion (no raw TCSPC decay data needed).
%
%   [G, S] = COMPUTEPHASORCOORDINATES(TAU1, TAU2, AREL0, AREL1, LASERREPRATEMHZ)
%
%   Standard closed-form phasor transform of a bi-exponential decay
%   (see e.g. "Linear Combination Properties of the Phasor Space in
%   Fluorescence Imaging", PMC8840623): each exponential component with
%   lifetime tau_i contributes a phasor point
%       g_i = 1 / (1 + (omega*tau_i)^2)
%       s_i = (omega*tau_i) / (1 + (omega*tau_i)^2)
%   on the universal semicircle (s = sqrt(g*(1-g)), 0<=g<=1); the overall
%   phasor of a mixture is the AMPLITUDE-WEIGHTED SUM of its components'
%   phasors (weights renormalized to sum to 1, +eps-guarded against a
%   near-zero total amplitude - matching this codebase's established
%   +eps-guard convention, e.g. COMPUTELOWRESMETRICS.m).
%
%   Pure, channel-agnostic function: the caller (RUNPHASORANALYSIS.m) is
%   responsible for passing TAU1/TAU2/AREL0/AREL1 already in the correct
%   free/bound order for whichever channel (NADH or FAD) it is computing -
%   see GETFLIMTOKENMAP.m's documented free/bound REVERSAL between the two
%   channels. This function does not know or care which channel it was
%   called for, matching CALCULATEOMIINDEX.m's own channel-agnostic-pure-
%   formula precedent.
%
%   INPUTS
%       tau1, tau2   - 1xN numeric row vectors (per-cell), lifetime
%                      components [ns] - this pipeline's established
%                      lifetime-field unit convention throughout (see
%                      COMPUTELOWRESMETRICS.m/PROCESSLOWRESSAMPLE.m's own
%                      seconds-to-nanoseconds BUG FIX history). Callers
%                      MUST supply ns, not raw seconds - this function
%                      converts internally (see BUG FIX note below).
%       aRel0, aRel1 - 1xN numeric row vectors, relative pre-exponential
%                      amplitudes (component 0 pairs with tau1, component
%                      1 pairs with tau2 - i.e. aRel0/tau1 and aRel1/tau2
%                      are the two (amplitude,lifetime) pairs).
%       laserRepRateMHz - scalar or 1xN, the laser pulse repetition rate
%                      in MHz (omega = 2*pi*laserRepRateMHz*1e6 rad/s).
%
%   OUTPUTS
%       g, s - 1xN numeric row vectors, dimensionless phasor coordinates.
%
%   BUG FIX (found via a real disabled-vs-enabled low-res verification
%   run, not assumed): omega (rad/s, from laserRepRateMHz in MHz) and TAU
%   (documented/expected in ns) must be multiplied in matching units for
%   omega*tau to be the dimensionless radian argument the transform
%   requires. An earlier version multiplied omega(rad/s) directly by
%   tau(ns) with no conversion - a ~1e9x unit error that drove every
%   omega*tau term to an astronomically large value, collapsing g and s
%   to 0 for every real cell (caught by inspecting REAL low-res output,
%   not a synthetic unit test - the unit tests alone did not catch this,
%   since they constructed tau/rate pairs self-consistent with whichever
%   convention the implementation happened to use, rather than checking
%   against an independently-known physical tau in real nanoseconds - see
%   tests/testPhasorAnalysis.m's updated comments). Converting tau to
%   seconds here, explicitly, before the omega multiply is what fixes it.
%
%   See also RUNPHASORANALYSIS, PARSELASERREPRATEFROMLABEL, PLOTPHASORPLOT,
%   GETFLIMTOKENMAP.

omega = 2 * pi * laserRepRateMHz * 1e6; % rad/s
tau1Seconds = tau1 * 1e-9;
tau2Seconds = tau2 * 1e-9;

wt1 = omega .* tau1Seconds;
wt2 = omega .* tau2Seconds;

g1 = 1 ./ (1 + wt1.^2);
s1 = wt1 ./ (1 + wt1.^2);
g2 = 1 ./ (1 + wt2.^2);
s2 = wt2 ./ (1 + wt2.^2);

totalAmp = aRel0 + aRel1 + eps;
w0 = aRel0 ./ totalAmp;
w1 = aRel1 ./ totalAmp;

g = w0 .* g1 + w1 .* g2;
s = w0 .* s1 + w1 .* s2;

end
