function tokenMap = getFlimTokenMap()
%GETFLIMTOKENMAP Canonical mapping from FLIM TIFF parameter tokens to field names.
%
%   TOKENMAP = GETFLIMTOKENMAP() returns a containers.Map from the literal
%   filename token written by the acquisition software (e.g. 'A_rel(0)')
%   to a stable, valid MATLAB struct field name (e.g. 'aRel0'), used by
%   loadChannelImages.m to build a NAMED struct of channel images instead
%   of the positionally-indexed cell array (NADH{1}, NADH{2}, ...) used
%   by both original scripts. A missing token then raises a clear error
%   the first time it is referenced by name, instead of silently
%   shifting every later index (confirmed bug, ENGINEERING_LOG.md).
%
%   Field-name meanings (verified against source comments in both
%   original scripts):
%       events    - per-pixel detected photon/event count map [Cnts]
%       iSum      - total fitted fluorescence signal (free+bound sum) [a.u.]
%       aRel0     - relative pre-exponential amplitude, component 0
%       aRel1     - relative pre-exponential amplitude, component 1
%       tau1      - lifetime component 1 [ns] (low-res branch only)
%       tau2      - lifetime component 2 [ns] (low-res branch only)
%       tauAvInt  - intensity-weighted mean lifetime [ns] (low-res branch only)
%       tauAvAmp  - amplitude-weighted mean lifetime [ns]
%       xi2       - fit goodness-of-fit statistic (low-res branch only)
%
%   IMPORTANT scientific convention, preserved exactly (NOT a bug to
%   "fix"): the physical meaning of aRel0/aRel1 (and tau1/tau2 for the
%   low-res branch) is REVERSED between the NADH and FAD channels:
%       NADH: aRel0 = free-NADH amplitude,  aRel1 = bound-NADH amplitude
%       FAD:  aRel0 = bound-FAD amplitude,  aRel1 = free-FAD amplitude
%   Any function consuming these fields must respect this asymmetry.
%   Formulas that assign free/bound semantics document which convention
%   they use inline.
%
%   See also GETTOKENLIST, LOADCHANNELIMAGES.

tokenMap = containers.Map();
tokenMap('Events')     = 'events';
tokenMap('I_Sum')      = 'iSum';
tokenMap('A_rel(0)')   = 'aRel0';
tokenMap('A_rel(1)')   = 'aRel1';
tokenMap('Tau[1]')     = 'tau1';
tokenMap('Tau[2]')     = 'tau2';
tokenMap('tau_Av_Int') = 'tauAvInt';
tokenMap('tau_Av_Amp') = 'tauAvAmp';
tokenMap('Xi^2')       = 'xi2';
end
