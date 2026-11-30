function omi = calculateOMIIndex(orrValues, tauNadhValues, tauFadValues)
%CALCULATEOMIINDEX Per-cell Optical Metabolic Imaging (OMI) index.
%
%   OMI = CALCULATEOMIINDEX(ORRVALUES, TAUNADHVALUES, TAUFADVALUES)
%   computes the OMI index for every cell in ORRVALUES/TAUNADHVALUES/
%   TAUFADVALUES (equal-length row vectors, one value per cell, as
%   produced by COMPUTELOWRESMETRICS for the ORR, TauAvAmp_NADH, and
%   TauAvAmp_FAD columns of a single image).
%
%   Formula (ported exactly from Low_resolution_FLIM_Analysis_Code.m):
%
%       meanRR      = mean(orrValues,    'omitnan');
%       meanTauNadh = mean(tauNadhValues, 'omitnan');
%       meanTauFad  = mean(tauFadValues,  'omitnan');
%       omi = (orrValues    ./ meanRR)      ...
%           + (tauNadhValues ./ meanTauNadh) ...
%           - (tauFadValues  ./ meanTauFad);
%
%   IMPORTANT - per-image normalization (preserved intentionally, NOT a
%   bug): each of the three terms is normalized by the MEAN of that same
%   term taken ACROSS THE CELLS OF THE CURRENT IMAGE ONLY, not across the
%   whole experiment/dataset. This is a documented, intentional design
%   choice carried over from the original script and must not be changed
%   to a global (across-image) normalization by this or any future
%   refactor without an explicit, separate scientific decision.
%
%   Bug fix vs. the original: each of the three means (meanRR,
%   meanTauNadh, meanTauFad) is now guarded with "+ eps" before use as a
%   divisor. The original script divided directly by these means with no
%   guard, so an image whose cells produced an all-zero or all-NaN mean
%   (e.g. zero valid cells, or a degenerate fit) would divide by zero.
%
%   Inputs:
%       orrValues    - 1xN numeric row vector, per-cell ORR
%                       (unbounded NADH:FAD intensity ratio), N = number
%                       of cells in the current image.
%       tauNadhValues - 1xN numeric row vector, per-cell TauAvAmp_NADH.
%       tauFadValues  - 1xN numeric row vector, per-cell TauAvAmp_FAD.
%
%       These three inputs must already be computed per-cell for the SAME
%       image (see COMPUTELOWRESMETRICS, which computes ORR,
%       TauAvAmp_NADH, and TauAvAmp_FAD before calling this function).
%
%   Output:
%       omi - 1xN numeric row vector, dimensionless OMI index, one value
%             per cell, in the same cell order as the inputs. Empty (1x0)
%             when the inputs are empty (e.g. zero segmented cells).
%
%   Units: dimensionless (each term is a ratio to its own image-level
%   mean).
%
%   See also COMPUTELOWRESMETRICS.

meanRR      = mean(orrValues,    'omitnan');
meanTauNadh = mean(tauNadhValues, 'omitnan');
meanTauFad  = mean(tauFadValues,  'omitnan');

omi = (orrValues    ./ (meanRR      + eps)) ...
    + (tauNadhValues ./ (meanTauNadh + eps)) ...
    - (tauFadValues  ./ (meanTauFad  + eps));

end
