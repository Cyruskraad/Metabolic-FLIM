function formulaImages = computeMetabolicFormulaImages(nadh, fad)
%COMPUTEMETABOLICFORMULAIMAGES Whole-image metabolic ratio images.
%
%   FORMULAIMAGES = COMPUTEMETABOLICFORMULAIMAGES(NADH, FAD) returns the
%   three formula images shared by all cells in one high-resolution field:
%       ORR          = NADH.iSum  / (NADH.iSum + FAD.iSum)
%       NADH_MetInd  = NADH.aRel0 / NADH.aRel1
%       FLIRR        = NADH.aRel1 / FAD.aRel0
%
%   Ratios use SAFERATIO: unsupported pixels are NaN rather than values
%   manufactured by adding EPS to zero or non-finite denominators. Per-cell
%   callers subsequently use finite-pixel means, so a cell is NaN only
%   when it has no supported pixels for that metric.
%
%   See also SAFERATIO, PROCESSHIGHRESSAMPLE.

requiredNadh = {'iSum', 'aRel0', 'aRel1'};
requiredFad = {'iSum', 'aRel0'};
for i = 1:numel(requiredNadh)
    if ~isfield(nadh, requiredNadh{i})
        error('computeMetabolicFormulaImages:MissingNADHField', ...
            'nadh.%s is required.', requiredNadh{i});
    end
end
for i = 1:numel(requiredFad)
    if ~isfield(fad, requiredFad{i})
        error('computeMetabolicFormulaImages:MissingFADField', ...
            'fad.%s is required.', requiredFad{i});
    end
end

% Convert before addition: TIFF-derived numeric classes can be uint16, and
% uint16 addition saturates instead of producing the physical sum.
nadhISum = double(nadh.iSum);
fadISum = double(fad.iSum);
nadhARel0 = double(nadh.aRel0);
nadhARel1 = double(nadh.aRel1);
fadARel0 = double(fad.aRel0);

formulaImages = struct();
formulaImages.ORR = safeRatio(nadhISum, nadhISum + fadISum);
formulaImages.NADH_MetInd = safeRatio(nadhARel0, nadhARel1);
formulaImages.FLIRR = safeRatio(nadhARel1, fadARel0);

end
