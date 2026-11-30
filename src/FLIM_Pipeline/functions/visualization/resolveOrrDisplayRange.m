function displayRange = resolveOrrDisplayRange(orrImage, cellMask)
%RESOLVEORRDISPLAYRANGE Determine a per-field range for a qualitative ORR view.
%   The range spans finite fitted NAD(P)H/FAD pixels within segmented
%   cells. It is only a visualization aid; the metric is not clipped. A
%   constant image receives a small symmetric range. No finite cell support
%   returns [] so a caller can skip the overlay rather than invent values.
if ~isequal(size(orrImage), size(cellMask))
    error('resolveOrrDisplayRange:SizeMismatch', 'ORR and mask dimensions differ.');
end
values = double(orrImage(cellMask ~= 0 & isfinite(orrImage)));
if isempty(values)
    displayRange = [];
    return;
end
displayRange = [min(values), max(values)];
if displayRange(1) == displayRange(2)
    halfWidth = max(0.5, 0.05 * abs(displayRange(1)));
    displayRange = displayRange + [-halfWidth, halfWidth];
end
end
