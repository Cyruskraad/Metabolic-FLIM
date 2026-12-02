function row = buildChannelRegistrationRow(label, nadh, fad, pixelSize_um, config)
%BUILDCHANNELREGISTRATIONROW One acquisition's NAD(P)H-to-FAD shift estimate.
%
%   row = buildChannelRegistrationRow(label, nadh, fad, pixelSize_um, config)
%
%   Returns [] when config.registration.estimate is false or absent.
%   Otherwise returns a struct with the acquisition label, the FAD shift
%   relative to NAD(P)H in pixels and micrometres, the peak correlation,
%   the tolerance used and RegistrationConsistent (shift magnitude at most
%   config.registration.tolerance_px). The estimate uses the fitted
%   intensity (I_Sum) of both channels. Failures are recorded, not thrown,
%   because this check must never stop an analysis.
%
%   See also ESTIMATECHANNELREGISTRATION.

row = [];
if ~isfield(config, 'registration') || ~config.registration.estimate
    return;
end
row = struct('ImageLabel', string(label), 'ShiftX_px', NaN, 'ShiftY_px', NaN, ...
    'ShiftMagnitude_px', NaN, 'ShiftMagnitude_um', NaN, 'PeakCorrelation', NaN, ...
    'Tolerance_px', config.registration.tolerance_px, 'RegistrationConsistent', false, ...
    'UpsampleFactor', config.registration.upsampleFactor, 'Status', "ok");
try
    reg = estimateChannelRegistration(nadh.iSum, fad.iSum, ...
        struct('upsampleFactor', config.registration.upsampleFactor));
    row.ShiftX_px = reg.dx_px;
    row.ShiftY_px = reg.dy_px;
    row.ShiftMagnitude_px = reg.magnitude_px;
    row.ShiftMagnitude_um = reg.magnitude_px * pixelSize_um;
    row.PeakCorrelation = reg.peakCorrelation;
    row.RegistrationConsistent = reg.magnitude_px <= config.registration.tolerance_px;
catch err
    row.Status = string(err.identifier);
end
end
