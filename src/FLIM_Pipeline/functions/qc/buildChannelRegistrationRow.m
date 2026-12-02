function row = buildChannelRegistrationRow(label, nadh, fad, pixelSize_um, config)
%BUILDCHANNELREGISTRATIONROW One acquisition's NAD(P)H-to-FAD shift estimate.
%
%   row = buildChannelRegistrationRow(label, nadh, fad, pixelSize_um, config)
%
%   Returns [] when config.registration.estimate is false or absent.
%   Otherwise returns a struct with the acquisition label, the FAD shift
%   relative to NAD(P)H in pixels and micrometres, the peak correlation,
%   the tolerance used, Determined (peak correlation at least
%   config.registration.minPeakCorrelation, default 0.2) and
%   RegistrationConsistent (determined and shift magnitude at most
%   config.registration.tolerance_px). When the two channels share little
%   structure (for example a very weak FAD image dominated by isolated hot
%   pixels) the correlation peak is meaningless, so the estimate is reported
%   as undetermined rather than as a large shift. The estimate uses the fitted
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
    'Tolerance_px', config.registration.tolerance_px, 'Determined', false, 'RegistrationConsistent', false, ...
    'UpsampleFactor', config.registration.upsampleFactor, 'Status', "ok");
try
    reg = estimateChannelRegistration(nadh.iSum, fad.iSum, ...
        struct('upsampleFactor', config.registration.upsampleFactor));
    row.ShiftX_px = reg.dx_px;
    row.ShiftY_px = reg.dy_px;
    row.ShiftMagnitude_px = reg.magnitude_px;
    row.ShiftMagnitude_um = reg.magnitude_px * pixelSize_um;
    row.PeakCorrelation = reg.peakCorrelation;
    minCorrelation = 0.2;
    if isfield(config.registration, 'minPeakCorrelation') && ~isempty(config.registration.minPeakCorrelation)
        minCorrelation = config.registration.minPeakCorrelation;
    end
    row.Determined = reg.peakCorrelation >= minCorrelation;
    row.RegistrationConsistent = row.Determined && reg.magnitude_px <= config.registration.tolerance_px;
    if ~row.Determined
        row.Status = "undetermined_low_correlation";
    end
catch err
    row.Status = string(err.identifier);
end
end
