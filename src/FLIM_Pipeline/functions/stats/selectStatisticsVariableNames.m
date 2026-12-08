function selected = selectStatisticsVariableNames(variableNames, mode, config)
%SELECTSTATISTICSVARIABLENAMES Apply the confirmatory-analysis variable policy.
%
% The historical OMI implementation normalizes each image by its own
% cell means.  Its image mean is therefore constrained to approximately
% one, so its scientific interpretation must remain within-image. It is
% included in this project's original-compatible cell-level default and
% can be excluded from automatic inference with
% includeLegacyWithinImageOmiInInference=false.

selected = cellstr(variableNames);

diagnostic = {};
diagnostic = [diagnostic, {'NADH_FAD_ThresholdedBinaryOverlapFraction', ...
    'FAD_NADH_ThresholdedBinaryOverlapFraction', ...
    'ColocalizationValidPixelCount', 'ColocalizationCytoplasmPixelCount', ...
    'ColocalizationValidCoverage', 'ColocalizationNADHThreshold_au', ...
    'ColocalizationFADThreshold_au', 'ColocalizationRegistrationVerified'}];
if config.qc.enabled
    if strcmp(mode, 'lowres')
        diagnostic = [diagnostic, {'NADH_Events_mean', 'FAD_Events_mean'}];
    else
        diagnostic = [diagnostic, {'NADH_X2', 'FAD_X2', 'NADH_Events_mean', ...
            'FAD_Events_mean', 'FitQualityDataAvailable'}];
    end
end
if config.phasor.enabled
    diagnostic = [diagnostic, ...
        {'NADH_Phasor_G', 'NADH_Phasor_S', 'FAD_Phasor_G', 'FAD_Phasor_S'}];
end

% Endpoints added in December 2026 are analysed by the acquisition-aware
% statistics only. Keeping them out of the legacy panel leaves its variable
% set, seeded bootstrap stream and correction family unchanged.
diagnostic = [diagnostic, acquisitionAwareOnlyEndpoints()];
diagnostic = [diagnostic, {'TouchesImageBorder'}];
% Version 1.0.1: fit-quality fractions are diagnostics, never endpoints.
diagnostic = [diagnostic, {'NADH_X2_FracFail', 'FAD_X2_FracFail'}];
% Per-channel intensity and photon-count columns (December 2026 revision):
% kept in the canonical per-cell tables, but not compared between groups
% unless config.stats.includeChannelIntensityEndpoints is true. A
% configuration saved before this setting existed keeps the historical
% panel (see RESOLVEREPORTINGPOLICY).
policy = resolveReportingPolicy(config);
if ~policy.includeChannelIntensityEndpoints
    diagnostic = [diagnostic, channelIntensityEndpointNames(mode)];
end
if strcmp(mode, 'lowres') && ...
        ~config.stats.includeLegacyWithinImageOmiInInference
    diagnostic = [diagnostic, {'OMI_Index', 'OMI_WithinImageNormalized'}];
end

selected = setdiff(selected, diagnostic, 'stable');

end

function names = acquisitionAwareOnlyEndpoints()
names = {'ORR_RatioOfSums', 'MitoNetworkLength_perCellArea_um_inv', ...
    'MitoNetworkLength_perMitoArea_um_inv'};
end
