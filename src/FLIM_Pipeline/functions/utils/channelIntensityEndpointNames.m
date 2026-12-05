function names = channelIntensityEndpointNames(mode)
%CHANNELINTENSITYENDPOINTNAMES Per-channel intensity and photon-count columns.
%
%   NAMES = CHANNELINTENSITYENDPOINTNAMES(MODE) lists the per-cell columns
%   that report one channel's fitted intensity (I_Sum) or photon count
%   (Events) rather than a lifetime, a fitted amplitude relation, a
%   two-channel ratio or a spatial measurement. MODE is 'lowres' or
%   'highres'.
%
%   These columns remain in the canonical per-cell tables (MainTable.mat,
%   CellNetworkTable.mat and .xlsx) because they are needed to reproduce
%   earlier runs and to audit the inputs. Unless
%   config.stats.includeChannelIntensityEndpoints is true, they are left
%   out of the statistics panels, the acquisition-aware statistics and the
%   group-summary workbooks. Two-channel derived measures (ORR, its ratio
%   of sums, NMI, FLIRR, colocalization coefficients) are not listed.
%
%   See also RESOLVEREPORTINGPOLICY, SELECTSTATISTICSVARIABLENAMES.

switch char(mode)
    case 'lowres'
        names = {'NADH_Intensity_au', 'FAD_Intensity_au', ...
            'NADH_Events_mean', 'FAD_Events_mean'};
    case 'highres'
        names = {'NADH_Perinuclear_intensity_au', 'NADH_Peripheral_intensity_au', ...
            'NADH_intensity_ZonalRatio_PeriNuc_to_Periph', ...
            'NADH_Mito_Perinuclear_intensity_au', 'NADH_Mito_Peripheral_intensity_au', ...
            'NADH_Mito_ZonalRatio', ...
            'NADH_Mito_EnrichmentRatio', 'FAD_Mito_EnrichmentRatio', ...
            'NADH_Events_mean', 'FAD_Events_mean'};
    otherwise
        error('channelIntensityEndpointNames:InvalidMode', ...
            'mode must be ''lowres'' or ''highres'' (got "%s").', char(mode));
end

end
