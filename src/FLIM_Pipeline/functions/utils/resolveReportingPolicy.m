function policy = resolveReportingPolicy(config)
%RESOLVEREPORTINGPOLICY Display and reporting choices for one run.
%
%   POLICY = RESOLVEREPORTINGPOLICY(CONFIG) returns a struct with
%
%     channelIntensityViews            - logical. true renders the per-channel
%                                        photon-count (Events) image as the
%                                        background of saved overlays, as
%                                        runs before December 2026 did.
%                                        false (the getDefaultConfig default)
%                                        renders lifetime maps and masks.
%     includeChannelIntensityEndpoints - logical. true keeps per-channel
%                                        intensity and photon-count columns
%                                        in the statistics panels and the
%                                        group-summary workbooks. false (the
%                                        default) keeps them only in the
%                                        canonical per-cell tables.
%     lifetimeRange_ns                 - [low high] display range for the
%                                        NAD(P)H amplitude-weighted lifetime.
%     lifetimeColormap                 - colormap name for lifetime maps.
%
%   A configuration saved before these settings existed has no
%   config.display field and no stats.includeChannelIntensityEndpoints
%   field. Such a configuration resolves to the historical behaviour, so
%   replaying an older run's saved configuration reproduces its outputs.
%   New configurations from GETDEFAULTCONFIG carry the new defaults.
%
%   See also GETDEFAULTCONFIG, CHANNELINTENSITYENDPOINTNAMES,
%   RENDERLIFETIMEMASKFIGURE.

policy = struct( ...
    'channelIntensityViews', true, ...
    'includeChannelIntensityEndpoints', true, ...
    'lifetimeRange_ns', [0.5 1.5], ...
    'lifetimeColormap', 'parula');

if isfield(config, 'display') && isstruct(config.display)
    d = config.display;
    if isfield(d, 'channelIntensityViews')
        policy.channelIntensityViews = logical(d.channelIntensityViews);
    else
        policy.channelIntensityViews = false;
    end
    if isfield(d, 'lifetimeRange_ns') && ~isempty(d.lifetimeRange_ns)
        policy.lifetimeRange_ns = double(d.lifetimeRange_ns(:)');
    end
    if isfield(d, 'lifetimeColormap') && ~isempty(d.lifetimeColormap)
        policy.lifetimeColormap = char(d.lifetimeColormap);
    end
end

if isfield(config, 'stats') && isfield(config.stats, 'includeChannelIntensityEndpoints')
    policy.includeChannelIntensityEndpoints = logical(config.stats.includeChannelIntensityEndpoints);
end

end
