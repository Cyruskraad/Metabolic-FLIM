function scientificConfig = stripFlimRuntimeConfig(config)
%STRIPFLIMRUNTIMECONFIG Remove non-scientific callbacks from saved config.
scientificConfig = config;
if isfield(scientificConfig, 'runtime')
    scientificConfig = rmfield(scientificConfig, 'runtime');
end
end
