classdef testReportingPolicy < matlab.unittest.TestCase
    %TESTREPORTINGPOLICY December 2026 display and reporting defaults.
    %
    %   New configurations draw saved overlays from lifetime maps and masks
    %   and keep per-channel intensity and photon-count columns out of the
    %   statistics panels. Configurations saved before these settings
    %   existed keep the historical behaviour.

    methods (TestClassSetup)
        function addPaths(~)
            addPipelinePaths();
        end
    end

    methods (Test)
        function testLifetimeOverlaysKeepReadableLabelsWithLightTextDefaults(testCase)
            oldText = get(groot, 'defaultTextColor');
            oldX = get(groot, 'defaultAxesXColor');
            oldY = get(groot, 'defaultAxesYColor');
            testCase.addTeardown(@() set(groot, 'defaultTextColor', oldText, ...
                'defaultAxesXColor', oldX, 'defaultAxesYColor', oldY));
            set(groot, 'defaultTextColor', [0.9 0.9 0.9], ...
                'defaultAxesXColor', [0.9 0.9 0.9], 'defaultAxesYColor', [0.9 0.9 0.9]);
            labels = zeros(40); labels(5:30, 5:30) = 1;
            masks = struct('cellLabels', labels, 'nucleus', labels == 1, 'mito', labels == 1);
            policy = resolveReportingPolicy(getDefaultConfig());
            low = renderLifetimeMaskFigure(ones(40), masks, 'field', 3.33, 'lowres', policy);
            high = renderLifetimeMaskFigure(ones(40), masks, 'field', 0.4, 'highres', policy);
            testCase.addTeardown(@() close(low));
            testCase.addTeardown(@() close(high));
            lowAxes = findobj(low, 'Type', 'Axes');
            highAxes = findobj(high, 'Type', 'Axes');
            lowBar = findobj(low, 'Type', 'ColorBar');
            highBar = findobj(high, 'Type', 'ColorBar');
            testCase.verifyEqual(lowAxes.Title.Color, [0 0 0]);
            testCase.verifyEqual(lowBar.Color, [0 0 0]);
            testCase.verifyEqual(lowBar.Label.Color, [0 0 0]);
            testCase.verifyEqual(highBar.Color, [0 0 0]);
            testCase.verifyEqual(highBar.Label.Color, [0 0 0]);
            testCase.verifyEqual(highAxes(1).Title.Color, [0 0 0]);
            testCase.verifyEqual(highAxes(2).Title.Color, [0 0 0]);
            labelsText = arrayfun(@(a) string(a.XLabel.String), highAxes, 'UniformOutput', false);
            legendIndex = find(contains([labelsText{:}], 'cell outline'));
            testCase.assertNumElements(legendIndex, 1);
            testCase.verifyEqual(highAxes(legendIndex).XLabel.Color, [0 0 0]);
        end

        function testNeutralOmiColorbarKeepsReadableLabelsWithLightDefaults(testCase)
            oldText = get(groot, 'defaultTextColor');
            oldX = get(groot, 'defaultAxesXColor');
            oldY = get(groot, 'defaultAxesYColor');
            testCase.addTeardown(@() set(groot, 'defaultTextColor', oldText, ...
                'defaultAxesXColor', oldX, 'defaultAxesYColor', oldY));
            set(groot, 'defaultTextColor', [0.9 0.9 0.9], ...
                'defaultAxesXColor', [0.9 0.9 0.9], 'defaultAxesYColor', [0.9 0.9 0.9]);
            labels = zeros(40); labels(5:30, 5:30) = 1;
            fig = generateOMIOverlay(labels, 1.2, [], [], 3.33, 20, 'neutral');
            testCase.addTeardown(@() close(fig));
            cb = findobj(fig, 'Type', 'ColorBar');
            testCase.verifyEqual(cb.Color, [0 0 0]);
            testCase.verifyEqual(cb.Label.Color, [0 0 0]);
        end

        function testDefaultsUseLifetimeViewsAndExcludeChannelIntensity(testCase)
            policy = resolveReportingPolicy(getDefaultConfig());
            testCase.verifyFalse(policy.channelIntensityViews);
            testCase.verifyFalse(policy.includeChannelIntensityEndpoints);
            testCase.verifyEqual(policy.lifetimeRange_ns, [0.5 1.5]);
            testCase.verifyEqual(policy.lifetimeColormap, 'parula');
        end

        function testConfigurationWithoutNewFieldsKeepsHistoricalBehaviour(testCase)
            config = getDefaultConfig();
            config = rmfield(config, 'display');
            config.stats = rmfield(config.stats, 'includeChannelIntensityEndpoints');
            policy = resolveReportingPolicy(config);
            testCase.verifyTrue(policy.channelIntensityViews);
            testCase.verifyTrue(policy.includeChannelIntensityEndpoints);
        end

        function testDefaultPanelOmitsLowResChannelIntensity(testCase)
            config = getDefaultConfig();
            names = {'ORR', 'NADH_Intensity_au', 'FAD_Intensity_au', 'NADH_MetInd', ...
                'TauAvAmp_NADH', 'FLIRR1', 'NADH_X2'};
            selected = selectStatisticsVariableNames(names, 'lowres', config);
            testCase.verifyEqual(selected, {'ORR', 'NADH_MetInd', 'TauAvAmp_NADH', 'FLIRR1', 'NADH_X2'});
        end

        function testHistoricalPanelRestoredByExplicitSetting(testCase)
            config = getDefaultConfig();
            config.stats.includeChannelIntensityEndpoints = true;
            names = {'ORR', 'NADH_Intensity_au', 'FAD_Intensity_au'};
            selected = selectStatisticsVariableNames(names, 'lowres', config);
            testCase.verifyEqual(selected, names);
        end

        function testDefaultPanelOmitsHighResChannelIntensity(testCase)
            config = getDefaultConfig();
            names = {'NADH_Lifetime_Avg_Cyto_ns', 'NADH_Perinuclear_intensity_au', ...
                'NADH_Peripheral_lifetime_ns', 'NADH_Mito_EnrichmentRatio', ...
                'NADH_intensity_ZonalRatio_PeriNuc_to_Periph', 'MitoNetworkLength_um', ...
                'NADH_FAD_PearsonCorrelation'};
            selected = selectStatisticsVariableNames(names, 'highres', config);
            testCase.verifyEqual(selected, {'NADH_Lifetime_Avg_Cyto_ns', ...
                'NADH_Peripheral_lifetime_ns', 'MitoNetworkLength_um', 'NADH_FAD_PearsonCorrelation'});
        end

        function testPhotonCountQcColumnsNeverEnterDefaultPanel(testCase)
            config = getDefaultConfig();
            config.qc.enabled = true;
            names = {'ORR', 'NADH_Events_mean', 'FAD_Events_mean'};
            testCase.verifyEqual(selectStatisticsVariableNames(names, 'lowres', config), {'ORR'});
        end

        function testValidationRejectsBadDisplaySettings(testCase)
            base = getDefaultConfig();
            base.datasetRoot = tempdir;
            testCase.verifyWarningFree(@() validateConfiguration(base));
            config = base;
            config.display.lifetimeRange_ns = [1.5 0.5];
            testCase.verifyError(@() validateConfiguration(config), 'validateConfiguration:InvalidDisplay');
            config = base;
            config.display.lifetimeColormap = 'rainbow';
            testCase.verifyError(@() validateConfiguration(config), 'validateConfiguration:InvalidDisplay');
            config = base;
            config.stats.includeChannelIntensityEndpoints = 'yes';
            testCase.verifyError(@() validateConfiguration(config), 'validateConfiguration:InvalidLogicalScalar');
        end

        function testLowResLifetimeFigureDrawsNoIntensityAndCountsEdgeCells(testCase)
            labels = zeros(40, 40);
            labels(5:12, 5:12) = 1;          % interior cell
            labels(1:6, 30:38) = 2;          % touches the top edge
            tau = 1.0 * ones(40, 40);
            tau(labels == 2) = 1.4;
            policy = resolveReportingPolicy(getDefaultConfig());
            [fig, info] = renderLifetimeMaskFigure(tau, struct('cellLabels', labels), ...
                'Synthetic_A', 3.3333, 'lowres', policy);
            testCase.addTeardown(@() close(fig));
            testCase.verifyEqual(info.nCells, 2);
            testCase.verifyEqual(info.nEdgeCells, 1);
            testCase.verifyEqual(info.masks, {'cell'});
            testCase.verifyEqual(info.lifetimeRange_ns, [0.5 1.5]);
            cb = findobj(fig, 'Type', 'ColorBar');
            testCase.verifyNumElements(cb, 1);
            testCase.verifySubstring(cb.Label.String, 'tau_{Av,Amp}');
            img = findobj(fig, 'Type', 'Image');
            rgb = img(1).CData;
            outside = repmat(labels == 0, 1, 1, 3);
            outside(1, :, :) = false; outside(end, :, :) = false;
            testCase.verifyLessThan(max(abs(rgb(outside) - 0.12)), 1e-12, ...
                'Pixels outside cells must be the neutral background, not an image.');
        end

        function testLowResLifetimeFigureKeepsItsSize(testCase)
            % imshow shrinks a new figure to the image's native size; the saved
            % Large_FOV overlay must not fall below the data resolution.
            labels = zeros(300, 300);
            labels(100:110, 100:110) = 1;
            policy = resolveReportingPolicy(getDefaultConfig());
            fig = renderLifetimeMaskFigure(ones(300, 300), struct('cellLabels', labels), ...
                'Synthetic_LF', 100 / 30, 'lowres', policy);
            testCase.addTeardown(@() close(fig));
            testCase.verifyGreaterThanOrEqual(fig.Position(3:4), [900 720]);
            ax = findobj(fig, 'Type', 'Axes');
            ax.Units = 'pixels';
            testCase.verifyGreaterThanOrEqual(min(ax.Position(3:4)), 300, ...
                'The image axes must hold at least one screen pixel per data pixel.');
        end

        function testHighResLifetimeFigureListsMasks(testCase)
            labels = zeros(50, 50);
            labels(10:40, 10:40) = 1;
            nucleus = false(50, 50); nucleus(20:28, 20:28) = true;
            mito = false(50, 50); mito(12:14, 12:38) = true;
            policy = resolveReportingPolicy(getDefaultConfig());
            [fig, info] = renderLifetimeMaskFigure(ones(50, 50), struct('cellLabels', labels, ...
                'nucleus', nucleus, 'mito', mito), 'Synthetic_HR', 0.4, 'highres', policy);
            testCase.addTeardown(@() close(fig));
            testCase.verifyEqual(info.masks, {'cell', 'nucleus', 'mitochondria'});
            testCase.verifyNumElements(info.panels, 2);
            testCase.verifyNumElements(findobj(fig, 'Type', 'Axes'), 2);
        end

        function testOrrOverlayNeutralBackgroundIgnoresIntensity(testCase)
            labels = zeros(20, 20); labels(5:15, 5:15) = 1;
            orr = 2 * ones(20, 20);
            rgb = generatePseudocolorOverlay(orr, [], labels, [1 3]);
            testCase.verifySize(rgb, [40 40 3]);
            outsideMask = imresize(labels == 0, 2, 'nearest');
            value = max(rgb, [], 3);
            % HSV value = brightness x 1.1 (the original renderer's gain).
            testCase.verifyLessThan(max(abs(value(outsideMask) - 0.15 * 1.1)), 1e-12);
        end

        function testOmiOverlayNeutralModeNeedsNoIntensity(testCase)
            labels = zeros(20, 20); labels(3:8, 3:8) = 1; labels(12:18, 12:18) = 2;
            fig = generateOMIOverlay(labels, [0.2 0.8], [], [], 3.3, 20, 'neutral');
            testCase.verifyEqual(char(fig.Visible), 'off', ...
                'The default OMI figure is built off screen at a fixed size.');
            testCase.verifyEqual(fig.Position(3:4), [900 760]);
            testCase.addTeardown(@() close(fig));
            testCase.verifyNotEmpty(findobj(fig, 'Type', 'Image'));
            testCase.verifyError(@() generateOMIOverlay(labels, [0.2 0.8], [], [], 3.3, 20), ...
                'generateOMIOverlay:MissingBackgroundImage');
            testCase.verifyError(@() generateOMIOverlay(labels, [0.2 0.8], [], [], 3.3, 20, 'other'), ...
                'generateOMIOverlay:InvalidBackgroundMode');
        end

        function testChannelIntensityListsAreDisjointFromDerivedMeasures(testCase)
            derived = {'ORR', 'ORR_RatioOfSums', 'NADH_MetInd', 'FLIRR1', 'FLIRR2', ...
                'NADHMetabolicIndex_Cyto', 'FLIRR_Cyto', 'NADH_FAD_PearsonCorrelation'};
            testCase.verifyEmpty(intersect(derived, channelIntensityEndpointNames('lowres')));
            testCase.verifyEmpty(intersect(derived, channelIntensityEndpointNames('highres')));
            testCase.verifyError(@() channelIntensityEndpointNames('other'), ...
                'channelIntensityEndpointNames:InvalidMode');
        end
    end
end
