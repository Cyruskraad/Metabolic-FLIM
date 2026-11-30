classdef testPhasorAnalysis < matlab.unittest.TestCase
    %TESTPHASORANALYSIS Tests for functions/phasor/ (derived phasor
    %(g,s) coordinates from existing bi-exponential fit parameters) -
    %synthetic data with hand-computable ground truth, always including a
    %negative control, matching this codebase's established testing
    %convention (see e.g. testClustering.m).

    methods (TestClassSetup)
        function addPaths(~)
            addPipelinePaths();
        end
    end

    methods (Test)

        %% --- 1. Single-exponential sanity check ---------------------------
        function testSingleExponentialLandsExactlyOnUniversalSemicircle(testCase)
            laserRepRateMHz = 80;
            tau1 = 2.5; % ns
            tau2 = 0; % irrelevant - aRel1=0 weights it out entirely
            aRel0 = 1;
            aRel1 = 0;

            [g, s] = computePhasorCoordinates(tau1, tau2, aRel0, aRel1, laserRepRateMHz);

            testCase.verifyEqual(s, sqrt(g * (1 - g)), 'AbsTol', 1e-12);
        end

        %% --- 2. Known reference point: omega*tau=1 -> g=s=0.5 --------------
        function testKnownReferencePointAtOmegaTauEqualsOne(testCase)
            % omega (rad/s) * tau (converted internally from the
            % documented ns input to seconds) must equal exactly 1 for
            % this standard phasor identity (g=s=0.5) to hold - tau1 here
            % is a genuinely physically real lifetime value (~1.6 ns at
            % 100 MHz), not a value reverse-engineered to match an
            % implementation quirk. This test caught a real ~1e9x
            % unit-conversion bug during real-data verification (an
            % EARLIER version of this test used the same tau1=1e9/omega
            % formula but the implementation being tested did NOT convert
            % ns->seconds internally, so it passed for the wrong reason -
            % see computePhasorCoordinates.m's own BUG FIX note. This
            % formula is correct only now that the implementation matches
            % it for the right reason, confirmed by the real low-res
            % face-validity check in VALIDATION_REPORT.md.)
            laserRepRateMHz = 100;
            omega = 2 * pi * laserRepRateMHz * 1e6;
            tau1 = 1e9 / omega; % ns, such that omega(rad/s) * tau1(ns)*1e-9(s/ns) = 1

            [g, s] = computePhasorCoordinates(tau1, 0, 1, 0, laserRepRateMHz);

            testCase.verifyEqual(g, 0.5, 'AbsTol', 1e-9);
            testCase.verifyEqual(s, 0.5, 'AbsTol', 1e-9);
        end

        function testReferenceLifetimeMarkersUseNanoseconds(testCase)
            % The plot API explicitly accepts reference lifetimes in ns.
            % At 100 MHz, this chosen lifetime gives omega*tau = 1 only
            % when the plotting path converts ns to seconds, so the marker
            % must land at the hand-computable universal-semicircle point
            % (g,s)=(0.5,0.5), not near the origin.
            laserRepRateMHz = 100;
            omega = 2 * pi * laserRepRateMHz * 1e6;
            referenceLifetime_ns = 1e9 / omega;

            [gRef, sRef] = computePhasorReferenceCoordinates( ...
                referenceLifetime_ns, laserRepRateMHz);

            testCase.verifyEqual(gRef, 0.5, 'AbsTol', 1e-12);
            testCase.verifyEqual(sRef, 0.5, 'AbsTol', 1e-12);
        end

        %% --- 3. Negative control: degenerate weighting collapses onto component 2 ---
        function testDegenerateWeightingCollapsesOntoComponent2(testCase)
            laserRepRateMHz = 80;
            tau1 = 0.4;
            tau2 = 3.4;
            aRel0 = 0;
            aRel1 = 1;

            [g, s] = computePhasorCoordinates(tau1, tau2, aRel0, aRel1, laserRepRateMHz);
            [gExpected, sExpected] = computePhasorCoordinates(tau2, tau2, 1, 0, laserRepRateMHz);

            testCase.verifyEqual(g, gExpected, 'AbsTol', 1e-12);
            testCase.verifyEqual(s, sExpected, 'AbsTol', 1e-12);
        end

        %% --- Regression guard for the real ns/seconds unit-mismatch bug ---
        function testRealisticLifetimesDoNotCollapseToOrigin(testCase)
            % Regression test for a real bug found via a disabled-vs-
            % enabled real-data verification run (not a synthetic unit
            % test): an earlier version multiplied omega (rad/s) directly
            % by tau in ns with no seconds conversion, driving g/s to
            % collapse to ~0 for every real cell. A physically realistic
            % NADH free-lifetime (~0.4 ns) at a realistic laser rate
            % (80 MHz) must land at a non-degenerate point well away from
            % the origin.
            [g, s] = computePhasorCoordinates(0.4, 3.4, 0.6, 0.4, 80);
            testCase.verifyGreaterThan(g, 0.5);
            testCase.verifyGreaterThan(s, 0.01);
        end

        function testVectorizedInputsMatchScalarLoop(testCase)
            laserRepRateMHz = 80;
            tau1 = [0.3, 0.5, 0.9];
            tau2 = [2.5, 3.0, 3.8];
            aRel0 = [0.6, 0.3, 0.8];
            aRel1 = [0.4, 0.7, 0.2];

            [g, s] = computePhasorCoordinates(tau1, tau2, aRel0, aRel1, laserRepRateMHz);

            gExpected = zeros(1, 3);
            sExpected = zeros(1, 3);
            for i = 1:3
                [gExpected(i), sExpected(i)] = computePhasorCoordinates(tau1(i), tau2(i), aRel0(i), aRel1(i), laserRepRateMHz);
            end
            testCase.verifyEqual(g, gExpected, 'AbsTol', 1e-12);
            testCase.verifyEqual(s, sExpected, 'AbsTol', 1e-12);
        end

        %% --- 4. Label-token parsing -----------------------------------------
        function testLabelTokenParsingMatches(testCase)
            pattern = '(\d+)\s*MHz';
            [rateMHz, matched] = parseLaserRepRateFromLabel('Control_4th PD2_80 MHz_1', pattern);
            testCase.verifyTrue(matched);
            testCase.verifyEqual(rateMHz, 80);
        end

        function testLabelTokenParsingNoMatch(testCase)
            pattern = '(\d+)\s*MHz';
            [rateMHz, matched] = parseLaserRepRateFromLabel('Ctrl-PD1-50%-00h_1', pattern);
            testCase.verifyFalse(matched);
            testCase.verifyTrue(isnan(rateMHz));
        end

        function testResolveLaserRepRateFallsBackAndWarns(testCase)
            config = getDefaultConfig();
            config.phasor.laserRepRateSource = 'labelToken';
            config.phasor.laserRepRateMHz = 40;
            config.phasor.laserRepRateLabelPattern = '(\d+)\s*MHz';

            testCase.verifyWarning(@() verifyFallback(config), 'processLowResSample:LaserRateFallback');

            function verifyFallback(cfg)
                [rateMHz, warningMsg] = resolveLaserRepRateForSample('Ctrl-PD1-50%-00h_1', cfg);
                testCase.verifyEqual(rateMHz, 40);
                testCase.verifyNotEmpty(warningMsg);
                warning('processLowResSample:LaserRateFallback', '%s', warningMsg);
            end
        end

        function testResolveLaserRepRateErrorsWhenUnresolvable(testCase)
            config = getDefaultConfig();
            config.phasor.laserRepRateSource = 'config';
            config.phasor.laserRepRateMHz = [];

            testCase.verifyError(@() resolveLaserRepRateForSample('anything', config), ...
                'resolveLaserRepRateForSample:NoRateAvailable');
        end

        %% --- runPhasorAnalysis orchestrator (synthetic highres-shaped table) ---
        function testRunPhasorAnalysisProducesExpectedArtifacts(testCase)
            import matlab.unittest.fixtures.TemporaryFolderFixture
            fixture = testCase.applyFixture(TemporaryFolderFixture);
            outputRoot = fixture.Folder;

            config = getDefaultConfig();
            config.phasor.laserRepRateMHz = 80;

            cellNetworkTable = table();
            cellNetworkTable.CellID = string({'c1'; 'c2'; 'c3'; 'c4'});
            cellNetworkTable.ImageLabel = string({'img1'; 'img1'; 'img2'; 'img2'});
            [g1, s1] = computePhasorCoordinates(0.4, 3.0, 0.7, 0.3, 80);
            [g2, s2] = computePhasorCoordinates(0.5, 2.8, 0.6, 0.4, 80);
            cellNetworkTable.NADH_Phasor_G = [g1; g2; g1; g2];
            cellNetworkTable.NADH_Phasor_S = [s1; s2; s1; s2];
            cellNetworkTable.FAD_Phasor_G = [g2; g1; g2; g1];
            cellNetworkTable.FAD_Phasor_S = [s2; s1; s2; s1];
            groupIDs = {'Ctrl'; 'Ctrl'; 'PBM'; 'PBM'};

            runPhasorAnalysis(cellNetworkTable, 'highres', groupIDs, config, outputRoot);

            testCase.verifyTrue(isfile(fullfile(outputRoot, 'PhasorCoordinates.mat')));
            testCase.verifyTrue(isfile(fullfile(outputRoot, 'PhasorCoordinates.xlsx')));
            testCase.verifyTrue(isfile(fullfile(outputRoot, 'PhasorPlot_NADH_highres.tiff')));
            testCase.verifyTrue(isfile(fullfile(outputRoot, 'PhasorPlot_FAD_highres.tiff')));

            loaded = load(fullfile(outputRoot, 'PhasorCoordinates.mat'));
            testCase.verifyEqual(height(loaded.phasorNADH), 4);
            testCase.verifyEqual(height(loaded.phasorFAD), 4);
        end

        function testRunPhasorAnalysisErrorsWhenColumnsMissing(testCase)
            config = getDefaultConfig();
            cellNetworkTable = table();
            cellNetworkTable.CellID = string({'c1'});
            cellNetworkTable.ImageLabel = string({'img1'});

            testCase.verifyError(@() runPhasorAnalysis(cellNetworkTable, 'highres', {'Ctrl'}, config, tempdir), ...
                'runPhasorAnalysis:PhasorColumnsMissing');
        end

    end

end
