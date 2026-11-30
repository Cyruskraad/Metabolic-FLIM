classdef testPublicationFigure < matlab.unittest.TestCase
    %TESTPUBLICATIONFIGURE Tests for generatePublicationFigure.m
    %(2026-08-30 publication-polish addition).
    %
    %   Synthetic data only. Verifies a valid figure is produced without
    %   erroring, that the significance annotation appears when the
    %   passed-in stats say the comparison is significant, and that it is
    %   correctly absent when it isn't (or when no test was performed).

    methods (TestClassSetup)
        function addPaths(~)
            addPipelinePaths();
        end
    end

    methods (Test)

        function testProducesValidFigureHandle(testCase)
            rng(1);
            control = randn(1, 20) + 10;
            treatment = randn(1, 20) + 12;
            stats = struct('testsPerformed', false);

            fig = generatePublicationFigure(control, treatment, stats, 'ORR');
            testCase.addTeardown(@() close(fig));

            testCase.verifyClass(fig, 'matlab.ui.Figure');
            ax = findobj(fig, 'Type', 'axes');
            testCase.verifyNotEmpty(ax);
        end

        function testSignificanceAnnotationAppearsWhenSignificant(testCase)
            rng(2);
            control = randn(1, 20) + 10;
            treatment = randn(1, 20) + 15;
            stats = struct('testsPerformed', true, 'isSignificant', true, ...
                'significanceStars', '**', 'pValue', 0.003, 'testUsed', 'Student t-test');

            fig = generatePublicationFigure(control, treatment, stats, 'ORR');
            testCase.addTeardown(@() close(fig));

            ax = findobj(fig, 'Type', 'axes');
            txt = findobj(ax, 'Type', 'text');
            starsFound = any(arrayfun(@(t) strcmp(t.String, '**'), txt));
            testCase.verifyTrue(starsFound, ...
                'Expected a significance-stars text annotation on the axes.');
        end

        function testNoAnnotationWhenNotSignificant(testCase)
            rng(3);
            control = randn(1, 20) + 10;
            treatment = randn(1, 20) + 10.1;
            stats = struct('testsPerformed', true, 'isSignificant', false, ...
                'significanceStars', '', 'pValue', 0.8, 'testUsed', 'Student t-test');

            fig = generatePublicationFigure(control, treatment, stats, 'ORR');
            testCase.addTeardown(@() close(fig));

            ax = findobj(fig, 'Type', 'axes');
            txt = findobj(ax, 'Type', 'text');
            testCase.verifyEmpty(txt, ...
                'No significance annotation should be drawn when isSignificant is false.');
        end

        function testNoAnnotationWhenTestsNotPerformed(testCase)
            control = [5 5 5];
            treatment = [5 5 5];
            stats = struct('testsPerformed', false);

            fig = generatePublicationFigure(control, treatment, stats, 'ORR');
            testCase.addTeardown(@() close(fig));

            ax = findobj(fig, 'Type', 'axes');
            txt = findobj(ax, 'Type', 'text');
            testCase.verifyEmpty(txt);
        end

        function testHandlesEmptyStats(testCase)
            % Passing [] for stats must render fine, with no annotation.
            rng(4);
            control = randn(1, 15) + 5;
            treatment = randn(1, 15) + 5.5;

            fig = generatePublicationFigure(control, treatment, [], 'FLIRR1');
            testCase.addTeardown(@() close(fig));

            testCase.verifyClass(fig, 'matlab.ui.Figure');
        end

        function testCustomLabels(testCase)
            rng(5);
            control = randn(1, 10) + 1;
            treatment = randn(1, 10) + 2;
            stats = struct('testsPerformed', false);

            fig = generatePublicationFigure(control, treatment, stats, 'NADH_MetInd', ...
                'ControlLabel', 'Untreated', 'TreatmentLabel', 'DrugX', 'YLabel', 'Custom Y');
            testCase.addTeardown(@() close(fig));

            ax = findobj(fig, 'Type', 'axes');
            testCase.verifyEqual(ax.XTickLabel, {'Untreated'; 'DrugX'});
            testCase.verifyEqual(ax.YLabel.String, 'Custom Y');
        end

        function testJitterIsDeterministicAndDoesNotConsumeGlobalRng(testCase)
            control = 1:8;
            treatment = 11:18;
            stats = struct('testsPerformed', false);

            rng(1234);
            expectedNextRandom = rand();
            rng(1234);
            fig1 = generatePublicationFigure(control, treatment, stats, ...
                'Metric', 'JitterSeed', 77);
            testCase.addTeardown(@() close(fig1));
            observedNextRandom = rand();

            rng(9999);
            fig2 = generatePublicationFigure(control, treatment, stats, ...
                'Metric', 'JitterSeed', 77);
            testCase.addTeardown(@() close(fig2));

            x1 = collectScatterXData(fig1);
            x2 = collectScatterXData(fig2);
            testCase.verifyEqual(x1, x2, 'AbsTol', 0, ...
                'The same JitterSeed must reproduce identical point locations.');
            testCase.verifyEqual(observedNextRandom, expectedNextRandom, ...
                'AbsTol', 0, ...
                'Figure jitter must not consume or reset MATLAB''s global RNG.');
        end

    end

end

function x = collectScatterXData(fig)
scatterObjects = findobj(fig, 'Type', 'scatter');
x = sort(cell2mat(arrayfun(@(s) s.XData(:), scatterObjects, ...
    'UniformOutput', false)));
end
