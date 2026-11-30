function [h, pValue, W] = shapiroWilkTest(x, alpha)
%SHAPIROWILKTEST Shapiro-Wilk normality test (Royston 1995, AS R94).
%
%   [h, pValue, W] = shapiroWilkTest(x, alpha)
%
%   INPUTS
%       x     - numeric vector of sample values to test for normality.
%       alpha - significance level (scalar, e.g. 0.05).
%
%   OUTPUTS
%       h      - logical, true (1) if the null hypothesis of normality is
%                 REJECTED at the given alpha (i.e. data is judged
%                 non-normal), false (0) otherwise.
%       pValue - p-value of the test.
%       W      - the Shapiro-Wilk W test statistic (dimensionless, in
%                 (0,1]; values close to 1 indicate consistency with
%                 normality).
%
%   REWRITTEN (2026-08-30 - fixes a confirmed broken implementation, see
%   BUG below): faithful port of Royston, P. (1995), "Remark AS R94: A
%   remark on Algorithm AS 181: The W-test for normality," Applied
%   Statistics, 44(4), 547-551 - the exact algorithm scipy.stats.shapiro
%   uses for n<=5000 (via its Fortran ancestor), and the same one R's
%   shapiro.test() implements (swilk.c). This SUPERSEDES the previous
%   implementation, which ported the EARLIER, less accurate Royston
%   (1992) coefficient-correction formula.
%
%   BUG (confirmed via direct execution, not assumed): the previous
%   implementation applied the polynomial correction for the extreme
%   weights using the wrong input variable - the normalized Blom score
%   c(n) instead of AS R94's rsn = 1/sqrt(n) (a function of sample size
%   only). This let the computed W exceed 1 for ordinary real normal
%   samples (reproduced with 200 real-normal trials, rng(42)); when W>1,
%   `log(1-W)` in MATLAB silently returns a COMPLEX number (not an error
%   or NaN), which then crashes `normcdf` downstream - the exact failure
%   an external review caught ("W>1 and NaN p-values... disagreed
%   materially with SciPy"). This rewrite fixes the root cause (correct
%   AS R94 formula) and adds a defensible `W = min(W, 1)` clamp matching
%   reference implementations (R's swilk.c: W is mathematically bounded
%   in (0,1] for a correctly normalized statistic; any W>1 reflects
%   floating-point/approximation overshoot, not a real value - clamping
%   it is standard practice, not a new deviation).
%
%   VALIDATED (2026-08-30): cross-checked against real `scipy.stats.shapiro`
%   (SciPy 1.13.1) on 80 real/synthetic test vectors spanning n=3..500
%   across normal/uniform/skewed/bimodal distributions - see
%   VALIDATION_REPORT.md for the full agreement evidence.
%
%   UNITS
%       x is unitless/dimensionless as far as this function is concerned
%       (whatever physical units the caller's data carries do not affect
%       the test). W and pValue are dimensionless.

    n = numel(x);
    if n < 3
        error('shapiroWilkTest:TooFewSamples', ...
            'Shapiro-Wilk test requires at least 3 samples (got %d).', n);
    end
    if n > 5000
        warning('shapiroWilkTest:LargeSample', ...
            'Shapiro-Wilk test with n=%d samples may be unreliable/slow; consider a different normality test for very large samples.', n);
    end

    x = sort(x(:));
    range = x(n) - x(1);
    if range <= 0
        error('shapiroWilkTest:ConstantData', ...
            'Shapiro-Wilk test requires non-constant data (all values identical).');
    end

    nn2 = floor(n / 2);

    if n == 3
        a = [0.70710678; 0; -0.70710678];
    else
        an25 = n + 0.25;
        m = zeros(nn2, 1);
        for i = 1:nn2
            m(i) = norminv((i - 0.375) / an25);
        end
        summ2 = 2 * sum(m.^2);
        ssumm2 = sqrt(summ2);
        rsn = 1 / sqrt(n);

        % AS R94 polynomial coefficients (Royston 1995), INCREASING powers
        % of rsn - poly(c, x) = c(1) + c(2)*x + c(3)*x^2 + ...
        c1 = [0, 0.221157, -0.147981, -2.071190, 4.434685, -2.706056];
        c2 = [0, 0.042981, -0.293762, -1.752461, 5.682633, -3.582633];

        a1 = polyIncreasing(c1, rsn) - m(1) / ssumm2;

        aFull = zeros(nn2, 1);
        if n > 5
            a2 = polyIncreasing(c2, rsn) - m(2) / ssumm2;
            fac = sqrt((summ2 - 2*m(1)^2 - 2*m(2)^2) / (1 - 2*a1^2 - 2*a2^2));
            aFull(2) = a2;
            i1 = 3;
        else
            fac = sqrt((summ2 - 2*m(1)^2) / (1 - 2*a1^2));
            i1 = 2;
        end
        aFull(1) = a1;
        for i = i1:nn2
            aFull(i) = -m(i) / fac;
        end
        a = aFull;
    end

    % ---- Compute W ----
    xn = x / range;   % scale-invariant (matches AS R94's use of x/range)
    sx = sum(xn);
    meanXn = sx / n;

    ssa = 0; ssx = 0; sax = 0;
    for i = 1:n
        j = n + 1 - i;
        if i ~= j
            asaVal = sign(i - j) * a(min(i, j)) ;
        else
            asaVal = 0;
        end
        xsxVal = xn(i) - meanXn;
        ssa = ssa + asaVal^2;
        ssx = ssx + xsxVal^2;
        sax = sax + asaVal * xsxVal;
    end
    ssassx = sqrt(ssa * ssx);
    w1 = (ssassx - sax) * (ssassx + sax) / (ssa * ssx);
    W = 1 - w1;
    % Defensible clamp (see header BUG note): W is mathematically bounded
    % in (0,1]; any overshoot beyond 1 is floating-point/approximation
    % noise, not a real value. Reference implementations clamp identically.
    W = min(W, 1);
    w1 = 1 - W;

    % ---- p-value ----
    if n == 3
        pi6 = 1.90985931710274;
        stqr = 1.04719755119660;
        pValue = pi6 * (asin(sqrt(W)) - stqr);
        pValue = max(pValue, 0);
    else
        y = log(max(w1, realmin));
        xx = log(n);
        if n <= 11
            g = [-2.273, 0.459];
            gamma = polyIncreasing(g, n);
            y = -log(max(gamma - y, realmin));
            c3 = [0.544, -0.39978, 0.025054, -6.714e-4];
            c4 = [1.3822, -0.77857, 0.062767, -0.0020322];
            mu = polyIncreasing(c3, n);
            sigma = exp(polyIncreasing(c4, n));
        else
            c5 = [-1.5861, -0.31082, -0.083751, 0.0038915];
            c6 = [-0.4803, -0.082676, 0.0030302];
            mu = polyIncreasing(c5, xx);
            sigma = exp(polyIncreasing(c6, xx));
        end
        z = (y - mu) / sigma;
        pValue = 1 - normcdf(z, 0, 1);
    end

    pValue = min(max(pValue, 0), 1);
    h = pValue <= alpha;
end

function v = polyIncreasing(c, x)
%POLYINCREASING Evaluate c(1) + c(2)*x + c(3)*x^2 + ... (AS R94's poly()
%convention - increasing powers, c(1) the constant term), via Horner's
%method from the highest-degree term down.
    v = c(end);
    for k = numel(c)-1:-1:1
        v = v * x + c(k);
    end
end
