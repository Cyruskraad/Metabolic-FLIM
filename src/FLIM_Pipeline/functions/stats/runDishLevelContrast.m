function result = runDishLevelContrast(values, acquisitionIDs, dishIDs, isTreatment, options)
%RUNDISHLEVELCONTRAST Treatment-minus-control contrast with the dish (or
%other unit of treatment assignment) as the experimental unit.
%
%   result = runDishLevelContrast(values, acquisitionIDs, dishIDs, isTreatment)
%   result = runDishLevelContrast(..., options)
%
%   When treatment is assigned to dishes and several fields (acquisitions)
%   are imaged per dish, fields of one dish share its preparation, so the
%   dish, not the cell or the field, is the independent unit. This function
%   summarises cells -> field median -> dish mean of field medians and
%   compares dish means between arms with a two-sample t-test with pooled
%   variance (df = dC + dT - 2). It needs at least options.minDishesPerArm
%   dishes in each arm; with a single dish in an arm, treatment is
%   confounded with that dish and no test is reported.
%
%   As a cross-check it fits value ~ 1 + treatment + (1|dish) +
%   (1|acquisition) by REML with Satterthwaite degrees of freedom. With very
%   few dishes the dish variance is often estimated at zero; the model then
%   reproduces the field-level answer, so nestedDishVarianceAtBoundary is
%   reported and the dish-mean test should be read as the conservative
%   summary.
%
%   INPUTS
%     values          numeric vector, one value per cell (NaN/Inf ignored)
%     acquisitionIDs  string/cellstr/categorical, field of each cell
%     dishIDs         string/cellstr/categorical, dish of each cell; dish
%                     labels must be unique across arms (for example
%                     "<group>/<dish token>")
%     isTreatment     logical vector, true for treatment cells
%     options         optional struct:
%        .alpha             default 0.05
%        .minDishesPerArm   default 2
%        .fitNestedModel    default true
%
%   OUTPUT struct with fields
%     status ('ok' | 'single_dish_in_arm' | 'insufficient_dishes'),
%     nDishesControl, nDishesTreatment, nFieldsControl, nFieldsTreatment,
%     dishLabelsControl, dishLabelsTreatment, dishMeansControl,
%     dishMeansTreatment, fieldsPerDishControl, fieldsPerDishTreatment,
%     dishEstimate (PBM minus control mean of dish means), dishSE, dishDF,
%     dishT, dishP, dishCI (1x2),
%     nestedStatus, nestedEstimate, nestedSE, nestedDF, nestedP, nestedCI,
%     nestedDishSD, nestedDishVarianceAtBoundary, nestedMessage (a fitlme
%     warning, such as a nearly perfect fit, recorded instead of printed),
%     message.
%
%   Errors: runDishLevelContrast:SizeMismatch,
%   runDishLevelContrast:AcquisitionInSeveralDishes,
%   runDishLevelContrast:MixedDish (a dish containing both arms).
%
%   See also RUNACQUISITIONAWARECONTRAST, RUNACQUISITIONAWARESTATISTICS.

if nargin < 5 || isempty(options)
    options = struct();
end
alpha = getFieldOr(options, 'alpha', 0.05);
minDishes = getFieldOr(options, 'minDishesPerArm', 2);
fitNested = getFieldOr(options, 'fitNestedModel', true);

values = double(values(:));
acq = string(acquisitionIDs(:));
dish = string(dishIDs(:));
isTreatment = logical(isTreatment(:));
if numel(acq) ~= numel(values) || numel(dish) ~= numel(values) || numel(isTreatment) ~= numel(values)
    error('runDishLevelContrast:SizeMismatch', ...
        'values, acquisitionIDs, dishIDs and isTreatment must have the same length.');
end
keep = isfinite(values) & ~ismissing(acq) & ~ismissing(dish);
values = values(keep); acq = acq(keep); dish = dish(keep); isTreatment = isTreatment(keep);

result = emptyResult();

% ---- structure checks ----
[uAcq, ~, acqIdx] = unique(acq);
acqDish = strings(numel(uAcq), 1);
acqTrt = false(numel(uAcq), 1);
acqMedian = NaN(numel(uAcq), 1);
for a = 1:numel(uAcq)
    in = acqIdx == a;
    d = unique(dish(in));
    if numel(d) > 1
        error('runDishLevelContrast:AcquisitionInSeveralDishes', ...
            'Acquisition "%s" is assigned to %d dishes.', uAcq(a), numel(d));
    end
    acqDish(a) = d;
    acqTrt(a) = any(isTreatment(in));
    acqMedian(a) = median(values(in));
end
[uDish, ~, dishIdx] = unique(acqDish);
dishTrt = false(numel(uDish), 1);
dishMean = NaN(numel(uDish), 1);
dishFields = zeros(numel(uDish), 1);
for d = 1:numel(uDish)
    in = dishIdx == d;
    arms = unique(acqTrt(in));
    if numel(arms) > 1
        error('runDishLevelContrast:MixedDish', 'Dish "%s" contains both arms.', uDish(d));
    end
    dishTrt(d) = arms;
    dishMean(d) = mean(acqMedian(in));
    dishFields(d) = nnz(in);
end
c = ~dishTrt;
t = dishTrt;
result.nDishesControl = nnz(c);
result.nDishesTreatment = nnz(t);
result.nFieldsControl = sum(dishFields(c));
result.nFieldsTreatment = sum(dishFields(t));
result.dishLabelsControl = uDish(c)';
result.dishLabelsTreatment = uDish(t)';
result.dishMeansControl = dishMean(c)';
result.dishMeansTreatment = dishMean(t)';
result.fieldsPerDishControl = dishFields(c)';
result.fieldsPerDishTreatment = dishFields(t)';

if result.nDishesControl == 0 || result.nDishesTreatment == 0
    result.status = 'insufficient_dishes';
    result.message = 'An arm has no dish with finite values.';
    return;
end
result.dishEstimate = mean(dishMean(t)) - mean(dishMean(c));
if result.nDishesControl < minDishes || result.nDishesTreatment < minDishes
    result.status = 'single_dish_in_arm';
    result.message = sprintf(['%d control and %d treatment dish(es): treatment is confounded with ' ...
        'dish, so no dish-level test is reported.'], result.nDishesControl, result.nDishesTreatment);
    return;
end

% ---- two-sample t-test on dish means, pooled variance ----
nC = result.nDishesControl;
nT = result.nDishesTreatment;
df = nC + nT - 2;
sp2 = ((nC - 1) * var(dishMean(c)) + (nT - 1) * var(dishMean(t))) / df;
se = sqrt(sp2 * (1 / nC + 1 / nT));
result.dishSE = se;
result.dishDF = df;
if se > 0
    result.dishT = result.dishEstimate / se;
    result.dishP = 2 * tcdf(-abs(result.dishT), df);
    half = tinv(1 - alpha / 2, df) * se;
    result.dishCI = result.dishEstimate + [-half, half];
end
result.status = 'ok';

% ---- nested mixed model cross-check ----
if ~fitNested
    result.nestedStatus = 'not_run';
    return;
end
if all(values == values(1))
    result.nestedStatus = 'constant';   % nothing to fit; see runAcquisitionAwareContrast
    return;
end
try
    tbl = table(values, double(isTreatment), categorical(dish), categorical(acq), ...
        'VariableNames', {'y', 'treatment', 'dish', 'acquisition'});
    [lme, fitWarning] = fitMixedModelQuietly(tbl, 'y ~ 1 + treatment + (1|dish) + (1|acquisition)');
    [~, ~, stats] = fixedEffects(lme, 'DFMethod', 'satterthwaite', 'Alpha', alpha);
    idx = strcmp(stats.Name, 'treatment');
    result.nestedEstimate = stats.Estimate(idx);
    result.nestedSE = stats.SE(idx);
    result.nestedDF = stats.DF(idx);
    result.nestedP = stats.pValue(idx);
    result.nestedCI = [stats.Lower(idx), stats.Upper(idx)];
    [psi, mse, covStats] = covarianceParameters(lme);
    % psi follows the grouping variables in the order of covStats (the last
    % covStats entry is the residual).
    names = cellfun(@(s) char(strtrim(string(s.Group(1, :)))), covStats(1:numel(psi)), 'UniformOutput', false);
    dishVar = psi{strcmp(names, 'dish')};
    acqVar = psi{strcmp(names, 'acquisition')};
    result.nestedDishSD = sqrt(dishVar);
    total = dishVar + acqVar + mse;
    result.nestedDishVarianceAtBoundary = total > 0 && dishVar <= 1e-8 * total;
    result.nestedStatus = 'ok';
    if ~isempty(fitWarning)
        result.nestedMessage = ['fitlme warning: ' fitWarning];
    end
catch ME
    result.nestedStatus = 'fit_failed';
    result.message = string(ME.message);
end
end

function r = emptyResult()
r = struct('status', 'insufficient_dishes', 'nDishesControl', 0, 'nDishesTreatment', 0, ...
    'nFieldsControl', 0, 'nFieldsTreatment', 0, ...
    'dishLabelsControl', strings(1, 0), 'dishLabelsTreatment', strings(1, 0), ...
    'dishMeansControl', zeros(1, 0), 'dishMeansTreatment', zeros(1, 0), ...
    'fieldsPerDishControl', zeros(1, 0), 'fieldsPerDishTreatment', zeros(1, 0), ...
    'dishEstimate', NaN, 'dishSE', NaN, 'dishDF', NaN, 'dishT', NaN, 'dishP', NaN, 'dishCI', [NaN NaN], ...
    'nestedStatus', 'not_run', 'nestedEstimate', NaN, 'nestedSE', NaN, 'nestedDF', NaN, ...
    'nestedP', NaN, 'nestedCI', [NaN NaN], 'nestedDishSD', NaN, 'nestedDishVarianceAtBoundary', false, ...
    'nestedMessage', "", 'message', "");
end

function value = getFieldOr(s, name, default)
if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
    value = s.(name);
else
    value = default;
end
end
