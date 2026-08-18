function result = assessPinhoFlutterOrderConvergence(baseCfg, orders, options)
%ASSESSPINHOFLUTTERORDERCONVERGENCE Audit flutter across nested Ritz orders.
% orders is an n-by-2 array [mMax,nMax].  All models use one common
% quadrature rule so that a matrix-level nesting check is meaningful.
% A critical pressure is marked trusted only after the requested number
% of consecutive order increments satisfy BOTH pressure and frequency
% tolerances.

if nargin < 3
    options = struct();
end
validateattributes(orders, {'numeric'}, ...
    {'2d', 'real', 'finite', 'integer', 'positive'});
if size(orders, 2) ~= 2 || size(orders, 1) < 2
    error("assessPinhoFlutterOrderConvergence:orders", ...
        "orders must contain at least two [mMax,nMax] rows.");
end
if any(diff(orders(:, 1)) < 0) || any(diff(orders(:, 2)) < 0) ...
        || any(all(diff(orders, 1, 1) == 0, 2))
    error("assessPinhoFlutterOrderConvergence:notNested", ...
        "Ritz orders must increase monotonically and change on every row.");
end

formulation = lower(string(readOption(options, ...
    "formulation", "threeField")));
analysisKind = lower(string(readOption(options, ...
    "analysis", "auto")));
lambdaTolerance = readOption(options, ...
    "relativeLambdaTolerance", 0.02);
frequencyTolerance = readOption(options, ...
    "relativeFrequencyTolerance", 0.02);
requiredConsecutive = readOption(options, "requiredConsecutive", 2);
nestingTolerance = readOption(options, "nestingTolerance", 1.0e-10);
pairGapTolerance = readOption(options, ...
    "nearDegeneratePairTolerance", 2.0e-3);
sensitivityThreshold = readOption(options, ...
    "sensitivityChangeThreshold", 0.20);
keepModels = logical(readOption(options, "keepModels", false));
searchOptions = readOption(options, "search", struct());

validateattributes(lambdaTolerance, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'nonnegative'});
validateattributes(frequencyTolerance, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'nonnegative'});
validateattributes(requiredConsecutive, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'integer', 'positive'});
if requiredConsecutive > size(orders, 1)-1
    error("assessPinhoFlutterOrderConvergence:requiredConsecutive", ...
        "requiredConsecutive cannot exceed the number of order increments.");
end
if ~ismember(formulation, ["threefield", "fsdt"])
    error("assessPinhoFlutterOrderConvergence:formulation", ...
        "formulation must be 'threeField' or 'FSDT'.");
end
if ~ismember(analysisKind, ["auto", "undeformed", "continued"])
    error("assessPinhoFlutterOrderConvergence:analysis", ...
        "analysis must be 'auto', 'undeformed', or 'continued'.");
end

commonNx = readOption(options, "quadratureNx", ...
    max(baseCfg.quad.nx, 2*max(orders(:, 1))+4));
commonNy = readOption(options, "quadratureNy", ...
    max(baseCfg.quad.ny, 2*max(orders(:, 2))+4));

nOrder = size(orders, 1);
models = cell(nOrder, 1);
criticalResults = cell(nOrder, 1);
lambda = nan(nOrder, 1);
flutterFrequency = nan(nOrder, 1);
dominantWM = nan(nOrder, 1);
dominantWN = nan(nOrder, 1);
dryPairFrequency1 = nan(nOrder, 1);
dryPairFrequency2 = nan(nOrder, 1);
relativeDryPairGap = nan(nOrder, 1);
rawMassRcond = nan(nOrder, 1);
scaledMassRcond = nan(nOrder, 1);
retainedRank = nan(nOrder, 1);
originalRank = nan(nOrder, 1);
quadraticResidual = nan(nOrder, 1);

for orderId = 1:nOrder
    cfg = baseCfg;
    cfg.ritz.mMax = orders(orderId, 1);
    cfg.ritz.nMax = orders(orderId, 2);
    cfg.quad.nx = commonNx;
    cfg.quad.ny = commonNy;
    cfg.nonlinear.precomputeTensors = false;
    if formulation == "fsdt"
        model = buildAzzouzFSDTRitzModel(cfg);
    else
        model = buildCurvedPanelModel(cfg);
    end
    models{orderId} = model;

    oneAnalysis = analysisKind;
    if oneAnalysis == "auto"
        loadScale = max(1.0, norm(model.Ks, "fro"));
        if norm(model.Fstatic) <= 1.0e-10*loadScale
            oneAnalysis = "undeformed";
        else
            oneAnalysis = "continued";
        end
    end
    if oneAnalysis == "undeformed"
        critical = findPinhoUndeformedCriticalLambda(model, searchOptions);
        omega = critical.flutterCircularFrequency;
        massDiagnostics = critical.massConditioning;
        residual = critical.relativeQuadraticEigenResidual;
        qCritical = zeros(model.ndof, 1);
    else
        critical = findPinhoFlutterCriticalLambda(model, searchOptions);
        omega = abs(imag(critical.stability.leadingEigenvalue));
        massDiagnostics = critical.stability.massConditioning;
        residual = critical.stability.relativeQuadraticEigenResidual;
        qCritical = critical.static.q;
    end

    criticalResults{orderId} = critical;
    lambda(orderId) = critical.lambda;
    flutterFrequency(orderId) = omega;
    dominantWM(orderId) = critical.dominantWM;
    dominantWN(orderId) = critical.dominantWN;
    rawMassRcond(orderId) = ...
        massDiagnostics.rawReciprocalCondition;
    scaledMassRcond(orderId) = ...
        massDiagnostics.scaledReciprocalCondition;
    retainedRank(orderId) = massDiagnostics.retainedRank;
    originalRank(orderId) = massDiagnostics.originalSize;
    quadraticResidual(orderId) = residual;

    [dryPairFrequency1(orderId), dryPairFrequency2(orderId), ...
        relativeDryPairGap(orderId)] = nearestDryFrequencyPair( ...
            model, qCritical, omega, searchOptions);
end

nestingError = nan(nOrder, 1);
nestingAudits = cell(nOrder-1, 1);
for orderId = 2:nOrder
    audit = auditNestedRitzModels(models{orderId-1}, models{orderId});
    nestingAudits{orderId-1} = audit;
    nestingError(orderId) = audit.maximumRelativeError;
end

relativeLambdaChange = nan(nOrder, 1);
relativeFrequencyChange = nan(nOrder, 1);
for orderId = 2:nOrder
    relativeLambdaChange(orderId) = relativeChange( ...
        lambda(orderId), lambda(orderId-1));
    relativeFrequencyChange(orderId) = relativeChange( ...
        flutterFrequency(orderId), flutterFrequency(orderId-1));
end

incrementConverged = nestingError <= nestingTolerance ...
    & relativeLambdaChange <= lambdaTolerance ...
    & relativeFrequencyChange <= frequencyTolerance ...
    & retainedRank == originalRank;
incrementConverged(1) = false;
lastIncrements = (nOrder-requiredConsecutive+1):nOrder;
converged = all(incrementConverged(lastIncrements)) ...
    && all(isfinite(lambda(lastIncrements)));

truncationSensitive = relativeDryPairGap <= pairGapTolerance ...
    & relativeLambdaChange >= sensitivityThreshold;
isolatedEarlyWindow = false(nOrder, 1);
for orderId = 2:nOrder-1
    isolatedEarlyWindow(orderId) = isfinite(lambda(orderId)) ...
        && lambda(orderId) < 0.5*min( ...
            lambda(orderId-1), lambda(orderId+1));
end

mMax = orders(:, 1);
nMax = orders(:, 2);
tableResult = table(mMax, nMax, lambda, flutterFrequency, ...
    relativeLambdaChange, relativeFrequencyChange, ...
    dominantWM, dominantWN, dryPairFrequency1, dryPairFrequency2, ...
    relativeDryPairGap, truncationSensitive, isolatedEarlyWindow, ...
    rawMassRcond, scaledMassRcond, retainedRank, originalRank, ...
    nestingError, incrementConverged, quadraticResidual);

result.table = tableResult;
result.orders = orders;
result.formulation = formulation;
result.analysis = analysisKind;
result.commonQuadrature = [commonNx, commonNy];
result.nestingAudits = nestingAudits;
result.criticalResults = criticalResults;
result.converged = converged;
result.relativeLambdaTolerance = lambdaTolerance;
result.relativeFrequencyTolerance = frequencyTolerance;
result.requiredConsecutive = requiredConsecutive;
if converged
    result.trustedCritical = criticalResults{end};
    result.trustedLambda = lambda(end);
    result.status = "converged";
else
    result.trustedCritical = [];
    result.trustedLambda = NaN;
    result.status = "not_converged";
end
if keepModels
    result.models = models;
end
end

function [frequency1, frequency2, relativeGap] = ...
    nearestDryFrequencyPair(model, q, targetFrequency, options)
Kstructural = internalTangent(model, q);
settings = massConditioningSettings(model, options);
conditioned = conditionDynamicSystem( ...
    model.M, Kstructural, zeros(model.ndof), eye(model.ndof), settings);
values = eig(conditioned.K, conditioned.M, "vector");
values = real(values(isfinite(values) & real(values) > 0.0 ...
    & abs(imag(values)) <= 1.0e-8*max(1.0, abs(real(values)))));
frequencies = sqrt(sort(values));
if numel(frequencies) < 2 || ~isfinite(targetFrequency)
    frequency1 = NaN;
    frequency2 = NaN;
    relativeGap = NaN;
    return;
end
[~, order] = sort(abs(frequencies-targetFrequency), "ascend");
pair = sort(frequencies(order(1:2)));
frequency1 = pair(1);
frequency2 = pair(2);
relativeGap = abs(frequency2-frequency1) ...
    / max(0.5*(frequency1+frequency2), realmin);
end

function value = relativeChange(current, previous)
if ~isfinite(current) || ~isfinite(previous)
    value = inf;
else
    value = abs(current-previous) ...
        / max(abs(previous), realmin);
end
end

function value = readOption(options, name, defaultValue)
if isfield(options, name) && ~isempty(options.(name))
    value = options.(name);
else
    value = defaultValue;
end
end
