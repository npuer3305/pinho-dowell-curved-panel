function result = scanPinhoUndeformedFlutterWindows(referenceModel, options)
%SCANPINHOUNDEFORMEDFLUTTERWINDOWS All linear q=0 stability windows.
% This is the window-scan counterpart of
% findPinhoUndeformedCriticalLambda and uses a relative growth tolerance
% so dimensional high-frequency roots are not classified from round-off.

if nargin < 2
    options = struct();
end
lambdaMin = readOption(options, "lambdaMin", 0.0);
lambdaMax = readOption(options, "lambdaMax", 2000.0);
scanStep = readOption(options, "scanStep", 10.0);
boundaryTolerance = readOption(options, "boundaryTolerance", 0.5);
maxBisections = readOption(options, "maxBisections", 16);
absoluteTolerance = readOption(options, "stabilityTolerance", 1.0e-7);
relativeTolerance = readOption(options, ...
    "relativeStabilityTolerance", 1.0e-8);

if norm(referenceModel.Fstatic) > 1.0e-10 ...
        *max(1.0, norm(referenceModel.Ks, "fro"))
    error("scanPinhoUndeformedFlutterWindows:staticLoad", ...
        "This scan requires an unloaded q=0 equilibrium.");
end

lambda = (lambdaMin:scanStep:lambdaMax).';
if isempty(lambda) || lambda(end) < lambdaMax
    lambda(end+1, 1) = lambdaMax;
end
growth = nan(size(lambda));
growthTolerance = nan(size(lambda));
leadingImaginary = nan(size(lambda));
quadraticEigenResidual = nan(size(lambda));
isUnstable = false(size(lambda));
for i = 1:numel(lambda)
    trial = evaluate(lambda(i));
    growth(i) = trial.maxReal;
    growthTolerance(i) = trial.growthTolerance;
    leadingImaginary(i) = imag(trial.leadingEigenvalue);
    quadraticEigenResidual(i) = trial.relativeQuadraticEigenResidual;
    isUnstable(i) = trial.isUnstable;
end

transitionIndex = find(isUnstable(1:end-1) ~= isUnstable(2:end));
transitionLambda = nan(numel(transitionIndex), 1);
transitionType = strings(numel(transitionIndex), 1);
for k = 1:numel(transitionIndex)
    i = transitionIndex(k);
    low = lambda(i);
    high = lambda(i+1);
    lowState = isUnstable(i);
    for iteration = 1:maxBisections
        if high-low <= boundaryTolerance
            break;
        end
        mid = 0.5*(low+high);
        if evaluate(mid).isUnstable == lowState
            low = mid;
        else
            high = mid;
        end
    end
    transitionLambda(k) = 0.5*(low+high);
    if lowState
        transitionType(k) = "restabilization";
    else
        transitionType(k) = "onset";
    end
end

result.scan = table(lambda, growth, growthTolerance, isUnstable, ...
    leadingImaginary, quadraticEigenResidual);
result.transitions = table(transitionLambda, transitionType);
result.windows = buildWindows( ...
    lambda, growth, isUnstable, transitionLambda, transitionType, ...
    lambdaMin, lambdaMax);
result.lambdaMin = lambdaMin;
result.lambdaMax = lambdaMax;
result.scanStep = scanStep;
result.status = "complete_undeformed_linear_window_scan";
result.massConditioning = trial.massConditioning;
result.maximumQuadraticEigenResidual = max( ...
    quadraticEigenResidual, [], "omitnan");

    function trial = evaluate(lambdaValue)
        model = scalePinhoAerodynamics(referenceModel, lambdaValue);
        stabilityOptions.stabilityTolerance = absoluteTolerance;
        stabilityOptions.neutralEigenvalueTolerance = 1.0e-10;
        stabilityOptions.inplaneInertia = readOption( ...
            options, "inplaneInertia", "retain");
        if isfield(options, "transverseModeMask")
            stabilityOptions.transverseModeMask = ...
                options.transverseModeMask;
        end
        if isfield(options, "transverseBasis")
            stabilityOptions.transverseBasis = options.transverseBasis;
        end
        if isfield(options, "massConditioning")
            stabilityOptions.massConditioning = options.massConditioning;
        end
        stability = pinhoFlutterLinearStability( ...
            model, zeros(model.ndof, 1), stabilityOptions);
        leading = stability.leadingEigenvalue;
        scale = max(1.0, abs(imag(leading)));
        threshold = max(absoluteTolerance, relativeTolerance*scale);
        trial.maxReal = stability.maxReal;
        trial.growthTolerance = threshold;
        trial.leadingEigenvalue = leading;
        trial.isUnstable = stability.maxReal > threshold;
        trial.massConditioning = stability.massConditioning;
        trial.relativeQuadraticEigenResidual = ...
            stability.relativeQuadraticEigenResidual;
    end
end

function windows = buildWindows(lambda, growth, unstable, ...
        transitionLambda, transitionType, lambdaMin, lambdaMax)
starts = zeros(0, 1);
ends = zeros(0, 1);
if unstable(1)
    starts(end+1, 1) = lambdaMin;
end
for k = 1:numel(transitionLambda)
    if transitionType(k) == "onset"
        starts(end+1, 1) = transitionLambda(k); %#ok<AGROW>
    else
        ends(end+1, 1) = transitionLambda(k); %#ok<AGROW>
    end
end
if unstable(end)
    ends(end+1, 1) = lambdaMax;
end
n = min(numel(starts), numel(ends));
starts = starts(1:n);
ends = ends(1:n);
peakGrowth = nan(n, 1);
lambdaAtPeak = nan(n, 1);
for k = 1:n
    selected = lambda >= starts(k) & lambda <= ends(k);
    [peakGrowth(k), id] = max(growth(selected));
    candidates = lambda(selected);
    lambdaAtPeak(k) = candidates(id);
end
windowId = (1:n).';
windows = table(windowId, starts, ends, ends-starts, ...
    peakGrowth, lambdaAtPeak, ...
    'VariableNames', ["windowId", "lambdaStart", "lambdaEnd", ...
    "width", "sampledPeakGrowth", "lambdaAtSampledPeak"]);
end

function value = readOption(options, name, defaultValue)
if isfield(options, name) && ~isempty(options.(name))
    value = options.(name);
else
    value = defaultValue;
end
end
