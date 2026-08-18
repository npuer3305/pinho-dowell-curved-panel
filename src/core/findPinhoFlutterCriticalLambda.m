function critical = findPinhoFlutterCriticalLambda(referenceModel, options)
%FINDPINHOFLUTTERCRITICALLAMBDA lambda 扫描下的首次线性不稳定。
% 静态非线性平衡在 lambda 中继续。  稳定性是
% 使用关于该状态的一致格林-拉格朗日切线进行评估。

if nargin < 2
    options = struct();
end
lambdaMin = readOption(options, "lambdaMin", 0.0);
lambdaMax = readOption(options, "lambdaMax", 2000.0);
scanStep = readOption(options, "scanStep", 20.0);
tolerance = readOption(options, "tolerance", 0.5);
maxBisections = readOption(options, "maxBisections", 20);

validateattributes(lambdaMin, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'nonnegative'});
validateattributes(lambdaMax, {'numeric'}, ...
    {'real', 'finite', 'scalar', '>', lambdaMin});
validateattributes(scanStep, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'positive'});
validateattributes(tolerance, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'positive'});

staticOptions.maxIterations = readOption(options, "staticMaxIterations", 35);
staticOptions.tolerance = readOption(options, "staticTolerance", 1.0e-8);
staticOptions.maxLineSearch = readOption(options, "staticMaxLineSearch", 12);
stabilityOptions.stabilityTolerance = readOption( ...
    options, "stabilityTolerance", 1.0e-7);
stabilityOptions.neutralEigenvalueTolerance = readOption( ...
    options, "neutralEigenvalueTolerance", 1.0e-6);
stabilityOptions.inplaneInertia = readOption( ...
    options, "inplaneInertia", "retain");
if isfield(options, "transverseModeMask")
    stabilityOptions.transverseModeMask = options.transverseModeMask;
end
if isfield(options, "transverseBasis")
    stabilityOptions.transverseBasis = options.transverseBasis;
end
if isfield(options, "massConditioning")
    stabilityOptions.massConditioning = options.massConditioning;
end

[lowTrial, lowGuess] = evaluate(lambdaMin, zeros(referenceModel.ndof, 1));
if lowTrial.isUnstable
    critical = finish(lowTrial, lambdaMin, lambdaMin, 0);
    critical.status = "unstable_at_lower_bound";
    return;
end

low = lambdaMin;
high = NaN;
highTrial = [];
highGuess = [];
scanValues = (lambdaMin + scanStep):scanStep:lambdaMax;
if isempty(scanValues) || scanValues(end) < lambdaMax
    scanValues(end+1) = lambdaMax;
end

scanCount = 1;
for lambda = scanValues
    scanCount = scanCount + 1;
    [trial, nextGuess] = evaluate(lambda, lowGuess);
    if trial.isUnstable
        high = lambda;
        highTrial = trial;
        highGuess = nextGuess;
        break;
    end
    low = lambda;
    lowTrial = trial;
    lowGuess = nextGuess;
end

if isempty(highTrial)
    critical = finish(lowTrial, low, lambdaMax, scanCount);
    critical.lambda = NaN;
    critical.status = "no_instability_in_search_range";
    return;
end

bisectionCount = 0;
for iteration = 1:maxBisections
    if high - low <= tolerance
        break;
    end
    bisectionCount = iteration;
    mid = 0.5 * (low + high);
    if mid-low <= high-mid
        initialGuess = lowGuess;
    else
        initialGuess = highGuess;
    end
    [trial, nextGuess] = evaluate(mid, initialGuess);
    if trial.isUnstable
        high = mid;
        highTrial = trial;
        highGuess = nextGuess;
    else
        low = mid;
        lowTrial = trial;
        lowGuess = nextGuess;
    end
end

critical = finish(highTrial, low, high, scanCount + bisectionCount);
critical.status = "linear_instability_bisection";
critical.stableSide = lowTrial;

    function [trial, staticGuess] = evaluate(lambda, initialGuess)
        model = scalePinhoAerodynamics(referenceModel, lambda);
        staticResult = solveStaticEquilibrium(model, initialGuess, staticOptions);
        if ~staticResult.converged
            error("findPinhoFlutterCriticalLambda:staticEquilibrium", ...
                "静态求解在 lambda=%.9g（相对残差%.3e）处失败。", ...
                lambda, staticResult.residualNorm);
        end
        stability = pinhoFlutterLinearStability( ...
            model, staticResult.q, stabilityOptions);
        trial.lambda = lambda;
        trial.model = model;
        trial.static = staticResult;
        trial.stability = stability;
        trial.isUnstable = stability.isUnstable;
        staticGuess = staticResult.q;
    end
end

function critical = finish(trial, low, high, evaluationCount)
critical.lambda = trial.lambda;
critical.lambdaLow = low;
critical.lambdaHigh = high;
critical.bracketWidth = high-low;
critical.model = trial.model;
critical.static = trial.static;
critical.stability = trial.stability;
critical.dominantField = trial.stability.dominantField;
critical.dominantM = trial.stability.dominantM;
critical.dominantN = trial.stability.dominantN;
critical.dominantWM = trial.stability.dominantWM;
critical.dominantWN = trial.stability.dominantWN;
critical.evaluationCount = evaluationCount;
critical.status = "linear_instability";
end

function value = readOption(options, fieldName, defaultValue)
if isfield(options, fieldName) && ~isempty(options.(fieldName))
    value = options.(fieldName);
else
    value = defaultValue;
end
end
