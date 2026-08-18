function critical = findPinhoDowellCriticalLambda(model, options)
%FINDPINHODOWELLCRITICALLAMBDA First unstable lambda by scan and bisection.

if nargin < 2
    options = struct();
end
lambdaMin = readOption(options, "lambdaMin", 50.0);
lambdaMax = readOption(options, "lambdaMax", 2000.0);
scanStep = readOption(options, "scanStep", 10.0);
tolerance = readOption(options, "tolerance", 0.5);
maxBisections = readOption(options, "maxBisections", 16);
stabilityTolerance = readOption(options, "stabilityTolerance", 1.0e-7);
staticOptions.maxIterations = readOption(options, "staticMaxIterations", 30);
staticOptions.tolerance = readOption(options, "staticTolerance", 1.0e-8);

[lowTrial, guess] = evaluate(lambdaMin, zeros(model.modeCount, 1));
if lowTrial.isUnstable
    critical = finish(lowTrial, lambdaMin, lambdaMin);
    return;
end

low = lambdaMin;
highTrial = [];
scanValues = (lambdaMin + scanStep):scanStep:lambdaMax;
if isempty(scanValues) || scanValues(end) < lambdaMax
    scanValues(end+1) = lambdaMax;
end
for lambda = scanValues
    [trial, nextGuess] = evaluate(lambda, guess);
    if trial.isUnstable
        high = lambda;
        highTrial = trial;
        break;
    end
    low = lambda;
    lowTrial = trial;
    guess = nextGuess;
end

if isempty(highTrial)
    critical = finish(lowTrial, low, lambdaMax);
    critical.lambda = NaN;
    critical.status = "no_instability_in_search_range";
    return;
end

for iteration = 1:maxBisections
    if high-low <= tolerance
        break;
    end
    mid = 0.5*(low+high);
    [trial, nextGuess] = evaluate(mid, guess);
    if trial.isUnstable
        high = mid;
        highTrial = trial;
    else
        low = mid;
        guess = nextGuess;
    end
end

critical = finish(highTrial, low, high);
critical.status = "linear_instability_bisection";

    function [trial, staticGuess] = evaluate(lambda, initialGuess)
        staticResult = solvePinhoDowellStatic( ...
            model, lambda, initialGuess, staticOptions);
        stability = pinhoDowellLinearStability( ...
            model, staticResult.A, lambda);
        trial.lambda = lambda;
        trial.static = staticResult;
        trial.stability = stability;
        trial.isUnstable = stability.maxReal > stabilityTolerance;
        staticGuess = staticResult.A;
    end
end

function critical = finish(trial, low, high)
critical.lambda = trial.lambda;
critical.lambdaLow = low;
critical.lambdaHigh = high;
critical.bracketWidth = high-low;
critical.static = trial.static;
critical.stability = trial.stability;
critical.dominantM = trial.stability.dominantM;
critical.dominantQ = trial.stability.dominantQ;
critical.status = "linear_instability";
end

function value = readOption(options, fieldName, defaultValue)
if isfield(options, fieldName) && ~isempty(options.(fieldName))
    value = options.(fieldName);
else
    value = defaultValue;
end
end
