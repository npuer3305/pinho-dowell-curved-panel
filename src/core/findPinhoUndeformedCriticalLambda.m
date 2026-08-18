function critical = findPinhoUndeformedCriticalLambda(referenceModel, options)
%FINDPINHOUNDEFORMEDCRITICALLAMBDA Linear flutter of an unloaded panel.
% This benchmark-oriented solver scans the state matrix assembled about
% q=0.  It intentionally excludes nonlinear static continuation and is
% therefore appropriate only when the initial-curvature aerodynamic load,
% static pressure, and thermal load are all zero.

if nargin < 2
    options = struct();
end
lambdaMin = readOption(options, "lambdaMin", 0.0);
lambdaMax = readOption(options, "lambdaMax", 2000.0);
scanStep = readOption(options, "scanStep", 20.0);
tolerance = readOption(options, "tolerance", 0.5);
maxBisections = readOption(options, "maxBisections", 24);
stabilityTolerance = readOption(options, "stabilityTolerance", 1.0e-7);
relativeStabilityTolerance = readOption( ...
    options, "relativeStabilityTolerance", 1.0e-8);

validateattributes(lambdaMin, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'nonnegative'});
validateattributes(lambdaMax, {'numeric'}, ...
    {'real', 'finite', 'scalar', '>', lambdaMin});
validateattributes(scanStep, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'positive'});
validateattributes(tolerance, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'positive'});

loadScale = max(1.0, norm(referenceModel.Ks, "fro"));
if norm(referenceModel.Fstatic) > 1.0e-10*loadScale
    error("findPinhoUndeformedCriticalLambda:staticLoad", ...
        ["The undeformed linear benchmark requires Fstatic=0. " ...
         "Use findPinhoFlutterCriticalLambda for a loaded equilibrium."]);
end

lowTrial = evaluate(lambdaMin);
if lowTrial.isUnstable
    critical = finish(lowTrial, lambdaMin, lambdaMin, 1);
    critical.status = "unstable_at_lower_bound";
    return;
end

low = lambdaMin;
high = NaN;
highTrial = [];
scanValues = (lambdaMin+scanStep):scanStep:lambdaMax;
if isempty(scanValues) || scanValues(end) < lambdaMax
    scanValues(end+1) = lambdaMax;
end

evaluationCount = 1;
for lambda = scanValues
    trial = evaluate(lambda);
    evaluationCount = evaluationCount+1;
    if trial.isUnstable
        high = lambda;
        highTrial = trial;
        break;
    end
    low = lambda;
    lowTrial = trial;
end

if isempty(highTrial)
    critical = finish(lowTrial, low, lambdaMax, evaluationCount);
    critical.lambda = NaN;
    critical.status = "no_instability_in_search_range";
    return;
end

for iteration = 1:maxBisections
    if high-low <= tolerance
        break;
    end
    trial = evaluate(0.5*(low+high));
    evaluationCount = evaluationCount+1;
    if trial.isUnstable
        high = trial.lambda;
        highTrial = trial;
    else
        low = trial.lambda;
        lowTrial = trial;
    end
end

critical = finish(highTrial, low, high, evaluationCount);
critical.status = "undeformed_linear_instability_bisection";
critical.stableSide = lowTrial;

    function trial = evaluate(lambda)
        model = scalePinhoAerodynamics(referenceModel, lambda);
        stabilityOptions.stabilityTolerance = stabilityTolerance;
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

        trial.lambda = lambda;
        trial.model = model;
        trial.stateMatrix = stability.stateMatrix;
        trial.eigenvalues = stability.eigenvalues;
        trial.leadingEigenvalue = stability.leadingEigenvalue;
        trial.maxReal = stability.maxReal;
        growthScale = max(1.0, abs(imag(trial.leadingEigenvalue)));
        trial.growthTolerance = max(stabilityTolerance, ...
            relativeStabilityTolerance*growthScale);
        trial.isUnstable = trial.maxReal > trial.growthTolerance;
        trial.dominantField = stability.dominantField;
        trial.dominantMode = stability.dominantMode;
        trial.dominantM = stability.dominantM;
        trial.dominantN = stability.dominantN;
        trial.dominantWM = stability.dominantWM;
        trial.dominantWN = stability.dominantWN;
        trial.massConditioning = stability.massConditioning;
        trial.relativeQuadraticEigenResidual = ...
            stability.relativeQuadraticEigenResidual;
    end
end

function critical = finish(trial, low, high, evaluationCount)
critical.lambda = trial.lambda;
critical.lambdaLow = low;
critical.lambdaHigh = high;
critical.bracketWidth = high-low;
critical.model = trial.model;
critical.leadingEigenvalue = trial.leadingEigenvalue;
critical.maxReal = trial.maxReal;
critical.flutterCircularFrequency = abs(imag(trial.leadingEigenvalue));
critical.dominantField = trial.dominantField;
critical.dominantM = trial.dominantM;
critical.dominantN = trial.dominantN;
critical.dominantWM = trial.dominantWM;
critical.dominantWN = trial.dominantWN;
critical.massConditioning = trial.massConditioning;
critical.relativeQuadraticEigenResidual = ...
    trial.relativeQuadraticEigenResidual;
critical.evaluationCount = evaluationCount;
critical.status = "undeformed_linear_instability";
end

function value = readOption(options, fieldName, defaultValue)
if isfield(options, fieldName) && ~isempty(options.(fieldName))
    value = options.(fieldName);
else
    value = defaultValue;
end
end
