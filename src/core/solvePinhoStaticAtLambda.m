function continuation = solvePinhoStaticAtLambda(referenceModel, targetLambda, options)
%SOLVEPINHOSTATICATLAMBDA Static equilibrium by adaptive lambda continuation.
% Direct Newton iteration from q=0 can fail when the initial-curvature
% piston load is large.  This routine follows the same equilibrium branch
% from a lower lambda and halves the load step whenever Newton fails.

if nargin < 3
    options = struct();
end
validateattributes(targetLambda, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'nonnegative'});

lambdaStart = readOption(options, "lambdaStart", 0.0);
initialStep = readOption(options, "lambdaStep", 50.0);
minimumStep = readOption(options, "minimumLambdaStep", 0.1);
growthFactor = readOption(options, "stepGrowthFactor", 1.4);
q = readOption(options, "initialGuess", zeros(referenceModel.ndof, 1));

staticOptions.maxIterations = readOption(options, "maxIterations", 35);
staticOptions.tolerance = readOption(options, "tolerance", 1.0e-8);
staticOptions.maxLineSearch = readOption(options, "maxLineSearch", 12);

if lambdaStart < 0.0 || lambdaStart > targetLambda
    error("solvePinhoStaticAtLambda:lambdaStart", ...
        "lambdaStart must lie between zero and targetLambda.");
end

currentLambda = lambdaStart;
currentModel = scalePinhoAerodynamics(referenceModel, currentLambda);
current = solveStaticEquilibrium(currentModel, q, staticOptions);
if ~current.converged
    error("solvePinhoStaticAtLambda:start", ...
        "Static equilibrium failed at lambdaStart=%.9g.", currentLambda);
end
q = current.q;

historyLambda = currentLambda;
historyResidual = current.residualNorm;
historyIterations = current.iterations;
step = min(initialStep, max(targetLambda-currentLambda, minimumStep));
rejectedSteps = 0;

while currentLambda < targetLambda
    trialLambda = min(currentLambda + step, targetLambda);
    trialModel = scalePinhoAerodynamics(referenceModel, trialLambda);
    trial = solveStaticEquilibrium(trialModel, q, staticOptions);
    if trial.converged
        currentLambda = trialLambda;
        currentModel = trialModel;
        current = trial;
        q = trial.q;
        historyLambda(end+1, 1) = currentLambda; %#ok<AGROW>
        historyResidual(end+1, 1) = trial.residualNorm; %#ok<AGROW>
        historyIterations(end+1, 1) = trial.iterations; %#ok<AGROW>
        step = min(growthFactor * step, initialStep);
    else
        rejectedSteps = rejectedSteps + 1;
        step = 0.5 * step;
        if step < minimumStep
            continuation.model = trialModel;
            continuation.q = trial.q;
            continuation.static = trial;
            continuation.converged = false;
            continuation.lambda = trialLambda;
            continuation.history = table(historyLambda, historyResidual, ...
                historyIterations, 'VariableNames', ...
                {'lambda','relativeResidual','iterations'});
            continuation.rejectedSteps = rejectedSteps;
            return;
        end
    end
end

continuation.model = currentModel;
continuation.q = current.q;
continuation.static = current;
continuation.converged = current.converged;
continuation.lambda = currentLambda;
continuation.history = table(historyLambda, historyResidual, ...
    historyIterations, 'VariableNames', ...
    {'lambda','relativeResidual','iterations'});
continuation.rejectedSteps = rejectedSteps;
end

function value = readOption(options, name, defaultValue)
if isfield(options, name) && ~isempty(options.(name))
    value = options.(name);
else
    value = defaultValue;
end
end
