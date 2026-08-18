function result = solvePinhoDowellStatic(model, lambda, initialGuess, options)
%SOLVEPINHODOWELLSTATIC Newton solve of the aerodynamic static equilibrium.

if nargin < 2 || isempty(lambda)
    lambda = model.cfg.lambda;
end
if nargin < 3 || isempty(initialGuess)
    initialGuess = zeros(model.modeCount, 1);
end
if nargin < 4
    options = struct();
end
maxIterations = readOption(options, "maxIterations", 30);
tolerance = readOption(options, "tolerance", 1.0e-8);

A = initialGuess(:);
history = zeros(maxIterations, 1);
converged = false;
zeroVelocity = zeros(model.modeCount, 1);

for iteration = 1:maxIterations
    residual = pinhoDowellRitzRHS(model, A, zeroVelocity, lambda);
    history(iteration) = norm(residual, inf);
    if history(iteration) < tolerance
        converged = true;
        break;
    end

    step = -pinhoDowellRitzJacobian(model, A, lambda)\residual;
    accepted = false;
    scale = 1.0;
    for lineSearch = 1:12
        trial = A + scale*step;
        trialResidual = pinhoDowellRitzRHS( ...
            model, trial, zeroVelocity, lambda);
        if norm(trialResidual, inf) < history(iteration)
            A = trial;
            accepted = true;
            break;
        end
        scale = 0.5*scale;
    end
    if ~accepted
        A = A + step;
    end
end

residual = pinhoDowellRitzRHS(model, A, zeroVelocity, lambda);
result.A = A;
result.velocity = zeroVelocity;
result.residual = residual;
result.residualNorm = norm(residual, inf);
result.iterations = iteration;
result.converged = converged || result.residualNorm < tolerance;
result.history = history(1:iteration);
end

function value = readOption(options, fieldName, defaultValue)
if isfield(options, fieldName) && ~isempty(options.(fieldName))
    value = options.(fieldName);
else
    value = defaultValue;
end
end
