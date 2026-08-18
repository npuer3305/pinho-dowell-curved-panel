function result = solveStaticEquilibrium(model, q0, options)
%SOLVESTATICEQUILIBRIUM Newton solution of
% internalForce(q) + Ka*q = Fstatic.

if nargin < 2 || isempty(q0)
    q0 = zeros(model.ndof, 1);
end
if nargin < 3
    options = struct();
end

maxIterations = readOption(options, "maxIterations", 30);
tolerance = readOption(options, "tolerance", 1.0e-9);
maxLineSearch = readOption(options, "maxLineSearch", 10);

q = q0(:);
if numel(q) ~= model.ndof
    error("solveStaticEquilibrium:qSize", "q0 must contain model.ndof entries.");
end

forceScale = max(1.0, norm(model.Fstatic));
converged = false;
iterationCount = 0;

for iteration = 1:maxIterations
    iterationCount = iteration;
    residual = staticResidual(model, q);
    residualNorm = norm(residual) / forceScale;
    if residualNorm <= tolerance
        converged = true;
        break;
    end

    tangent = internalTangent(model, q) + model.Ka;
    step = -(tangent \ residual);
    if any(~isfinite(step))
        break;
    end

    alpha = 1.0;
    accepted = false;
    currentNorm = norm(residual);
    for lineIteration = 1:maxLineSearch
        qTrial = q + alpha * step;
        trialNorm = norm(staticResidual(model, qTrial));
        if isfinite(trialNorm) && trialNorm < currentNorm
            q = qTrial;
            accepted = true;
            break;
        end
        alpha = 0.5 * alpha;
    end
    if ~accepted
        break;
    end
end

residual = staticResidual(model, q);
residualNorm = norm(residual) / forceScale;
converged = converged || residualNorm <= tolerance;

result.q = q;
result.converged = converged;
result.iterations = iterationCount;
result.residual = residual;
result.residualNorm = residualNorm;
result.tangent = internalTangent(model, q) + model.Ka;
end

function residual = staticResidual(model, q)
residual = internalForce(model, q) + model.Ka * q - model.Fstatic;
end

function value = readOption(options, name, defaultValue)
if isfield(options, name) && ~isempty(options.(name))
    value = options.(name);
else
    value = defaultValue;
end
end
