function result = simulatePinhoDowellResponse(model, lambda, staticResult, stepFunction)
%SIMULATEPINHODOWELLRESPONSE Fixed-step RK4 nondimensional response.

if nargin < 2 || isempty(lambda)
    lambda = model.cfg.lambda;
end
if nargin < 3 || isempty(staticResult)
    staticResult = solvePinhoDowellStatic(model, lambda);
end
if nargin < 4
    stepFunction = [];
end

cfg = model.cfg;
dtau = cfg.time.dtau;
nSteps = ceil(cfg.time.tauTotal/dtau);
recordEvery = cfg.time.recordEvery;
nRecords = floor(nSteps/recordEvery)+1;

A = staticResult.A + model.initialPerturbation;
B = model.initialVelocity;
time = zeros(nRecords, 1);
AHistory = zeros(nRecords, model.modeCount);
BHistory = zeros(nRecords, model.modeCount);
Wprobe = zeros(nRecords, 1);
Wmax = zeros(nRecords, 1);

recordId = 1;
[Wprobe(1), Wmax(1)] = responseMeasures(model, A);
AHistory(1, :) = A.';
BHistory(1, :) = B.';
if ~isempty(stepFunction)
    stepFunction(0.0, A, B, Wprobe(1));
end

isDiverged = false;
for step = 1:nSteps
    [A, B] = rk4(A, B, dtau);
    if mod(step, recordEvery) == 0
        recordId = recordId+1;
        time(recordId) = step*dtau;
        AHistory(recordId, :) = A.';
        BHistory(recordId, :) = B.';
        [Wprobe(recordId), Wmax(recordId)] = responseMeasures(model, A);
        if ~isempty(stepFunction)
            stepFunction(time(recordId), A, B, Wprobe(recordId));
        end
        if any(~isfinite(A)) || any(~isfinite(B)) ...
                || abs(Wprobe(recordId)) > cfg.time.divergenceLimit
            isDiverged = true;
            break;
        end
    end
end

result.time = time(1:recordId);
result.A = AHistory(1:recordId, :);
result.B = BHistory(1:recordId, :);
result.Wprobe = Wprobe(1:recordId);
result.Wmax = Wmax(1:recordId);
result.Afinal = A;
result.Bfinal = B;
result.static = staticResult;
result.lambda = lambda;
result.isDiverged = isDiverged;

    function [Anew, Bnew] = rk4(Aold, Bold, stepSize)
        k1A = Bold;
        k1B = pinhoDowellRitzRHS(model, Aold, Bold, lambda);
        k2A = Bold + 0.5*stepSize*k1B;
        k2B = pinhoDowellRitzRHS(model, ...
            Aold + 0.5*stepSize*k1A, Bold + 0.5*stepSize*k1B, lambda);
        k3A = Bold + 0.5*stepSize*k2B;
        k3B = pinhoDowellRitzRHS(model, ...
            Aold + 0.5*stepSize*k2A, Bold + 0.5*stepSize*k2B, lambda);
        k4A = Bold + stepSize*k3B;
        k4B = pinhoDowellRitzRHS(model, ...
            Aold + stepSize*k3A, Bold + stepSize*k3B, lambda);
        Anew = Aold + stepSize/6*(k1A + 2*k2A + 2*k3A + k4A);
        Bnew = Bold + stepSize/6*(k1B + 2*k2B + 2*k3B + k4B);
    end
end

function [probe, maximum] = responseMeasures(model, A)
x = model.cfg.probe.x;
y = model.cfg.probe.y;
probe = sum(A(:).*sin(model.modeM*pi*x).*sin(model.modeQ*pi*y));

xLine = linspace(0, 1, 101).';
shape = zeros(size(xLine));
for i = 1:model.modeCount
    shape = shape + A(i)*sin(model.modeM(i)*pi*xLine) ...
        * sin(model.modeQ(i)*pi*y);
end
maximum = max(abs(shape));
end
