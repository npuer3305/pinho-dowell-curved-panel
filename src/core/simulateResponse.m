function out = simulateResponse(model, tspan, y0, forceFun)
%SIMULATERESPONSE Integrate the reduced nonlinear equations in time.

if nargin < 4
    forceFun = [];
end

n = model.ndof;
y0 = y0(:);
if numel(y0) == n
    y0 = [y0; zeros(n, 1)];
elseif numel(y0) ~= 2 * n
    error("simulateResponse:y0", "Initial state must have ndof or 2*ndof entries.");
end

opts = odeset( ...
    "RelTol", model.cfg.time.relTol, ...
    "AbsTol", model.cfg.time.absTol, ...
    "MaxStep", diff(tspan) / 400.0);

[t, y] = ode45(@(tt, yy) responseRHS(tt, yy, model, forceFun), tspan, y0, opts);

out.t = t;
out.y = y;
out.q = y(:, 1:n);
out.qd = y(:, n+1:2*n);
out.center = evaluateDisplacementAt(model, 0.5 * model.cfg.domain.a, 0.5 * model.cfg.domain.b, out.q.');
end
