function out = simulateResponse(model, tspan, y0, forceFun)
%SIMULATERESPONSE Integrate the reduced nonlinear equations in time.
% 对最终降阶方程进行时域积分，输出广义坐标和中心点位移。

if nargin < 4
    forceFun = [];
end

n = model.ndof;
y0 = y0(:);
if numel(y0) == n
    % 如果只给初位移，则默认初速度为零。
    y0 = [y0; zeros(n, 1)];
elseif numel(y0) ~= 2 * n
    error("simulateResponse:y0", "Initial state must have ndof or 2*ndof entries.");
end

% MaxStep 限制最大步长，避免强非线性/颤振响应中漏掉高频变化。
maxSteps = 400.0;
if isfield(model.cfg.time, "maxSteps") && ~isempty(model.cfg.time.maxSteps)
    maxSteps = model.cfg.time.maxSteps;
end
opts = odeset( ...
    "RelTol", model.cfg.time.relTol, ...
    "AbsTol", model.cfg.time.absTol, ...
    "MaxStep", diff(tspan) / maxSteps);

[t, y] = ode45(@(tt, yy) responseRHS(tt, yy, model, forceFun), tspan, y0, opts);

out.t = t;
out.y = y;
out.q = y(:, 1:n);
out.qd = y(:, n+1:2*n);
% 默认后处理中心点位移，中心点常用于与 Dowell 板响应幅值比较。
out.center = evaluateDisplacementAt(model, 0.5 * model.cfg.domain.a, 0.5 * model.cfg.domain.b, out.q.');
end
