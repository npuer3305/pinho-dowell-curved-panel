function out = simulateResponse(model, tspan, y0, forceFun, stepFun)
%SIMULATERESPONSE 使用固定步长经典四阶 Runge-Kutta 法积分降阶非线性方程。
% 输出广义坐标、广义速度和中心点位移；stepFun 可用于逐步实时绘图。

if nargin < 4
    forceFun = [];
end
if nargin < 5
    stepFun = [];
end

n = model.ndof;
y0 = y0(:);
if numel(y0) == n
    % 如果只给初位移，则默认初速度为零。
    y0 = [y0; zeros(n, 1)];
elseif numel(y0) ~= 2 * n
    error("simulateResponse:y0", "Initial state must have ndof or 2*ndof entries.");
end

% 固定时间步长统一由 cfg.time.dt 控制，单位为秒。
dt = 1.0e-3;
if isfield(model.cfg.time, "dt") && ~isempty(model.cfg.time.dt)
    dt = model.cfg.time.dt;
end
[t, y] = rk4FixedStep( ...
    @(tt, yy) responseRHS(tt, yy, model, forceFun), ...
    tspan, y0, dt, stepFun);

out.t = t;
out.y = y;
out.q = y(:, 1:n);
out.qd = y(:, n+1:2*n);
out.integrator = "RK4";
out.timeStep = dt;
% 默认后处理中心点位移，中心点常用于与 Dowell 板响应幅值比较。
out.center = evaluateDisplacementAt(model, 0.5 * model.cfg.domain.a, 0.5 * model.cfg.domain.b, out.q.');
end
