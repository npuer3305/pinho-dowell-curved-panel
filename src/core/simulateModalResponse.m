function out = simulateModalResponse(reduced, tspan, y0, dt, stepFun)
%SIMULATEMODALRESPONSE 将Azzouz风格的模态截断与RK4集成。

if nargin < 5
    stepFun = [];
end
r = reduced.ndof;
y0 = y0(:);
if numel(y0) == r
    y0 = [y0; zeros(r, 1)];
elseif numel(y0) ~= 2 * r
    error("simulateModalResponse:y0", ...
        "初始状态必须包含modeCount或2*modeCount条目。");
end

[t, y] = rk4FixedStep( ...
    @(tt, yy) modalResponseRHS(tt, yy, reduced), ...
    tspan, y0, dt, stepFun);

out.t = t;
out.y = y;
out.x = y(:, 1:r);
out.xd = y(:, r+1:2*r);
out.q = reduced.qEquilibrium.' + out.x * reduced.Phi.';
out.qd = out.xd * reduced.Phi.';
out.integrator = "RK4";
out.timeStep = dt;
end
