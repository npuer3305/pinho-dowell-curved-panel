function [t, y] = rk4FixedStep(rhs, tspan, y0, dt, stepFun)
%RK4FIXEDSTEP 使用经典四阶 Runge-Kutta 法进行固定步长时间积分。
% rhs 的调用形式为 dydt = rhs(t, y)，stepFun 可用于实时绘图或进度输出。

if nargin < 5
    stepFun = [];
end

validateattributes(tspan, {'numeric'}, {'real', 'finite', 'vector', 'numel', 2});
validateattributes(y0, {'numeric'}, {'real', 'finite', 'vector', 'nonempty'});
validateattributes(dt, {'numeric'}, {'real', 'finite', 'scalar', 'positive'});

t0 = tspan(1);
tEnd = tspan(2);
if tEnd <= t0
    error("rk4FixedStep:tspan", "tspan(2) 必须大于tspan(1)。");
end

duration = tEnd - t0;
nSteps = round(duration / dt);
timeMismatch = abs(nSteps * dt - duration);
timeTolerance = 100.0 * eps(max([abs(t0), abs(tEnd), duration, 1.0]));
if nSteps < 1 || timeMismatch > timeTolerance
    error("rk4FixedStep:stepAlignment", ...
        "积分时长必须为 dt 的整数倍；当前时长=%.16g，dt=%.16g。", ...
        duration, dt);
end

y0 = y0(:);
nState = numel(y0);
t = t0 + (0:nSteps).' * dt;
t(end) = tEnd;
y = zeros(nSteps + 1, nState);
y(1, :) = y0.';

if ~isempty(stepFun)
    stepFun(t(1), y0);
end

for k = 1:nSteps
    tk = t(k);
    yk = y(k, :).';

    % 经典 RK4 的四个阶段斜率。
    k1 = rhs(tk, yk);
    k2 = rhs(tk + 0.5 * dt, yk + 0.5 * dt * k1);
    k3 = rhs(tk + 0.5 * dt, yk + 0.5 * dt * k2);
    k4 = rhs(tk + dt, yk + dt * k3);

    yNext = yk + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
    if any(~isfinite(yNext))
        error("rk4FixedStep:nonfinite", ...
            "第 %d 步（t=%.6g s）出现非有限状态。请减小 cfg.time.dt 或检查模型参数。", ...
            k, t(k + 1));
    end

    y(k + 1, :) = yNext.';
    if ~isempty(stepFun)
        stepFun(t(k + 1), yNext);
    end
end
end
