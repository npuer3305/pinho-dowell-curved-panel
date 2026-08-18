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

% Integrate in a mass-whitened dynamic subspace.  The nonlinear internal
% force and any user force are still evaluated in the original physical
% Ritz coordinates, so no nonlinear tensor or boundary information is
% lost when near-dependent mass directions are removed.
settings = massConditioningSettings(model, struct());
conditioned = conditionDynamicSystem( ...
    model.M, model.Ks+model.Ka, model.Cs+model.Ca, eye(n), settings);
T = conditioned.transform;
r = size(T, 2);
q0 = y0(1:n);
qd0 = y0(n+1:2*n);
z0 = T.' * model.M * q0;
zd0 = T.' * model.M * qd0;
conditionedInitialState = [z0; zd0];

% 固定时间步长统一由 cfg.time.dt 控制，单位为秒。
dt = 1.0e-3;
if isfield(model.cfg.time, "dt") && ~isempty(model.cfg.time.dt)
    dt = model.cfg.time.dt;
end

conditionedStepFun = [];
if ~isempty(stepFun)
    conditionedStepFun = @(tt, zz) stepFun(tt, recoverState(zz));
end
[t, y] = rk4FixedStep( ...
    @conditionedRhs, tspan, conditionedInitialState, dt, conditionedStepFun);

z = y(:, 1:r);
zd = y(:, r+1:2*r);
q = z * T.';
qd = zd * T.';
out.t = t;
out.y = [q, qd];
out.q = q;
out.qd = qd;
out.integrator = "RK4";
out.timeStep = dt;
out.massConditioning = conditioned.diagnostics;
out.initialProjectionError = norm(q0-T*z0) / max(norm(q0), eps);
% 默认后处理中心点位移，中心点常用于与 Dowell 板响应幅值比较。
out.center = evaluateDisplacementAt(model, 0.5 * model.cfg.domain.a, 0.5 * model.cfg.domain.b, out.q.');

    function dzdt = conditionedRhs(tt, zz)
        zNow = zz(1:r);
        zdNow = zz(r+1:2*r);
        qNow = T*zNow;
        qdNow = T*zdNow;

        fext = model.Fstatic;
        if ~isempty(forceFun)
            fext = fext + forceFun(tt, qNow, qdNow, model);
        end
        physicalResidual = fext ...
            - (model.Cs+model.Ca)*qdNow ...
            - model.Ka*qNow ...
            - internalForce(model, qNow);
        zdd = conditioned.M \ (T.'*physicalResidual);
        dzdt = [zdNow; zdd];
    end

    function fullState = recoverState(zz)
        zNow = zz(1:r);
        zdNow = zz(r+1:2*r);
        fullState = [T*zNow; T*zdNow];
    end
end
