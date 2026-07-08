%DEMO_CURVED_PANEL Run a Pinho-Dowell nonlinear response example.
% 三维曲板非线性响应示例：组装模型、施加初始扰动，并实时绘制指定点位移时程。
clear; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

cfg = defaultPanelConfig();

% Dowell 1969/1970 经典曲板算例参数覆盖。
% 论文结果主要以无量纲量给出；下面 SI 参数仅作为换算载体。
% 采用 Dowell 1970 Fig. 4 的典型几何：方板 a/b=1，Tx=Ty≈8H/h，H/h=4。
% 文中该几何约在 lambda=1000 时进入 flutter；本脚本不反算来流参数，
% 而是由下面给定的 rho_inf、a_sound 和 Mach 正向计算当前 lambda。
riseToThickness = 4.0;          % H/h
airDensity = 0.0889;            % 空气密度 rho_inf，kg/m^3
soundSpeed = 340.0;             % 参考声速 a_sound，m/s

% 几何与材料：方板、薄铝板；a/h=500 只用于把无量纲算例落到 SI 单位。
cfg.domain.a = 0.50;
cfg.domain.b = cfg.domain.a;
cfg.material.E = 70.0e9;
cfg.material.nu = 0.33;
cfg.material.rho = 2700.0;
cfg.material.h = 1.0e-3;
cfg.material.ABD = [];

% 常曲率浅曲板近似：Tx≈8Hx/h，Ty≈8Hy/h；Hx=Hy=H 对应 Tx=Ty≈8H/h。
cfg.surface.kind = "parabolic";
cfg.surface.Hx = riseToThickness * cfg.material.h;
cfg.surface.Hy = riseToThickness * cfg.material.h;
cfg.surface.Hxy = 0.0;

% Dowell 1970：四边简支，并约束面内位移；本文三参数模型用 S/S enriched cosine 表示。
cfg.ritz.boundary.u.xi1 = ["S", "S"];
cfg.ritz.boundary.u.xi2 = ["S", "S"];
cfg.ritz.boundary.v.xi1 = ["S", "S"];
cfg.ritz.boundary.v.xi2 = ["S", "S"];
cfg.ritz.boundary.w.xi1 = ["S", "S"];
cfg.ritz.boundary.w.xi2 = ["S", "S"];

% 气动参数：准定常超声速活塞气动力，P=0、无外加热/膜力。
cfg.aero.enabled = true;
cfg.aero.Mach = 5.0;
cfg.aero.includeDamping = true;
cfg.aero.pressureSign = -1.0;
cfg.structural.zeta = 0.0;
cfg.loads.pressure = 0.0;
cfg.loads.thermalResultants = [0.0; 0.0; 0.0];

% 由给定 rho_inf、a_sound 和 Mach 正向计算 U_inf、q_inf 与对应 Dowell lambda。
cfg.aero.rhoInf = airDensity;
cfg.aero.soundSpeed = soundSpeed;
cfg.aero.UInf = cfg.aero.Mach * cfg.aero.soundSpeed;
cfg.aero.dynamicPressure = 0.5 * cfg.aero.rhoInf * cfg.aero.UInf^2;
abdDowell = makeABD(cfg.material);
betaDowell = sqrt(cfg.aero.Mach^2 - 1.0);
lambdaDowell = 2.0 * cfg.aero.dynamicPressure * cfg.domain.a^3 / ...
    (abdDowell.D(1, 1) * betaDowell);

% Dowell 1970 说明计算使用六个流向模态；这里只取第一展向模态。
cfg.ritz.mMax = 6;
cfg.ritz.nMax = 1;
cfg.quad.nx = 10;
cfg.quad.ny = 10;
cfg.time.tspan = [0.0, 1.0];
cfg.time.initialW = 0.006 * cfg.material.h;

model = buildCurvedPanelModel(cfg);

% 实时观察点：归一化坐标 (0.75, 0.5)，即实际参数点 (0.75a, 0.5b)。
probeXi1 = 0.75 * model.cfg.domain.a;
probeXi2 = 0.50 * model.cfg.domain.b;

q0 = zeros(model.ndof, 1);
q0(model.dofs.w(1)) = cfg.time.initialW;
y0 = [q0; zeros(model.ndof, 1)];

fig = figure("Name", "Realtime displacement history", "Color", "w");
ax = axes(fig);
hold(ax, "on");
grid(ax, "on");
box(ax, "on");
lineW = animatedline(ax, "Color", [0.0, 0.35, 0.85], "LineWidth", 1.5);
xlabel(ax, "t (s)");
ylabel(ax, "w at (0.75a, 0.5b) (mm)");
title(ax, "Realtime Pinho-Dowell displacement history");

opts = odeset( ...
    "RelTol", model.cfg.time.relTol, ...
    "AbsTol", model.cfg.time.absTol, ...
    "MaxStep", diff(model.cfg.time.tspan) / localMaxSteps(model), ...
    "OutputFcn", @(t, y, flag) realtimeProbeOutput(t, y, flag, model, probeXi1, probeXi2, lineW));

[t, y] = ode45(@(tt, yy) responseRHS(tt, yy, model), model.cfg.time.tspan, y0, opts);

out.t = t;
out.y = y;
out.q = y(:, 1:model.ndof);
out.qd = y(:, model.ndof+1:2*model.ndof);
out.probe = evaluateDisplacementAt(model, probeXi1, probeXi2, out.q.');
out.center = evaluateDisplacementAt(model, 0.5 * model.cfg.domain.a, 0.5 * model.cfg.domain.b, out.q.');

% 用最终 ODE 输出重画一次，避免实时刷新限速导致少数点没有显示。
clearpoints(lineW);
addpoints(lineW, out.t, 1.0e3 * out.probe(3, :));
drawnow;

fprintf("Modes: %d, dofs: %d\n", model.nMode, model.ndof);
fprintf("Dowell case: lambda = %.6g, q_inf = %.6e Pa, H/h = %.6g\n", ...
    lambdaDowell, cfg.aero.dynamicPressure, riseToThickness);
fprintf("Aero closure: Mach = %.6g, a_sound = %.6e m/s, U_inf = %.6e m/s, rho_inf = %.6e kg/m^3\n", ...
    cfg.aero.Mach, cfg.aero.soundSpeed, cfg.aero.UInf, cfg.aero.rhoInf);
fprintf("Probe point: xi1 = %.6g m, xi2 = %.6g m\n", probeXi1, probeXi2);
fprintf("Final probe w = %.6e m\n", out.probe(3, end));
fprintf("Max probe |w| = %.6e m\n", max(abs(out.probe(3, :))));
fprintf("Final center w = %.6e m\n", out.center(3, end));
fprintf("Max center |w| = %.6e m\n", max(abs(out.center(3, :))));

function maxSteps = localMaxSteps(model)
%LOCALMAXSTEPS 读取时间积分最大步数设置。
maxSteps = 400.0;
if isfield(model.cfg.time, "maxSteps") && ~isempty(model.cfg.time.maxSteps)
    maxSteps = model.cfg.time.maxSteps;
end
end

function status = realtimeProbeOutput(t, y, flag, model, xi1, xi2, lineW)
%REALTIMEPROBEOUTPUT ode45 输出函数：实时追加指定点横向位移。
status = 0;
if strcmp(flag, "init") || strcmp(flag, "done")
    drawnow;
    return;
end
if ~isempty(flag)
    return;
end

for k = 1:numel(t)
    q = y(1:model.ndof, k);
    dispProbe = evaluateDisplacementAt(model, xi1, xi2, q);
    addpoints(lineW, t(k), 1.0e3 * dispProbe(3));
end
drawnow limitrate;
end
