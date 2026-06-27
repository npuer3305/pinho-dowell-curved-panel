%DEMO_CURVED_PANEL Run a Pinho-Dowell nonlinear response example.
% 三维曲板非线性响应示例：组装模型、施加初始扰动、积分时域响应。

clear; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

cfg = defaultPanelConfig();
% 示例中使用较小 Ritz 阶数，便于快速运行；正式算例可提高阶数和积分点数。
cfg.ritz.mMax = 3;
cfg.ritz.nMax = 2;
cfg.quad.nx = 10;
cfg.quad.ny = 10;
cfg.time.tspan = [0.0, 0.012];
% 初始扰动施加在第一个 w 模态上，幅值相对板厚给定。
cfg.time.initialW = 0.08 * cfg.material.h;

model = buildCurvedPanelModel(cfg);

y0 = zeros(model.ndof, 1);
y0(model.dofs.w(1)) = cfg.time.initialW;

% forceFun 留空时只考虑静气动载荷、静压、热载荷和结构非线性。
out = simulateResponse(model, cfg.time.tspan, y0);

fprintf("Modes: %d, dofs: %d\n", model.nMode, model.ndof);
fprintf("Final center w = %.6e m\n", out.center(3, end));
fprintf("Max center |w| = %.6e m\n", max(abs(out.center(3, :))));

% 输出中心点横向位移曲线，单位换成 mm 便于观察。
figure("Name", "Pinho-Dowell curved panel response");
plot(out.t, 1.0e3 * out.center(3, :), "LineWidth", 1.5);
grid on;
xlabel("t (s)");
ylabel("center w (mm)");
title("Nonlinear curved-panel response");
