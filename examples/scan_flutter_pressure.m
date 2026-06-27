%SCAN_FLUTTER_PRESSURE Linearized dynamic-pressure sweep.
% 线性化动压扫描：寻找最大实部特征值首次非负的位置。

clear; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

cfg = defaultPanelConfig();
cfg.surface.kind = "flat";
cfg.structural.zeta = 0.001;
cfg.ritz.mMax = 2;
cfg.ritz.nMax = 2;
cfg.quad.nx = 8;
cfg.quad.ny = 8;

% qGrid 是待扫描的来流动压数组，单位 Pa。
qGrid = linspace(0.0, 3.0e4, 25).';
sweep = sweepDynamicPressure(cfg, qGrid);

if isnan(sweep.flutterDynamicPressure)
    fprintf("未在当前动压扫描范围内找到临界颤振点。\n");
else
    fprintf("临界颤振动压 q_f = %.6e Pa\n", sweep.flutterDynamicPressure);
    fprintf("临界颤振马赫数 M_f = %.6f\n", sweep.flutterMach);
    fprintf("Dowell 无量纲动压 lambda_f = %.6e\n", sweep.flutterNondimDynamicPressure);
end

% max real eigenvalue > 0 表示线性系统出现指数增长。
figure("Name", "Linear flutter sweep");
plot(sweep.q, sweep.growth, "o-", "LineWidth", 1.2);
grid on;
xlabel("dynamic pressure q_inf (Pa)");
ylabel("max real eigenvalue (1/s)");
title("Linearized Pinho-Dowell flutter indicator");
