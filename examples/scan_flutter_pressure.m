%SCAN_FLUTTER_PRESSURE Linearized dynamic-pressure sweep.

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

qGrid = linspace(0.0, 3.0e4, 25).';
sweep = sweepDynamicPressure(cfg, qGrid);

fprintf("Estimated first nonnegative growth q = %.6e Pa\n", sweep.flutterDynamicPressure);

figure("Name", "Linear flutter sweep");
plot(sweep.q, sweep.growth, "o-", "LineWidth", 1.2);
grid on;
xlabel("dynamic pressure q_inf (Pa)");
ylabel("max real eigenvalue (1/s)");
title("Linearized Pinho-Dowell flutter indicator");
