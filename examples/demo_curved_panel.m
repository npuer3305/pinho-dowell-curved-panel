%DEMO_CURVED_PANEL Run a Pinho-Dowell nonlinear response example.

clear; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

cfg = defaultPanelConfig();
cfg.ritz.mMax = 3;
cfg.ritz.nMax = 2;
cfg.quad.nx = 10;
cfg.quad.ny = 10;
cfg.time.tspan = [0.0, 0.012];
cfg.time.initialW = 0.08 * cfg.material.h;

model = buildCurvedPanelModel(cfg);

y0 = zeros(model.ndof, 1);
y0(model.dofs.w(1)) = cfg.time.initialW;

out = simulateResponse(model, cfg.time.tspan, y0);

fprintf("Modes: %d, dofs: %d\n", model.nMode, model.ndof);
fprintf("Final center w = %.6e m\n", out.center(3, end));
fprintf("Max center |w| = %.6e m\n", max(abs(out.center(3, :))));

figure("Name", "Pinho-Dowell curved panel response");
plot(out.t, 1.0e3 * out.center(3, :), "LineWidth", 1.5);
grid on;
xlabel("t (s)");
ylabel("center w (mm)");
title("Nonlinear curved-panel response");
