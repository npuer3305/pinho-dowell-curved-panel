%TEST_AZZOUZ_AERO_SCALING Verify lambda and sqrt(lambda) matrix scaling.
clear; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

model100 = buildCurvedPanelModel(azzouz2005PanelConfig(1.0, 100.0, 2, 1));
model400 = buildCurvedPanelModel(azzouz2005PanelConfig(1.0, 400.0, 2, 1));
model400Scaled = scaleAzzouzAerodynamics(model100, 400.0);

assert(abs(model100.cfg.aero.nondimDynamicPressure - 100.0) < 1.0e-10);
assert(abs(model400.cfg.aero.nondimDynamicPressure - 400.0) < 1.0e-10);
assert(abs(norm(model400.Ka, "fro") / norm(model100.Ka, "fro") - 4.0) < 1.0e-10);
assert(abs(norm(model400.Fcurv) / norm(model100.Fcurv) - 4.0) < 1.0e-10);
assert(abs(norm(model400.Ca, "fro") / norm(model100.Ca, "fro") - 2.0) < 1.0e-10);
assert(norm(model400Scaled.Ka - model400.Ka, "fro") ...
    / norm(model400.Ka, "fro") < 1.0e-12);
assert(norm(model400Scaled.Ca - model400.Ca, "fro") ...
    / norm(model400.Ca, "fro") < 1.0e-12);
assert(norm(model400Scaled.Fcurv - model400.Fcurv) ...
    / norm(model400.Fcurv) < 1.0e-12);

fprintf("test_azzouz_aero_scaling passed.\n");
