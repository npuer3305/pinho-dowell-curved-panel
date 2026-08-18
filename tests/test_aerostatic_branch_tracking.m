%TEST_AEROSTATIC_BRANCH_TRACKING Exercise positive-frequency MAC tracking.
clear; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

cfg = pinhoFlutterPanelConfig("SSSS", 1.0, 100.0, 4, 3);
cfg.nonlinear.kinematics = "marguerreVonKarman";
model = buildCurvedPanelModel(cfg);

options.lambdaMin = 0.0;
options.lambdaMax = 40.0;
options.scanStep = 20.0;
options.boundaryTolerance = 1.0;
options.inplaneInertia = "neglect";
options.trackModeCount = 6;
result = scanPinhoFlutterWindows(model, options);

assert(height(result.branchScan) == 3*options.trackModeCount);
assert(all(result.branchScan.frequencyHz > 0.0));
assert(all(result.branchScan.MAC >= 0.0 & result.branchScan.MAC <= 1.0+1.0e-12));
for i = 1:3
    rows = result.branchScan.lambda == result.scan.lambda(i);
    assert(issorted(result.branchScan.frequencyHz(rows)) || i > 1);
end

fprintf("test_aerostatic_branch_tracking passed. branches = %d\n", ...
    options.trackModeCount);
