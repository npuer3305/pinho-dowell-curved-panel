%TEST_FLUTTER_WINDOW_SCANS Check onset/restabilization window detection.
clear; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

options.lambdaMin = 0.0;
options.lambdaMax = 700.0;
options.scanStep = 10.0;
options.boundaryTolerance = 0.5;
options.maxBisections = 12;

dowellCfg = defaultPinhoDowellConfig();
dowellCfg.streamwiseModes = 8;
dowellCfg.spanwiseModes = 1:3;
dowellCfg.gammaX = 16.0;
dowellCfg.gammaY = 0.0;
dowellCfg.muOverM = 0.01;
dowellCfg.acceptanceArithmetic = "critical";
dowellModel = buildPinhoDowellRitzModel(dowellCfg);
dowell = scanPinhoDowellFlutterWindows(dowellModel, options);
assert(height(dowell.windows) == 2);
assert(abs(dowell.windows.lambdaStart(1)-331.40625) < 0.5);
assert(abs(dowell.windows.lambdaEnd(1)-474.21875) < 0.5);
assert(abs(dowell.windows.lambdaStart(2)-586.71875) < 0.5);
assert(dowell.windows.rightBoundary(2) == "open_at_upper_limit");

options.lambdaMax = 600.0;
options.scanStep = 50.0;
options.trackModeCount = 4;
pinhoCfg = pinhoFlutterPanelConfig("SSSS", 0.0, 100.0, 6, 4);
pinhoCfg.quad.nx = 18;
pinhoCfg.quad.ny = 14;
pinhoModel = buildCurvedPanelModel(pinhoCfg);
pinho = scanPinhoFlutterWindows(pinhoModel, options);
assert(height(pinho.windows) == 1);
assert(abs(pinho.windows.lambdaStart(1)-514.84375) < 0.5);
assert(pinho.windows.rightBoundary(1) == "open_at_upper_limit");
assert(~isempty(pinho.branchScan));
assert(ismember("assignmentCost", ...
    string(pinho.branchScan.Properties.VariableNames)));
assert(all(isfinite(pinho.branchScan.assignmentCost)));
assert(all(pinho.branchScan.MAC >= 0.0 & pinho.branchScan.MAC <= 1.0));

fprintf("test_flutter_window_scans passed.\n");
