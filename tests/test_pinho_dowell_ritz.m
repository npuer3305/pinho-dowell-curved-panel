%TEST_PINHO_DOWELL_RITZ Paper kinematics and Dowell-limit acceptance.
clear; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

% Pinho Eq. (23): the left C1 slope enrichment has unit positive slope.
cfgGeneral = defaultPanelConfig();
cfgGeneral.ritz.mMax = 2;
cfgGeneral.ritz.nMax = 1;
cfgGeneral.ritz.boundary.w.xi1 = ["F", "C"];
basis = makeRitzSet( ...
    cfgGeneral.ritz.mMax, cfgGeneral.ritz.nMax, ...
    cfgGeneral.domain, cfgGeneral.ritz);
values = evalSineBasis(basis, 0.0, 0.37*cfgGeneral.domain.b);
etaY = 2*0.37-1;
expectedY = -cfgGeneral.domain.b/32 ...
    *(etaY+1)*(5*etaY+1)*(etaY-1)^2;
assert(abs(values.w.d1(2)-expectedY) < 1.0e-10);

% Square single-mode closed forms obtained from direct Airy projection.
cfg = defaultPinhoDowellConfig();
cfg.streamwiseModes = 1;
cfg.spanwiseModes = 1;
cfg.aspectAB = 1.0;
cfg.gammaX = 2.3;
cfg.gammaY = -0.4;
model = buildPinhoDowellRitzModel(cfg);
expectedX111 = 40*(1-cfg.nu^2)*(cfg.gammaX+cfg.gammaY);
expectedZ1111 = 1.5*(1-cfg.nu^2)*pi^4;
assert(abs(model.coefficient.X(1,1,1)-expectedX111) < 1.0e-10);
assert(abs(model.coefficient.Z(1,1,1,1)-expectedZ1111) < 1.0e-10);

% Flat-panel canonical acceptance: N_m=8, q=1, Ca=0.01 gives the same
% first bracketed value as calculate_dowell1970_fig2_critical_flutter_lambda.m.
cfg = defaultPinhoDowellConfig();
cfg.streamwiseModes = 8;
cfg.spanwiseModes = 1;
cfg.gammaX = 0.0;
cfg.gammaY = 0.0;
cfg.muOverM = 0.01;
cfg.acceptanceArithmetic = "critical";
model = buildPinhoDowellRitzModel(cfg);
search.lambdaMin = 500.0;
search.lambdaMax = 530.0;
search.scanStep = 5.0;
search.tolerance = 0.5;
critical = findPinhoDowellCriticalLambda(model, search);
assert(abs(critical.lambda-515.0) < 1.0e-12);

fprintf("test_pinho_dowell_ritz passed. flat lambda_cr = %.6g\n", ...
    critical.lambda);
