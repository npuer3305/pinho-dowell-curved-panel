%% Ganapathi deep-panel Ritz-order convergence audit
% This example deliberately reports no trusted critical pressure unless
% the last two order increments agree in pressure and frequency.  It also
% exposes isolated early windows caused by an order-specific near
% degeneracy of two dry structural modes.

clear; close all; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));
outputDir = fullfile(projectRoot, "results", ...
    "ganapathi_order_convergence");
if ~isfolder(outputDir)
    mkdir(outputDir);
end

spec.boundaryModel = "Ganapathi_SSSS";
spec.aOverB = 2.0;
spec.aOverH = 200.0;
spec.HOverH = 6.35083269;
spec.Mach = 5.0;
spec.dampingParameter = 0.0;
spec.dowellInplaneCondition = "restrained";
spec.nu = 0.33;
spec.E = 8.9647e10;
spec.rho = 8903.94;
spec.lambdaReference = 100.0;

seedOrders.mMax = 4;
seedOrders.nMax = 3;
benchmark = literatureFlutterBenchmarkConfig(spec, seedOrders);
orders = [4,3;6,4;8,6;10,8];

options.formulation = "threeField";
options.analysis = "undeformed";
options.requiredConsecutive = 2;
options.relativeLambdaTolerance = 0.02;
options.relativeFrequencyTolerance = 0.02;
options.search.lambdaMin = 0.0;
options.search.lambdaMax = 2000.0;
options.search.scanStep = 25.0;
options.search.tolerance = 1.0;
options.search.maxBisections = 24;
options.search.stabilityTolerance = 1.0e-7;

audit = assessPinhoFlutterOrderConvergence( ...
    benchmark.pinho, orders, options);
disp(audit.table);
fprintf("status=%s, trusted lambda=%g\n", ...
    audit.status, audit.trustedLambda);
writetable(audit.table, fullfile(outputDir, ...
    "ganapathi_ab2_Rb2_order_convergence.csv"));
