%TEST_FLUTTER_CONVERGENCE_DIAGNOSTICS 全局赋值和Ritz 嵌套。
clear; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

cost = [4,1,3;2,0,5;3,2,2];
[assignment, totalCost] = minimumCostModeAssignment(cost);
assert(isequal(assignment, [2;1;3]));
assert(abs(totalCost-5.0) < eps);

% Ganapathi & 瓦拉丹方程。 (12) 也抑制切向FSDT
% 在简支边上旋转。
spec.boundaryModel = "Ganapathi_SSSS";
spec.aOverB = 2.0;
spec.aOverH = 200.0;
spec.HOverH = 6.35083269;
spec.Mach = 5.0;
spec.dampingParameter = 0.0;
spec.dowellInplaneCondition = "restrained";
orders.mMax = 3;
orders.nMax = 2;
benchmark = literatureFlutterBenchmarkConfig(spec, orders);
basis = makeRitzSet(3, 2, benchmark.pinho.domain, ...
    benchmark.pinho.ritz);
xEdge = evalSineBasis(basis, 0.0, 0.37*benchmark.pinho.domain.b);
yEdge = evalSineBasis(basis, ...
    0.41*benchmark.pinho.domain.a, 0.0);
assert(norm(xEdge.thetaY.phi, inf) < 1.0e-12);
assert(norm(yEdge.thetaX.phi, inf) < 1.0e-12);

% 具有相同的正交性，富集张量积集合恰好是
% 嵌套在矩阵级别，即使它们的全局DOF排序发生变化。
cfg = pinhoFlutterPanelConfig("SSSS", 0.0, 100.0, 2, 2);
cfg.quad.nx = 14;
cfg.quad.ny = 14;
coarse = buildCurvedPanelModel(cfg);
cfg.ritz.mMax = 3;
cfg.ritz.nMax = 3;
fine = buildCurvedPanelModel(cfg);
audit = auditNestedRitzModels(coarse, fine);
assert(audit.maximumRelativeError < 1.0e-12, ...
    "嵌套 Ritz 子矩阵误差为%.3e。", ...
    audit.maximumRelativeError);

% 简短的平板阶次审核会执行可信结果门。
baseCfg = pinhoFlutterPanelConfig("SSSS", 0.0, 100.0, 4, 3);
convergenceOptions.requiredConsecutive = 1;
convergenceOptions.relativeLambdaTolerance = 0.10;
convergenceOptions.relativeFrequencyTolerance = 0.10;
convergenceOptions.search.lambdaMin = 500.0;
convergenceOptions.search.lambdaMax = 530.0;
convergenceOptions.search.scanStep = 5.0;
convergenceOptions.search.tolerance = 1.0;
result = assessPinhoFlutterOrderConvergence( ...
    baseCfg, [4,3;6,4], convergenceOptions);
assert(result.converged);
assert(isfinite(result.trustedLambda));
assert(all(result.table.nestingError(2:end) < 1.0e-12));
assert(all(result.table.retainedRank == result.table.originalRank));

fprintf([ ...
    'test_flutter_convergence_diagnostics 已通过。 ' ...
    '可信平板 lambda=%.6f.\n'], result.trustedLambda);
