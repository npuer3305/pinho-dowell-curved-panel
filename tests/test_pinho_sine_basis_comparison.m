%TEST_PINHO_SINE_BASIS_COMPARISON 基于三角函数的控制检查。
clear; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

cfgNavier = pinhoFlutterPanelConfig("SSSS", 0.0, 100.0, 4, 3);
cfgNavier.ritz.basis = "navier";
navier = makeRitzSet(cfgNavier.ritz.mMax, cfgNavier.ritz.nMax, ...
    cfgNavier.domain, cfgNavier.ritz);

cfgSine = cfgNavier;
cfgSine.ritz.basis = "sine";
sine = makeRitzSet(cfgSine.ritz.mMax, cfgSine.ritz.nMax, ...
    cfgSine.domain, cfgSine.ritz);

% 两种三角函数选择都使用完全相同的横向正弦空间。
x = 0.37*cfgNavier.domain.a;
y = 0.43*cfgNavier.domain.b;
vNavier = evalSineBasis(navier, x, y);
vSine = evalSineBasis(sine, x, y);
fields = ["phi", "d1", "d2", "d11", "d22", "d12"];
for k = 1:numel(fields)
    name = fields(k);
    assert(norm(vNavier.w.(name)-vSine.w.(name), inf) < 1.0e-12, ...
        "横向Navier和全正弦空间的不同之处在于%s。", name);
end

% 面内空间有意施加不同的边缘约束。
atYEdgeNavier = evalSineBasis(navier, x, 0.0);
atYEdgeSine = evalSineBasis(sine, x, 0.0);
assert(norm(atYEdgeNavier.u.phi, inf) > 1.0e-6, ...
    "Navier 基中的 u 必须在 y 边上滑动。");
assert(norm(atYEdgeSine.u.phi, inf) < 1.0e-12, ...
    "全正弦 u 必须在 y 边上消失。");

% 在平坦线性极限中，u/v 解耦和两个横向正弦选择
% 必须在相同的模态阶次下恢复相同的Dowell临界压力。
search.lambdaMin = 500.0;
search.lambdaMax = 530.0;
search.scanStep = 5.0;
search.tolerance = 0.5;
search.maxBisections = 8;
search.inplaneInertia = "neglect";

modelNavier = buildCurvedPanelModel(cfgNavier);
modelSine = buildCurvedPanelModel(cfgSine);
criticalNavier = findPinhoFlutterCriticalLambda(modelNavier, search);
criticalSine = findPinhoFlutterCriticalLambda(modelSine, search);

dowellCfg = defaultPinhoDowellConfig();
dowellCfg.streamwiseModes = 4;
dowellCfg.spanwiseModes = 1:3;
dowellCfg.gammaX = 0.0;
dowellCfg.gammaY = 0.0;
dowellCfg.muOverM = 0.01;
dowellCfg.acceptanceArithmetic = "critical";
dowellModel = buildPinhoDowellRitzModel(dowellCfg);
criticalDowell = findPinhoDowellCriticalLambda(dowellModel, search);

assert(abs(criticalNavier.lambda-criticalSine.lambda) < 0.6);
assert(abs(criticalNavier.lambda-criticalDowell.lambda) < 0.6);

fprintf(['test_pinho_sine_basis_comparison 已通过。 ', ...
    'lambda_nav=%.6f, lambda_sine=%.6f, lambda_Dowell=%.6f\n'], ...
    criticalNavier.lambda, criticalSine.lambda, criticalDowell.lambda);
