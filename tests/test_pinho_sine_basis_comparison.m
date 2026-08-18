%TEST_PINHO_SINE_BASIS_COMPARISON Trigonometric-basis controlled checks.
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

% Both trigonometric choices use exactly the same transverse sin-sin space.
x = 0.37*cfgNavier.domain.a;
y = 0.43*cfgNavier.domain.b;
vNavier = evalSineBasis(navier, x, y);
vSine = evalSineBasis(sine, x, y);
fields = ["phi", "d1", "d2", "d11", "d22", "d12"];
for k = 1:numel(fields)
    name = fields(k);
    assert(norm(vNavier.w.(name)-vSine.w.(name), inf) < 1.0e-12, ...
        "Transverse Navier and all-sine spaces differ in %s.", name);
end

% The in-plane spaces intentionally impose different edge constraints.
atYEdgeNavier = evalSineBasis(navier, x, 0.0);
atYEdgeSine = evalSineBasis(sine, x, 0.0);
assert(norm(atYEdgeNavier.u.phi, inf) > 1.0e-6, ...
    "Navier u must slide on a y edge.");
assert(norm(atYEdgeSine.u.phi, inf) < 1.0e-12, ...
    "All-sine u must vanish on a y edge.");

% In the flat linear limit, u/v decouple and both transverse sine choices
% must recover the same Dowell critical pressure at equal modal order.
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

fprintf(['test_pinho_sine_basis_comparison passed. ', ...
    'lambda_nav=%.6f, lambda_sine=%.6f, lambda_Dowell=%.6f\n'], ...
    criticalNavier.lambda, criticalSine.lambda, criticalDowell.lambda);
