%TEST_PINHO_BOUNDARY_FLUTTER边界强制和Dowell退化。
clear; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

% CCCC：面内场和横向位移/坡度均消失。
cfg = pinhoFlutterPanelConfig("CCCC", 0.0, 100.0, 4, 4);
basis = makeRitzSet(cfg.ritz.mMax, cfg.ritz.nMax, cfg.domain, cfg.ritz);
samples = [
    0.0,                  0.37*cfg.domain.b, 1;
    cfg.domain.a,         0.37*cfg.domain.b, 1;
    0.41*cfg.domain.a,    0.0,              2;
    0.41*cfg.domain.a,    cfg.domain.b,     2
];
for i = 1:size(samples, 1)
    values = evalSineBasis(basis, samples(i, 1), samples(i, 2));
    assert(norm(values.u.phi, inf) < 1.0e-10);
    assert(norm(values.v.phi, inf) < 1.0e-10);
    assert(norm(values.w.phi, inf) < 1.0e-10);
    if samples(i, 3) == 1
        assert(norm(values.w.d1, inf) < 1.0e-9);
    else
        assert(norm(values.w.d2, inf) < 1.0e-9);
    end
end

% CFFF：仅钳位xi1=0；相反/自由边保持非零
% 边界插值模态。
cfg = pinhoFlutterPanelConfig("CFFF", 0.0, 100.0, 5, 5);
basis = makeRitzSet(cfg.ritz.mMax, cfg.ritz.nMax, cfg.domain, cfg.ritz);
left = evalSineBasis(basis, 0.0, 0.43*cfg.domain.b);
assert(norm(left.u.phi, inf) < 1.0e-10);
assert(norm(left.v.phi, inf) < 1.0e-10);
assert(norm(left.w.phi, inf) < 1.0e-10);
assert(norm(left.w.d1, inf) < 1.0e-9);
right = evalSineBasis(basis, cfg.domain.a, 0.43*cfg.domain.b);
assert(norm(right.w.phi, inf) > 1.0e-3);

% 任意边界分支已禁用完整张量。  其预计的
% 然而，三次力必须等于直接全阶求积。
cfg = pinhoFlutterPanelConfig("CFFF", 0.0, 100.0, 3, 4);
cfg.quad.nx = 12;
cfg.quad.ny = 12;
model = buildCurvedPanelModel(cfg);
assert(~model.nl.enabled);
reduced = buildModalReducedModel(model, zeros(model.ndof, 1), 4);
x = 2.0e-6 * sin((1:reduced.ndof).');
q = reduced.Phi * x;
fullProjected = reduced.Phi.' * (internalForce(model, q) ...
    + model.Ka*q-model.Fstatic);
X2 = x*x.';
r = reduced.ndof;
X3 = reshape(x, r, 1, 1) .* reshape(x, 1, r, 1) ...
    .* reshape(x, 1, 1, r);
reducedForce = reduced.r0 + reduced.K*x ...
    + reshape(reduced.T2, r, [])*X2(:) ...
    + reshape(reduced.T3, r, [])*X3(:);
forceError = norm(fullProjected-reducedForce) ...
    / max(1.0, norm(fullProjected));
assert(forceError < 1.0e-10, ...
    "CFFF 预计非线性力不匹配：%.3e", forceError);

% 收敛的富集SSSS基必须退化为平坦Dowell
% 临界pressure（lambda_cr=515，m=1:8Navier接受）。
cfg = pinhoFlutterPanelConfig("SSSS", 0.0, 100.0, 6, 4);
cfg.quad.nx = 18;
cfg.quad.ny = 14;
model = buildCurvedPanelModel(cfg);
search.lambdaMin = 500.0;
search.lambdaMax = 530.0;
search.scanStep = 5.0;
search.tolerance = 0.5;
search.maxBisections = 8;
critical = findPinhoFlutterCriticalLambda(model, search);
assert(abs(critical.lambda - 515.0) < 1.0, ...
    "富集 SSSS临界lambda没有收敛到Dowell：%.6g", ...
    critical.lambda);

undeformed = findPinhoUndeformedCriticalLambda(model, search);
assert(abs(undeformed.lambda-critical.lambda) < 0.6, ...
    "未变形线性求解结果与零载荷续接结果不一致。");
windowOptions.lambdaMin = 500.0;
windowOptions.lambdaMax = 530.0;
windowOptions.scanStep = 5.0;
windowOptions.boundaryTolerance = 0.5;
windows = scanPinhoUndeformedFlutterWindows(model, windowOptions);
assert(height(windows.windows) == 1);
assert(abs(windows.windows.lambdaStart(1)-critical.lambda) < 1.0);

fprintf("test_pinho_boundary_flutter 已通过。 lambda_cr = %.6f\n", ...
    critical.lambda);
