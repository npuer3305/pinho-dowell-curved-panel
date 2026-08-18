%TEST_MODAL_REDUCTION 检查平移多项式力和切线投影。
clear; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

model = buildCurvedPanelModel(azzouz2005PanelConfig(1.0, 120.0, 2, 1));
equilibrium = solveStaticEquilibrium(model);
assert(equilibrium.converged);
reduced = buildModalReducedModel(model, equilibrium.q, 4);

x = 1.0e-4 * sin((1:reduced.ndof).');
q = equilibrium.q + reduced.Phi * x;
fullProjected = reduced.Phi.' * (internalForce(model, q) ...
    + model.Ka * q - model.Fstatic);

X2 = x * x.';
r = reduced.ndof;
X3 = reshape(x, r, 1, 1) .* reshape(x, 1, r, 1) ...
    .* reshape(x, 1, 1, r);
reducedForce = reduced.r0 + reduced.K * x ...
    + reshape(reduced.T2, r, []) * X2(:) ...
    + reshape(reduced.T3, r, []) * X3(:);

relativeError = norm(fullProjected - reducedForce) ...
    / max(1.0, norm(fullProjected));
assert(relativeError < 1.0e-10, ...
    "降阶多项式内力不匹配：%.3e", relativeError);
assert(norm(reduced.M - eye(r), "fro") < 1.0e-10, ...
    "简化模态必须进行质量归一化。");

fprintf("test_modal_reduction 已通过。相对误差=%.3e\n", relativeError);
