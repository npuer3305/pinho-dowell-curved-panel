%TEST_INPLANE_STATIC_CONDENSATION验证Azzouz式u/v惯性消除。
clear; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

% 平坦、无负载的参考状态足以测试 Schur
% 减少本身并使该单元测试独立于更多
% 昂贵的空气动力学继续测试。
cfg = pinhoFlutterPanelConfig("SSSS", 0.0, 0.0, 4, 3);
model = buildCurvedPanelModel(cfg);
staticResult = solveStaticEquilibrium(model, zeros(model.ndof, 1));
assert(staticResult.converged);

reduced = condensePinhoInplaneDynamics(model, staticResult.q);
assert(reduced.applied);
assert(size(reduced.M, 1) == model.nMode);
assert(size(reduced.K, 1) == model.nMode);
assert(reduced.inplaneTangentRank == 2*model.nMode);

% 重建的扰动必须满足增量面内
% 任意横向扰动的平衡到四舍五入。
rng(7);
dw = randn(model.nMode, 1);
dq = reduced.transform * dw;
inplaneResidual = reduced.fullTangent( ...
    reduced.inplaneDofs, :) * dq;
scale = max(norm(reduced.fullTangent, "fro") * norm(dq), eps);
assert(norm(inplaneResidual) / scale < 1.0e-11);

options.inplaneInertia = "neglect";
stability = pinhoFlutterLinearStability(model, staticResult.q, options);
assert(size(stability.stateMatrix, 1) == 2*model.nMode);
assert(numel(stability.leadingFullDisplacement) == model.ndof);

fprintf("test_inplane_static_condensation 已通过。降阶自由度 = %d\n", ...
    model.nMode);
