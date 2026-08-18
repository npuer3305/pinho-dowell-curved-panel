%TEST_MASS_CONDITIONING 缩放、白化和秩揭示富集动力系统。
clear; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

% 多维质量矩阵的缩放效果很差，因为 C1
% 位移和坡度富集具有不同的坐标单位。
cfg = pinhoFlutterPanelConfig("SSSS", 5.0, 100.0, 6, 4);
cfg.quad.nx = 18;
cfg.quad.ny = 16;
model = buildCurvedPanelModel(cfg);
assert(rcond(model.M) < 1.0e-10, ...
    "此回归案例必须使用尺度差异明显的原始质量矩阵。");

options.inplaneInertia = "retain";
[state, Kconditioned, Cconditioned, reduction] = ...
    linearStateMatrixAt(model, zeros(model.ndof, 1), options);
diagnostics = reduction.massConditioning;
r = diagnostics.retainedRank;

assert(diagnostics.enabled);
assert(diagnostics.removedRank == 0, ...
    "保守的默认阈值不得删除 6x4 空间。");
assert(diagnostics.scaledReciprocalCondition > 1.0e-7, ...
    "对角质量缩放并没有消除尺寸尺度缺陷。");
assert(diagnostics.whiteningError < 1.0e-10, ...
    "质量白化误差过大：%.3e", ...
    diagnostics.whiteningError);
assert(norm(reduction.M-eye(r), "fro") < 1.0e-12);
assert(all(size(state) == [2*r, 2*r]));
assert(all(size(Kconditioned) == [r, r]));
assert(all(size(Cconditioned) == [r, r]));

% 变换后的坐标的每个线性组合都保留在
% 原来容许SSSS空格。  特别是 w 必须消失于所有
% 映射回物理Ritz坐标后的四个边。
z = sin((1:r).');
q = reduction.transform*z;
samples = [
    0.0, 0.37*cfg.domain.b;
    cfg.domain.a, 0.37*cfg.domain.b;
    0.41*cfg.domain.a, 0.0;
    0.41*cfg.domain.a, cfg.domain.b
];
for k = 1:size(samples, 1)
    displacement = evaluateDisplacementAt( ...
        model, samples(k, 1), samples(k, 2), q);
    assert(abs(displacement(3)) < 1.0e-9, ...
        "质量坐标变换违反了 w 边界。");
end

stability = pinhoFlutterLinearStability( ...
    model, zeros(model.ndof, 1), options);
assert(stability.relativeQuadraticEigenResidual < 1.0e-10, ...
    "条件二次特征残差太大：%.3e", ...
    stability.relativeQuadraticEigenResidual);

% 故意设置更强的阈值必须仅删除近依赖的
% 组合并仍然返回单位质量矩阵。
aggressive = options;
aggressive.massConditioning.relativeRankTolerance = 1.0e-5;
[~, ~, ~, reducedRank] = linearStateMatrixAt( ...
    model, zeros(model.ndof, 1), aggressive);
assert(reducedRank.massConditioning.removedRank > 0, ...
    "秩揭示回归并没有消除已知的弱方向。");
assert(norm(reducedRank.M-eye(size(reducedRank.M)), "fro") < 1.0e-12);

% 模态构造必须使用相同的条件源空间但返回
% 联合质量归一化的物理Ritz向量。
modal = buildModalReducedModel(model, zeros(model.ndof, 1), 6);
assert(norm(modal.M-eye(6), "fro") < 1.0e-10);
assert(modal.massConditioning.whiteningError < 1.0e-10);

% 全非线性时间积分器必须接受并返回物理Ritz
% 即使其RK4状态是内部质量白化的，坐标也是如此。
model.cfg.time.dt = 1.0e-6;
qInitial = 1.0e-8*sin((1:model.ndof).');
response = simulateResponse( ...
    model, [0.0, 2.0e-6], qInitial, [], []);
assert(all(size(response.q) == [3, model.ndof]));
assert(all(isfinite(response.q), "all"));
assert(response.initialProjectionError < 1.0e-8);
assert(response.massConditioning.whiteningError < 1.0e-10);

fprintf([ ...
    'test_mass_conditioning 已通过。原始 rcond=%.3e，缩放 rcond=%.3e，' ...
    '保留=%d/%d.\n'], ...
    diagnostics.rawReciprocalCondition, ...
    diagnostics.scaledReciprocalCondition, ...
    diagnostics.retainedRank, diagnostics.originalSize);
