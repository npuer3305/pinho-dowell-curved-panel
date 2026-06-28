%TEST_FLAT_PLATE_LIMIT Basic checks for the flat-plate limit.
% 平板退化测试：确认 Pinho 几何、质量矩阵、线性刚度和非线性内力基本正确。

clear; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

cfg = defaultPanelConfig();
cfg.surface.kind = "flat";
cfg.aero.enabled = false;
cfg.structural.zeta = 0.0;
cfg.ritz.mMax = 2;
cfg.ritz.nMax = 2;
cfg.quad.nx = 8;
cfg.quad.ny = 8;

% 平板时曲率应为零，面积雅可比应为一。
geom = pinhoGeometryAt(cfg.surface, 0.37 * cfg.domain.a, 0.41 * cfg.domain.b, cfg.domain);
assert(norm(geom.bCov, "fro") < 1.0e-8, "Flat plate curvature should be zero.");
assert(abs(geom.sqrtA - 1.0) < 1.0e-8, "Flat plate area factor should be one.");

model = buildCurvedPanelModel(cfg);
% 保守结构部分的质量和刚度矩阵应保持对称。
assert(norm(model.M - model.M.', "fro") / norm(model.M, "fro") < 1.0e-12, "M must be symmetric.");
assert(norm(model.Ks - model.Ks.', "fro") / norm(model.Ks, "fro") < 1.0e-12, "Ks must be symmetric.");

mEig = eig(model.M);
assert(all(mEig > 0), "Mass matrix must be positive definite.");

% 零位移状态下结构内力应为零。
q0 = zeros(model.ndof, 1);
assert(norm(internalForce(model, q0)) < 1.0e-9, "Internal force must vanish at q=0.");

% 张量预计算内力必须与原积分点循环结果一致。
qCheck = 1.0e-5 * sin((1:model.ndof).');
fFast = internalForce(model, qCheck);
fRef = internalForceQuadrature(model, qCheck);
relErr = norm(fFast - fRef) / max(1.0, norm(fRef));
assert(relErr < 1.0e-9, "Precomputed nonlinear force must match quadrature force.");

% von Karman 非线性内力随振幅增大而增大。
q = zeros(model.ndof, 1);
q(model.dofs.w(1)) = 1.0e-5;
f1 = nonlinearForce(model, q);
f2 = nonlinearForce(model, 2.0 * q);
assert(norm(f2) > norm(f1), "Nonlinear force should grow with amplitude.");

fprintf("test_flat_plate_limit passed. ndof = %d\n", model.ndof);
