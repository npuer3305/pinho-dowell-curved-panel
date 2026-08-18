%TEST_NAVIER_BASIS 特定领域Azzouz 简支边界检查。
clear; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

cfg = azzouz2005PanelConfig(0.0, 0.0, 4, 2);
basis = makeRitzSet(cfg.ritz.mMax, cfg.ritz.nMax, cfg.domain, cfg.ritz);
assert(strcmp(string(basis.kind), "navier"));

y = 0.37 * cfg.domain.b;
x = 0.41 * cfg.domain.a;
for xEdge = [0.0, cfg.domain.a]
    vals = evalSineBasis(basis, xEdge, y);
    assert(norm(vals.u.phi, inf) < 1.0e-12, "u 必须在 x 边上消失。");
    assert(norm(vals.w.phi, inf) < 1.0e-12, "w 必须在 x 边上消失。");
    assert(norm(vals.thetaY.phi, inf) < 1.0e-12, ...
        "thetaY 必须在简支 x 边上消失。");
end
for yEdge = [0.0, cfg.domain.b]
    vals = evalSineBasis(basis, x, yEdge);
    assert(norm(vals.v.phi, inf) < 1.0e-12, "v 必须在 y 边上消失。");
    assert(norm(vals.w.phi, inf) < 1.0e-12, "w 必须在 y 边上消失。");
    assert(norm(vals.thetaX.phi, inf) < 1.0e-12, ...
        "thetaX 必须在简支 y 边上消失。");
end

% 面内位移是故意在横向对上自由的
% 边缘；这将Azzouz约束与旧模型区分开来。
vals = evalSineBasis(basis, x, 0.0);
assert(norm(vals.u.phi, inf) > 1.0e-6, "u 不得限制在 y 边上。");
vals = evalSineBasis(basis, 0.0, y);
assert(norm(vals.v.phi, inf) > 1.0e-6, "v 不得约束在 x 边上。");

% FSDT 旋转空间必须与每个保留的横向完全配对
% 波；否则，最高的 w 波将获得人工横向剪切。
vals = evalSineBasis(basis, x, y);
kx = basis.m*pi/basis.a;
ky = basis.n*pi/basis.b;
assert(norm(vals.w.d1-kx.*vals.thetaX.phi, inf) < 1.0e-11);
assert(norm(vals.w.d2-ky.*vals.thetaY.phi, inf) < 1.0e-11);

fprintf("test_navier_basis 已通过。 nMode = %d\n", basis.count);
