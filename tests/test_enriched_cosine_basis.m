%TEST_ENRICHED_COSINE_BASIS 检查 ShellPy 风格的富集余弦Ritz 基函数。
% 默认 S/S 边界下，u/v 的 C0 基和 w 的 C1 基都应在边界处满足位移为零。
clear; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

cfg = defaultPanelConfig();
cfg.ritz.mMax = 4;
cfg.ritz.nMax = 3;

basis = makeRitzSet(cfg.ritz.mMax, cfg.ritz.nMax, cfg.domain, cfg.ritz);
assert(strcmp(string(basis.kind), "enrichedCosine"), "默认Ritz 基函数必须是富集余弦。");

% xi1/xi2 四条边界分别检查，边界位移模态值应为零。
edgeSamples = [
    0.0,            0.37 * cfg.domain.b;
    cfg.domain.a,   0.37 * cfg.domain.b;
    0.41 * cfg.domain.a, 0.0;
    0.41 * cfg.domain.a, cfg.domain.b
];

for k = 1:size(edgeSamples, 1)
    vals = evalSineBasis(basis, edgeSamples(k, 1), edgeSamples(k, 2));
    assert(norm(vals.u.phi, inf) < 1.0e-12, "C0 u 基函数必须在 S/S 边界上为零。");
    assert(norm(vals.v.phi, inf) < 1.0e-12, "C0 v 基函数必须在 S/S 边界上为零。");
    assert(norm(vals.w.phi, inf) < 1.0e-12, "C1 w 基函数必须在 S/S 边界上为零。");
end

% 内点处至少应有非零基函数值，避免误把基函数整体压成零。
vals = evalSineBasis(basis, 0.31 * cfg.domain.a, 0.47 * cfg.domain.b);
assert(norm(vals.u.phi, inf) > 1.0e-6, "C0 u 基在域内应不为零。");
assert(norm(vals.v.phi, inf) > 1.0e-6, "C0 v 基在域内应不为零。");
assert(norm(vals.w.phi, inf) > 1.0e-6, "C1 w 基在域内应不为零。");

fprintf("test_enriched_cosine_basis 已通过。 nMode = %d\n", basis.count);
