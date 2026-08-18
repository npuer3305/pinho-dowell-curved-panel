%TEST_INTERNAL_TANGENT 比较一致正切与有限差分。
clear; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

cfg = azzouz2005PanelConfig(1.0, 120.0, 2, 1);
cfg.quad.nx = 10;
cfg.quad.ny = 8;
model = buildCurvedPanelModel(cfg);

q = 2.0e-5 * sin((1:model.ndof).');
K = internalTangent(model, q);
Kfd = zeros(model.ndof);
step = 2.0e-8;
for j = 1:model.ndof
    dq = zeros(model.ndof, 1);
    dq(j) = step;
    Kfd(:, j) = (internalForce(model, q + dq) ...
        - internalForce(model, q - dq)) / (2.0 * step);
end

relativeError = norm(K - Kfd, "fro") / max(1.0, norm(Kfd, "fro"));
assert(relativeError < 2.0e-6, ...
    "一致正切有限差分误差太大：%.3e", relativeError);
assert(norm(K - K.', "fro") / norm(K, "fro") < 1.0e-12, ...
    "结构切线必须对称。");

fprintf("test_internal_tangent 已通过。相对误差=%.3e\n", relativeError);
