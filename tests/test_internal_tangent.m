%TEST_INTERNAL_TANGENT Compare the consistent tangent with finite differences.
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
    "Consistent tangent finite-difference error is too large: %.3e", relativeError);
assert(norm(K - K.', "fro") / norm(K, "fro") < 1.0e-12, ...
    "Structural tangent must be symmetric.");

fprintf("test_internal_tangent passed. relative error = %.3e\n", relativeError);
