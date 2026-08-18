%TEST_MODAL_REDUCTION Check shifted polynomial force and tangent projection.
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
    "Reduced polynomial force mismatch: %.3e", relativeError);
assert(norm(reduced.M - eye(r), "fro") < 1.0e-10, ...
    "Reduced modes must be mass normalized.");

fprintf("test_modal_reduction passed. relative error = %.3e\n", relativeError);
