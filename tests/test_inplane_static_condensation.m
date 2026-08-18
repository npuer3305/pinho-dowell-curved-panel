%TEST_INPLANE_STATIC_CONDENSATION Verify Azzouz-style u/v inertia removal.
clear; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

% A flat, unloaded reference state is sufficient to test the Schur
% reduction itself and keeps this unit test independent of the much more
% expensive aerodynamic continuation tests.
cfg = pinhoFlutterPanelConfig("SSSS", 0.0, 0.0, 4, 3);
model = buildCurvedPanelModel(cfg);
staticResult = solveStaticEquilibrium(model, zeros(model.ndof, 1));
assert(staticResult.converged);

reduced = condensePinhoInplaneDynamics(model, staticResult.q);
assert(reduced.applied);
assert(size(reduced.M, 1) == model.nMode);
assert(size(reduced.K, 1) == model.nMode);
assert(reduced.inplaneTangentRank == 2*model.nMode);

% The reconstructed perturbation must satisfy incremental in-plane
% equilibrium to round-off for an arbitrary transverse perturbation.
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

fprintf("test_inplane_static_condensation passed. reduced DOF = %d\n", ...
    model.nMode);
