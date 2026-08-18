%TEST_MASS_CONDITIONING Scale, whiten, and rank-reveal enriched dynamics.
clear; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

% The dimensional enriched mass matrix is poorly scaled because C1
% displacement and slope enrichments carry different coordinate units.
cfg = pinhoFlutterPanelConfig("SSSS", 5.0, 100.0, 6, 4);
cfg.quad.nx = 18;
cfg.quad.ny = 16;
model = buildCurvedPanelModel(cfg);
assert(rcond(model.M) < 1.0e-10, ...
    "This regression case must exercise a poorly scaled raw mass matrix.");

options.inplaneInertia = "retain";
[state, Kconditioned, Cconditioned, reduction] = ...
    linearStateMatrixAt(model, zeros(model.ndof, 1), options);
diagnostics = reduction.massConditioning;
r = diagnostics.retainedRank;

assert(diagnostics.enabled);
assert(diagnostics.removedRank == 0, ...
    "The conservative default threshold must not delete the 6x4 space.");
assert(diagnostics.scaledReciprocalCondition > 1.0e-7, ...
    "Diagonal mass scaling did not remove the dimensional scale defect.");
assert(diagnostics.whiteningError < 1.0e-10, ...
    "Mass whitening error is too large: %.3e", ...
    diagnostics.whiteningError);
assert(norm(reduction.M-eye(r), "fro") < 1.0e-12);
assert(all(size(state) == [2*r, 2*r]));
assert(all(size(Kconditioned) == [r, r]));
assert(all(size(Cconditioned) == [r, r]));

% Every linear combination of the transformed coordinates remains in the
% original admissible SSSS space.  In particular w must vanish on all
% four edges after mapping back to the physical Ritz coordinates.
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
        "Mass-coordinate transformation violated the w boundary.");
end

stability = pinhoFlutterLinearStability( ...
    model, zeros(model.ndof, 1), options);
assert(stability.relativeQuadraticEigenResidual < 1.0e-10, ...
    "Conditioned quadratic eigen residual is too large: %.3e", ...
    stability.relativeQuadraticEigenResidual);

% A deliberately stronger threshold must remove only the near-dependent
% combinations and still return an identity mass matrix.
aggressive = options;
aggressive.massConditioning.relativeRankTolerance = 1.0e-5;
[~, ~, ~, reducedRank] = linearStateMatrixAt( ...
    model, zeros(model.ndof, 1), aggressive);
assert(reducedRank.massConditioning.removedRank > 0, ...
    "The rank-revealing regression did not remove a known weak direction.");
assert(norm(reducedRank.M-eye(size(reducedRank.M)), "fro") < 1.0e-12);

% Modal construction must use the same conditioned source space but return
% physical Ritz vectors that are jointly mass-normalized.
modal = buildModalReducedModel(model, zeros(model.ndof, 1), 6);
assert(norm(modal.M-eye(6), "fro") < 1.0e-10);
assert(modal.massConditioning.whiteningError < 1.0e-10);

% The full nonlinear time integrator must accept and return physical Ritz
% coordinates even though its RK4 state is mass-whitened internally.
model.cfg.time.dt = 1.0e-6;
qInitial = 1.0e-8*sin((1:model.ndof).');
response = simulateResponse( ...
    model, [0.0, 2.0e-6], qInitial, [], []);
assert(all(size(response.q) == [3, model.ndof]));
assert(all(isfinite(response.q), "all"));
assert(response.initialProjectionError < 1.0e-8);
assert(response.massConditioning.whiteningError < 1.0e-10);

fprintf([ ...
    'test_mass_conditioning passed. raw rcond=%.3e, scaled rcond=%.3e, ' ...
    'retained=%d/%d.\n'], ...
    diagnostics.rawReciprocalCondition, ...
    diagnostics.scaledReciprocalCondition, ...
    diagnostics.retainedRank, diagnostics.originalSize);
