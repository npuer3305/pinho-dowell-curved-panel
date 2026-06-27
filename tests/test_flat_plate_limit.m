%TEST_FLAT_PLATE_LIMIT Basic checks for the flat-plate limit.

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

geom = pinhoGeometryAt(cfg.surface, 0.37 * cfg.domain.a, 0.41 * cfg.domain.b, cfg.domain);
assert(norm(geom.bCov, "fro") < 1.0e-8, "Flat plate curvature should be zero.");
assert(abs(geom.sqrtA - 1.0) < 1.0e-8, "Flat plate area factor should be one.");

model = buildCurvedPanelModel(cfg);
assert(norm(model.M - model.M.', "fro") / norm(model.M, "fro") < 1.0e-12, "M must be symmetric.");
assert(norm(model.Ks - model.Ks.', "fro") / norm(model.Ks, "fro") < 1.0e-12, "Ks must be symmetric.");

mEig = eig(model.M);
assert(all(mEig > 0), "Mass matrix must be positive definite.");

q0 = zeros(model.ndof, 1);
assert(norm(internalForce(model, q0)) < 1.0e-9, "Internal force must vanish at q=0.");

q = zeros(model.ndof, 1);
q(model.dofs.w(1)) = 1.0e-5;
f1 = nonlinearForce(model, q);
f2 = nonlinearForce(model, 2.0 * q);
assert(norm(f2) > norm(f1), "Nonlinear force should grow with amplitude.");

fprintf("test_flat_plate_limit passed. ndof = %d\n", model.ndof);
