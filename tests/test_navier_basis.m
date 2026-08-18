%TEST_NAVIER_BASIS Field-specific Azzouz simply-supported boundary checks.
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
    assert(norm(vals.u.phi, inf) < 1.0e-12, "u must vanish on x edges.");
    assert(norm(vals.w.phi, inf) < 1.0e-12, "w must vanish on x edges.");
    assert(norm(vals.thetaY.phi, inf) < 1.0e-12, ...
        "thetaY must vanish on simply supported x edges.");
end
for yEdge = [0.0, cfg.domain.b]
    vals = evalSineBasis(basis, x, yEdge);
    assert(norm(vals.v.phi, inf) < 1.0e-12, "v must vanish on y edges.");
    assert(norm(vals.w.phi, inf) < 1.0e-12, "w must vanish on y edges.");
    assert(norm(vals.thetaX.phi, inf) < 1.0e-12, ...
        "thetaX must vanish on simply supported y edges.");
end

% In-plane displacement is intentionally free on the transverse pair of
% edges; this distinguishes the Azzouz constraints from the old model.
vals = evalSineBasis(basis, x, 0.0);
assert(norm(vals.u.phi, inf) > 1.0e-6, "u must not be constrained on y edges.");
vals = evalSineBasis(basis, 0.0, y);
assert(norm(vals.v.phi, inf) > 1.0e-6, "v must not be constrained on x edges.");

% FSDT rotation spaces must pair exactly with every retained transverse
% wave; otherwise the highest w wave acquires artificial transverse shear.
vals = evalSineBasis(basis, x, y);
kx = basis.m*pi/basis.a;
ky = basis.n*pi/basis.b;
assert(norm(vals.w.d1-kx.*vals.thetaX.phi, inf) < 1.0e-11);
assert(norm(vals.w.d2-ky.*vals.thetaY.phi, inf) < 1.0e-11);

fprintf("test_navier_basis passed. nMode = %d\n", basis.count);
