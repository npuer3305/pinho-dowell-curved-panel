%TEST_TRANSVERSE_MODE_MASK Symmetry-restricted transverse stability space.
clear; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

cfg = pinhoFlutterPanelConfig("CCCC", 0.0, 100.0, 4, 3);
model = buildCurvedPanelModel(cfg);
q0 = zeros(model.ndof, 1);

base.inplaneInertia = "neglect";
full = pinhoFlutterLinearStability(model, q0, base);

allModes = base;
allModes.transverseModeMask = true(model.nMode, 1);
fullThroughMask = pinhoFlutterLinearStability(model, q0, allModes);
assert(abs(full.maxReal-fullThroughMask.maxReal) < 1.0e-9);

symmetric = base;
symmetric.transverseModeMask = mod(model.basis.n, 2) == 1;
restricted = pinhoFlutterLinearStability(model, q0, symmetric);
assert(restricted.reduction.transverseModeRestrictionApplied);
assert(size(restricted.reduction.K, 1) == ...
    sum(symmetric.transverseModeMask));

excluded = model.dofs.w(~symmetric.transverseModeMask);
assert(norm(restricted.leadingFullDisplacement(excluded), inf) ...
    < 1.0e-12);

bad = symmetric;
bad.inplaneInertia = "retain";
failedAsExpected = false;
try
    pinhoFlutterLinearStability(model, q0, bad);
catch exception
    failedAsExpected = strcmp(exception.identifier, ...
        "linearStateMatrixAt:transverseProjectionInertia");
end
assert(failedAsExpected);

fprintf("test_transverse_mode_mask passed. retained %d of %d w modes.\n", ...
    sum(symmetric.transverseModeMask), model.nMode);
