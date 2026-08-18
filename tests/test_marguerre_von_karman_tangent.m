%TEST_MARGUERRE_VON_KARMAN_TANGENT Check the optional Azzouz kinematics.
clear; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

cfg = pinhoFlutterPanelConfig("SSSS", 5.0, 100.0, 3, 2);
cfg.nonlinear.kinematics = "marguerreVonKarman";
cfg.nonlinear.precomputeTensors = false;
model = buildCurvedPanelModel(cfg);

rng(19);
q = 2.0e-5 * randn(model.ndof, 1);
dq = randn(model.ndof, 1);
dq = dq / norm(dq);
step = 2.0e-8;

analytic = internalTangent(model, q) * dq;
finiteDifference = (internalForce(model, q + step*dq) ...
    - internalForce(model, q - step*dq)) / (2.0*step);
relativeError = norm(analytic-finiteDifference) ...
    / max(norm(finiteDifference), eps);
assert(relativeError < 2.0e-7);

% Marguerre-vK nonlinear strain depends only on w.  With w=0, the
% internal force must remain exactly linear in arbitrary u/v amplitudes.
qInplane = q;
qInplane(model.dofs.w) = 0.0;
linearResidual = internalForce(model, qInplane) - model.Ks*qInplane;
assert(norm(linearResidual) / max(norm(model.Ks*qInplane), eps) < 1.0e-12);

fprintf("test_marguerre_von_karman_tangent passed. relative error = %.3e\n", ...
    relativeError);
