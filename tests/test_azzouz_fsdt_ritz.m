%TEST_AZZOUZ_FSDT_RITZ Check the optional five-parameter branch.
clear; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

cfg = pinhoFlutterPanelConfig("SSSS", 0.0, 100.0, 4, 3);
cfg.material.shearCorrection = 5.0/6.0;
model = buildAzzouzFSDTRitzModel(cfg);
assert(model.ndof == 5*model.nMode);

rng(23);
q = 2.0e-5*randn(model.ndof, 1);
dq = randn(model.ndof, 1);
dq = dq/norm(dq);
step = 2.0e-8;
analytic = internalTangent(model, q)*dq;
finiteDifference = (internalForce(model,q+step*dq) ...
    - internalForce(model,q-step*dq))/(2.0*step);
relativeError = norm(analytic-finiteDifference) ...
    /max(norm(finiteDifference),eps);
assert(relativeError < 2.0e-7);

% For a/h=300 the fundamental flat-panel FSDT frequency must approach
% the Kirchhoff value omega*t0=2*pi^2 as the enriched rotations converge.
cfgThin = pinhoFlutterPanelConfig("SSSS", 0.0, 100.0, 8, 5);
cfgThin.material.shearCorrection = 5.0/6.0;
thinModel = buildAzzouzFSDTRitzModel(cfgThin);
scaled = scalePinhoAerodynamics(thinModel, 0.0);
reduced = condensePinhoInplaneDynamics( ...
    scaled, zeros(thinModel.ndof,1));
assert(size(reduced.M,1) == 3*thinModel.nMode);
omega = sqrt(sort(real(eig(reduced.K,reduced.M))));
t0 = sqrt(cfgThin.material.rho*cfgThin.material.h*cfgThin.domain.a^4 ...
    /thinModel.abd.D(1,1));
relativeThinError = abs(omega(1)*t0-2*pi^2)/(2*pi^2);
assert(relativeThinError < 2.0e-3);

fprintf("test_azzouz_fsdt_ritz passed. tangent error=%.3e, thin-limit error=%.3e\n", ...
    relativeError, relativeThinError);
