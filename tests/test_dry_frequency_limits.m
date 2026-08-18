%TEST_DRY_FREQUENCY_LIMITS Exact flat-plate and Dowell-C.6 checks.
clear; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

% Dowell free-membrane dry frequencies must reduce exactly to Azzouz
% Appendix C, Eq. (C.6).
cfg = defaultPinhoDowellConfig();
cfg.nu = 0.30;
cfg.streamwiseModes = 5;
cfg.spanwiseModes = 1:3;
cfg.aspectAB = 1.37;
cfg.gammaX = 7.2;
cfg.gammaY = -2.1;
cfg.lambda = 0.0;
cfg.muOverM = 0.0;
cfg.inplaneCondition = "free";
cfg.acceptanceArithmetic = "critical";
model = buildPinhoDowellRitzModel(cfg);
J = pinhoDowellRitzJacobian( ...
    model, zeros(model.modeCount, 1), 0.0);

m = model.modeM;
n = model.modeQ;
alphaN = cfg.aspectAB*n;
denominator = m.^2 + alphaN.^2;
curvatureMix = m.^2*cfg.gammaY ...
    + n.^2*cfg.gammaX*cfg.aspectAB^2;
expectedSquared = pi^4*denominator.^2 ...
    + 12.0*(1.0-cfg.nu^2) ...
    .*curvatureMix.^2./denominator.^2;
relativeError = norm(-diag(J)-expectedSquared, inf) ...
    /norm(expectedSquared, inf);
offDiagonalError = norm(J-diag(diag(J)), inf) ...
    /norm(diag(diag(J)), inf);
assert(relativeError < 1.0e-13);
assert(offDiagonalError < 1.0e-13);

% Flat SSSS Pinho/Navier fundamental versus the exact Kirchhoff plate.
cfgPinho = pinhoFlutterPanelConfig("SSSS", 0.0, 100.0, 4, 3);
cfgPinho.ritz.basis = "navier";
cfgPinho.surface.kind = "flat";
pinho = buildCurvedPanelModel(cfgPinho);
pinho = scalePinhoAerodynamics(pinho, 0.0);
options.inplaneInertia = "neglect";
[~, ~, ~, reduction] = linearStateMatrixAt( ...
    pinho, zeros(pinho.ndof, 1), options);
values = eig(reduction.K, reduction.M, "vector");
omega = sqrt(min(real(values(real(values) > 0.0))));
abd = makeABD(cfgPinho.material);
timeScale = cfgPinho.domain.a^2 ...
    *sqrt(cfgPinho.material.rho*cfgPinho.material.h ...
    /abd.D(1, 1));
omegaNondimensional = omega*timeScale;
expected = pi^2*(1.0+(cfgPinho.domain.a/cfgPinho.domain.b)^2);
assert(abs(omegaNondimensional-expected)/expected < 2.0e-5);

fprintf(['test_dry_frequency_limits passed. Dowell C.6 error %.3e, ' ...
    'Pinho flat error %.3e.\n'], relativeError, ...
    abs(omegaNondimensional-expected)/expected);
