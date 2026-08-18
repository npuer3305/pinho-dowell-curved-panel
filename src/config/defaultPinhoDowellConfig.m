function cfg = defaultPinhoDowellConfig()
%DEFAULTPINHODOWELLCONFIG Nondimensional thin-panel Ritz benchmark.
% The structural discretisation follows Pinho et al. (2026), Eqs. (9)-(20)
% and (47)-(55), specialised to a simply-supported shallow panel.  The
% nonlinear compatibility and piston-aerodynamic extensions are those
% required for the Dowell curved-panel benchmark.

cfg.nu = 0.30;
cfg.streamwiseModes = 6;
cfg.spanwiseModes = 1;
cfg.aspectAB = 1.0;

cfg.gammaX = 24.0;
cfg.gammaY = 24.0;
cfg.lambda = 800.0;
cfg.muOverM = 0.10;
cfg.inplaneCondition = "restrained";
cfg.staticPressure = 0.0;
cfg.structuralDamping = 0.0;
cfg.aero.model = "curvatureModified";
cfg.aero.localFlow = [];
cfg.aero.pressureSign = -1.0;
% "response" preserves the scalar contraction order of the single-q
% response benchmark; "critical" uses the multi-q tensor assembly.
cfg.acceptanceArithmetic = "response";

cfg.time.dtau = 1.0e-3;
cfg.time.tauTotal = 40.0;
cfg.time.recordEvery = 10;
cfg.time.divergenceLimit = 40.0;

cfg.initial.displacement = [];
cfg.initial.velocity = [];
cfg.initial.perturbation = [];

cfg.probe.x = 0.75;
cfg.probe.y = 0.50;
end
