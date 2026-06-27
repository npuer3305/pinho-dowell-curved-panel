function cfg = defaultPanelConfig()
%DEFAULTPANELCONFIG Baseline Pinho-Dowell curved panel parameters.

cfg.domain.a = 0.50;
cfg.domain.b = 0.35;

cfg.surface.kind = "parabolic";
cfg.surface.Hx = 0.004;
cfg.surface.Hy = -0.002;
cfg.surface.Hxy = 0.000;
cfg.surface.customR = [];
cfg.surface.fdStep = 1.0e-5;

cfg.material.E = 70.0e9;
cfg.material.nu = 0.33;
cfg.material.rho = 2700.0;
cfg.material.h = 1.0e-3;
cfg.material.ABD = [];

cfg.ritz.mMax = 3;
cfg.ritz.nMax = 2;

cfg.quad.nx = 10;
cfg.quad.ny = 10;

cfg.structural.zeta = 0.003;
cfg.structural.damping = "rayleigh";

cfg.aero.enabled = true;
cfg.aero.Mach = 2.0;
cfg.aero.rhoInf = 0.0889;
cfg.aero.UInf = 680.0;
cfg.aero.dynamicPressure = [];
cfg.aero.flowAngle = 0.0;
cfg.aero.pressureSign = -1.0;
cfg.aero.includeDamping = true;

cfg.loads.pressure = 0.0;
cfg.loads.thermalResultants = [0.0; 0.0; 0.0];

cfg.time.tspan = [0.0, 0.015];
cfg.time.initialW = 0.10 * cfg.material.h;
cfg.time.relTol = 1.0e-6;
cfg.time.absTol = 1.0e-8;
end
