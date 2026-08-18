%TEST_YANG_LOCAL_PISTON Verification of the Yang local-flow implementation.
clear; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

%% Flat uniform-flow limit: Pinho assembly must equal the old model.
cfg = flatUniformConfig();

baselineCfg = cfg;
baselineCfg.aero.model = "curvatureModified";
baseline = buildCurvedPanelModel(baselineCfg);

uniformProfile = makeYangLocalFlowProfile( ...
    cfg, struct("source", "uniform", "sampleCount", 101));
yangCfg = cfg;
yangCfg.aero.model = "yangLocalPiston";
yangCfg.aero.localFlow = uniformProfile;
yang = buildCurvedPanelModel(yangCfg);

pinhoSlopeError = relativeError(yang.Ka, baseline.Ka);
pinhoDampingError = relativeError(yang.Ca, baseline.Ca);
pinhoStaticError = norm(yang.Fcurv-baseline.Fcurv) ...
    /max(norm(baseline.Ka, "fro"), realmin);
assert(pinhoSlopeError < 1.0e-13);
assert(pinhoDampingError < 1.0e-13);
assert(pinhoStaticError < 1.0e-13);

%% Flat uniform-flow limit: Dowell numerical projection equals analytics.
cfg = flatUniformConfig();
uniformProfile = makeYangLocalFlowProfile( ...
    cfg, struct("source", "uniform", "sampleCount", 101));
dowellCfg = defaultPinhoDowellConfig();
dowellCfg.streamwiseModes = 5;
dowellCfg.spanwiseModes = 1:3;
dowellCfg.gammaX = 0.0;
dowellCfg.gammaY = 0.0;
dowellCfg.acceptanceArithmetic = "critical";
baselineDowell = buildPinhoDowellRitzModel(dowellCfg);

dowellCfg.aero.model = "yangLocalPiston";
dowellCfg.aero.localFlow = uniformProfile;
yangDowell = buildPinhoDowellRitzModel(dowellCfg);
dowellSlopeError = relativeError( ...
    yangDowell.coefficient.aeroSlope, ...
    baselineDowell.coefficient.aeroSlope);
dowellDampingError = relativeError( ...
    yangDowell.coefficient.aeroDamping, eye(yangDowell.modeCount));
dowellStaticError = norm( ...
    yangDowell.coefficient.staticAeroPerLambda, inf);
assert(dowellSlopeError < 1.0e-12);
assert(dowellDampingError < 1.0e-12);
assert(dowellStaticError < 1.0e-12);

%% A uniform CFD table must produce unit dynamic ratios and zero static load.
cfg = flatUniformConfig();
xi = linspace(0.0, 1.0, 21).';
localMach = repmat(cfg.aero.Mach, size(xi));
localDynamicPressure = repmat(cfg.aero.dynamicPressure, size(xi));
localVelocity = repmat(cfg.aero.UInf, size(xi));
deltaPressure = zeros(size(xi));
cfdTable = table(xi, localMach, localDynamicPressure, ...
    localVelocity, deltaPressure);
cfdProfile = makeYangLocalFlowProfileFromCfdTable( ...
    cfdTable, cfg.aero, cfg.material.h/cfg.domain.a);
assert(norm(cfdProfile.slopeRatio-1.0, inf) < 1.0e-14);
assert(norm(cfdProfile.dampingRatio-1.0, inf) < 1.0e-14);
assert(norm(cfdProfile.staticSlopeEquivalent, inf) < 1.0e-14);

%% Engineering curved mean flow must remain locally supersonic and finite.
cfg = flatUniformConfig();
curvedCfg = cfg;
curvedCfg.surface.kind = "parabolic";
curvedCfg.surface.Hx = 10.0*curvedCfg.material.h;
curvedCfg.surface.Hy = 0.0;
curvedCfg.surface.Hxy = 0.0;
profile = makeYangLocalFlowProfile(curvedCfg, struct( ...
    "source", "tangentWedge", "sampleCount", 201, ...
    "compressionSlopeSign", 1.0));
assert(all(isfinite(profile.slopeRatio)));
assert(all(isfinite(profile.dampingRatio)));
assert(all(isfinite(profile.staticSlopeEquivalent)));
assert(all(profile.localMach > 1.0));
assert(any(profile.waveKind == "compression"));
assert(any(profile.waveKind == "expansion"));

fprintf("Yang curved-flow profile remains supersonic: Mach %.3f--%.3f.\n", ...
    min(profile.localMach), max(profile.localMach));

function value = relativeError(actual, expected)
value = norm(actual-expected, "fro") ...
    /max(norm(expected, "fro"), realmin);
end

function cfg = flatUniformConfig()
cfg = pinhoFlutterPanelConfig("SSSS", 0.0, 300.0, 4, 3);
cfg.ritz.basis = "navier";
cfg.surface.kind = "flat";
cfg.aero.rhoInf = 0.364;
cfg.aero.soundSpeed = 295.065;
cfg.aero.Mach = 2.0;
cfg.aero.UInf = cfg.aero.Mach*cfg.aero.soundSpeed;
cfg.aero.dynamicPressure = 0.5*cfg.aero.rhoInf*cfg.aero.UInf^2;
cfg.aero.nondimDampingParameter = [];
cfg.aero.includeDamping = true;
beta = sqrt(cfg.aero.Mach^2-1.0);
cfg.aero.dampingPressureGain = cfg.aero.pressureSign ...
    *2.0*cfg.aero.dynamicPressure/(beta*cfg.aero.UInf);
end
