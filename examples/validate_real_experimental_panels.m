%% Validate the Dowell-Airy and Pinho models in a fixed evidence order
% 1. Anderson (1962) square CCCC streamwise-curved panels.
% 2. The common flat SSSS mathematical limit.
% 3. NASA TN D-1600 panel 4 (crossflow curvature, high H/h).
% 4. Explicit capability audit for boundary-layer and complete-cylinder tests.
%
% No experimental value is used to tune a model parameter.  Quantities
% read from a plot are labelled as digitized/approximate.  The script uses
% transverse-only inertia for comparison with the von Karman/Dowell
% equations.  Set runAllWindows=true to replace the first-onset searches
% by complete sampled window scans from lambda=0 to 2000.

clear; close all; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

runAllWindows = false;
outputDir = fullfile(projectRoot, "results", ...
    "real_experiment_validation");
if ~isfolder(outputDir)
    mkdir(outputDir);
end

search.lambdaMin = 0.0;
search.lambdaMax = 2000.0;
search.scanStep = 20.0;
search.tolerance = 1.0;
search.boundaryTolerance = 1.0;
search.maxBisections = 10;
search.stabilityTolerance = 1.0e-7;
search.staticTolerance = 1.0e-8;
search.inplaneInertia = "neglect";

flat = validateFlatSsss(search, runAllWindows);
anderson = validateAnderson(search, runAllWindows);
[nasa, nasaSensitivity] = validateNasaD1600(search, runAllWindows);
capability = capabilityAudit();

writetable(flat, fullfile(outputDir, "flat_ssss_limit.csv"));
writetable(anderson, fullfile(outputDir, "anderson1962_cccc.csv"));
writetable(nasa, fullfile(outputDir, "nasa_d1600_panel4.csv"));
writetable(nasaSensitivity, ...
    fullfile(outputDir, "nasa_d1600_pressure_sensitivity.csv"));
writetable(capability, fullfile(outputDir, "capability_audit.csv"));

disp(flat);
disp(anderson);
disp(nasa);
disp(nasaSensitivity);
disp(capability);
fprintf("Results written to %s\n", outputDir);

function result = validateFlatSsss(search, runAllWindows)
% Common ideal SSSS flat-panel benchmark, not a direct experiment.
lambdaReference = 515.0;

dowellCfg = defaultPinhoDowellConfig();
dowellCfg.streamwiseModes = 8;
dowellCfg.spanwiseModes = 1:3;
dowellCfg.gammaX = 0.0;
dowellCfg.gammaY = 0.0;
dowellCfg.lambda = 100.0;
dowellCfg.muOverM = 0.01;
dowellCfg.staticPressure = 0.0;
dowellCfg.acceptanceArithmetic = "critical";
dowellModel = buildPinhoDowellRitzModel(dowellCfg);
if runAllWindows
    scan = scanPinhoDowellFlutterWindows(dowellModel, search);
    dowellLambda = firstWindowStart(scan);
else
    critical = findPinhoDowellCriticalLambda(dowellModel, search);
    dowellLambda = critical.lambda;
end

pinhoCfg = pinhoFlutterPanelConfig("SSSS", 0.0, 100.0, 6, 4);
pinhoCfg.aero.nondimDampingParameter = 0.01;
pinhoModel = buildCurvedPanelModel(pinhoCfg);
if runAllWindows
    scan = scanPinhoFlutterWindows(pinhoModel, search);
    pinhoLambda = firstWindowStart(scan);
else
    critical = findPinhoFlutterCriticalLambda(pinhoModel, search);
    pinhoLambda = critical.lambda;
end

model = ["Dowell-Airy"; "Pinho-enriched"];
boundary = repmat("SSSS", 2, 1);
comparisonClass = repmat("mathematical flat limit", 2, 1);
lambdaRef = repmat(lambdaReference, 2, 1);
lambdaModel = [dowellLambda; pinhoLambda];
errorPercent = 100.0*(lambdaModel-lambdaRef)./lambdaRef;
status = repmat("comparable", 2, 1);
result = table(model, boundary, comparisonClass, lambdaRef, ...
    lambdaModel, errorPercent, status);
end

function result = validateAnderson(search, runAllWindows)
% Anderson's four square, soldered CCCC spring-brass panels.
HOverH = [0.0; 7.9; 14.6; 22.5];
massRatio = [0.40; 0.13; 0.13; 0.11];
thicknessIn = [0.0082; 0.0076; 0.0082; 0.0077];
lambdaExperiment = [1600; 675; 550; 550];
frequencyExperimentHz = [84; 109; 82; 105];
Mach = 2.81;

nCase = numel(HOverH);
lambdaModel = nan(nCase, 1);
frequencyModelHz = nan(nCase, 1);
dominantM = nan(nCase, 1);
dominantN = nan(nCase, 1);
windowCount = nan(nCase, 1);

for k = 1:nCase
    cfg = andersonConfig(HOverH(k), massRatio(k), ...
        thicknessIn(k), Mach);
    model = buildCurvedPanelModel(cfg);
    if runAllWindows
        scan = scanPinhoFlutterWindows(model, search);
        lambdaModel(k) = firstWindowStart(scan);
        windowCount(k) = height(scan.windows);
        if isfinite(lambdaModel(k))
            critical = stabilityAtFirstWindow(model, scan, search);
        else
            continue;
        end
    else
        critical = findPinhoFlutterCriticalLambda(model, search);
        lambdaModel(k) = critical.lambda;
    end
    frequencyModelHz(k) = abs(imag( ...
        critical.stability.leadingEigenvalue))/(2.0*pi);
    dominantM(k) = critical.dominantWM;
    dominantN(k) = critical.dominantWN;
end

lambdaErrorPercent = ...
    100.0*(lambdaModel-lambdaExperiment)./lambdaExperiment;
frequencyErrorPercent = 100.0*( ...
    frequencyModelHz-frequencyExperimentHz)./frequencyExperimentHz;
model = repmat("Pinho-enriched", nCase, 1);
boundary = repmat("CCCC", nCase, 1);
comparisonClass = repmat("direct geometry/ideal CCCC", nCase, 1);
sourceQuality = repmat( ...
    "lambda digitized from Amirzadegan-Dowell Fig. 9", nCase, 1);
order = repmat("10x3 (two symmetric and one antisymmetric spanwise functions)", ...
    nCase, 1);
result = table(model, boundary, comparisonClass, HOverH, massRatio, ...
    thicknessIn, lambdaExperiment, lambdaModel, lambdaErrorPercent, ...
    frequencyExperimentHz, frequencyModelHz, frequencyErrorPercent, ...
    dominantM, dominantN, windowCount, order, sourceQuality);
end

function cfg = andersonConfig(HOverH, massRatio, thicknessIn, Mach)
inch = 0.0254;
cfg = pinhoFlutterPanelConfig("CCCC", HOverH, 100.0, 10, 3);
cfg.domain.a = 9.0*inch;
cfg.domain.b = cfg.domain.a;
cfg.material.h = thicknessIn*inch;
% Nominal half-hard cartridge/spring brass values.  Lambda is independent
% of E and rho, but the dimensional frequency is not.
cfg.material.E = 103.4e9;
cfg.material.nu = 0.33;
cfg.material.rho = 8530.0;
cfg.material.ABD = [];
if HOverH == 0.0
    cfg.surface.kind = "flat";
else
    cfg.surface.kind = "parabolic";
    cfg.surface.Hx = -HOverH*cfg.material.h;
    cfg.surface.Hy = 0.0;
    cfg.surface.Hxy = 0.0;
end
cfg.aero.Mach = Mach;
beta = sqrt(Mach^2-1.0);
pistonFactor = (Mach^2-2.0)/(Mach^2-1.0);
cfg.aero.nondimDampingParameter = ...
    massRatio/beta*pistonFactor^2;
abd = makeABD(cfg.material);
cfg.aero.dynamicPressure = 100.0*abd.D(1, 1)*beta ...
    /(2.0*cfg.domain.a^3);
cfg.loads.pressure = 0.0;
cfg.structural.zeta = 0.0;
end

function [result, sensitivity] = ...
    validateNasaD1600(search, runAllWindows)
% NASA TN D-1600 panel 4.  The experiment used riveted steel-angle edge
% frames, so ideal CCCC and SSSS are reported separately and are not
% treated as the same boundary.
inch = 0.0254;
psf = 47.88025898;
a = 7.875*inch;
b = 22.125*inch;
h = 0.020*inch;
radius = 48.0*inch;
young = 16.0e6*6894.757293168;
nu = 0.30;
density = 4430.0;
Mach = 1.72;
qExperiment = 1599.0*psf;
pressureDifference = 66.0*psf;

beta = sqrt(Mach^2-1.0);
D = young*h^3/(12.0*(1.0-nu^2));
lambdaExperiment = 2.0*qExperiment*a^3/(D*beta);
rise = radius-sqrt(radius^2-(b/2.0)^2);
HOverH = rise/h;

% The report does not list tunnel static temperature at this point.
% T=220 K is used only for piston damping; its influence on lambda_cr is
% small compared with the pressure and boundary-condition effects.
staticPressure = qExperiment/(0.7*Mach^2);
airDensity = staticPressure/(287.05*220.0);
massRatio = airDensity*a/(density*h);
pistonFactor = (Mach^2-2.0)/(Mach^2-1.0);
Ca = massRatio/beta*pistonFactor^2;

[pinhoPressurized, pinhoZero] = nasaPinhoCases( ...
    a, b, h, radius, young, nu, density, Mach, Ca, ...
    pressureDifference, search, runAllWindows);
dowell = nasaDowellCase(a, b, h, radius, young, nu, density, ...
    Mach, Ca, pressureDifference, search, runAllWindows);

model = ["Pinho-enriched"; "Dowell-Airy"];
boundary = ["ideal CCCC approximation of riveted frame"; ...
    "SSSS boundary surrogate"];
comparisonClass = ["direct geometry, idealized boundary"; ...
    "not a direct boundary match"];
lambdaModel = [pinhoPressurized.lambda; dowell.lambda];
qModelPsf = [pinhoPressurized.q/psf; dowell.q/psf];
frequencyModelHz = [pinhoPressurized.frequencyHz; ...
    dowell.frequencyHz];
lambdaErrorPercent = ...
    100.0*(lambdaModel-lambdaExperiment)./lambdaExperiment;
qErrorPercent = 100.0*(qModelPsf-1599.0)/1599.0;
frequencyExperimentHz = repmat(160.0, 2, 1);
frequencyErrorPercent = 100.0*( ...
    frequencyModelHz-frequencyExperimentHz)./frequencyExperimentHz;
pressureDifferencePsf = repmat(66.0, 2, 1);
HOverHColumn = repmat(HOverH, 2, 1);
lambdaExperimentColumn = repmat(lambdaExperiment, 2, 1);
qExperimentPsf = repmat(1599.0, 2, 1);
order = ["6x5"; "8x4"];
status = ["quantitative with boundary/material caveats"; ...
    "qualitative only: wrong transverse boundary"];
result = table(model, boundary, comparisonClass, HOverHColumn, ...
    pressureDifferencePsf, lambdaExperimentColumn, lambdaModel, ...
    lambdaErrorPercent, qExperimentPsf, qModelPsf, qErrorPercent, ...
    frequencyExperimentHz, frequencyModelHz, ...
    frequencyErrorPercent, order, status);

caseName = ["outward +66 psf"; "zero pressure"; ...
    "opposite-sign -66 psf"];
lambdaModel = [pinhoPressurized.lambda; pinhoZero.lambda; ...
    pinhoPressurized.oppositeLambda];
qModelPsf = [pinhoPressurized.q; pinhoZero.q; ...
    pinhoPressurized.oppositeQ]/psf;
frequencyModelHz = [pinhoPressurized.frequencyHz; ...
    pinhoZero.frequencyHz; pinhoPressurized.oppositeFrequencyHz];
sensitivity = table(caseName, lambdaModel, qModelPsf, ...
    frequencyModelHz);
end

function [pressurized, zeroPressure] = nasaPinhoCases( ...
    a, b, h, radius, young, nu, density, Mach, Ca, pressure, ...
    search, runAllWindows)
loads = [pressure, 0.0, -pressure];
one = repmat(struct(), 3, 1);
for k = 1:3
    cfg = pinhoFlutterPanelConfig("CCCC", 0.0, 100.0, 6, 5);
    cfg.domain.a = a;
    cfg.domain.b = b;
    cfg.material.h = h;
    cfg.material.E = young;
    cfg.material.nu = nu;
    cfg.material.rho = density;
    cfg.material.ABD = [];
    cfg.surface.kind = "cylindrical";
    cfg.surface.axis = "xi2";
    cfg.surface.radius = -radius;
    cfg.aero.Mach = Mach;
    cfg.aero.nondimDampingParameter = Ca;
    beta = sqrt(Mach^2-1.0);
    abd = makeABD(cfg.material);
    cfg.aero.dynamicPressure = 100.0*abd.D(1, 1)*beta ...
        /(2.0*a^3);
    cfg.loads.pressure = loads(k);
    model = buildCurvedPanelModel(cfg);
    critical = firstCritical(model, search, runAllWindows);
    one(k).lambda = critical.lambda;
    one(k).q = critical.lambda*abd.D(1, 1)*beta/(2.0*a^3);
    one(k).frequencyHz = abs(imag( ...
        critical.stability.leadingEigenvalue))/(2.0*pi);
end
pressurized = one(1);
pressurized.oppositeLambda = one(3).lambda;
pressurized.oppositeQ = one(3).q;
pressurized.oppositeFrequencyHz = one(3).frequencyHz;
zeroPressure = one(2);
end

function out = nasaDowellCase(a, b, h, radius, young, nu, density, ...
    Mach, Ca, pressure, search, runAllWindows)
beta = sqrt(Mach^2-1.0);
D = young*h^3/(12.0*(1.0-nu^2));
cfg = defaultPinhoDowellConfig();
cfg.nu = nu;
cfg.streamwiseModes = 8;
cfg.spanwiseModes = 1:4;
cfg.aspectAB = a/b;
cfg.gammaX = 0.0;
cfg.gammaY = a^2/(radius*h);
cfg.lambda = 100.0;
cfg.muOverM = Ca;
cfg.inplaneCondition = "restrained";
cfg.staticPressure = pressure*a^4/(D*h);
cfg.structuralDamping = 0.0;
cfg.acceptanceArithmetic = "critical";
model = buildPinhoDowellRitzModel(cfg);
if runAllWindows
    scan = scanPinhoDowellFlutterWindows(model, search);
    lambda = firstWindowStart(scan);
    critical = findPinhoDowellCriticalLambda(model, search);
else
    critical = findPinhoDowellCriticalLambda(model, search);
    lambda = critical.lambda;
end
timeScale = a^2*sqrt(density*h/D);
out.lambda = lambda;
out.q = lambda*D*beta/(2.0*a^3);
out.frequencyHz = abs(imag( ...
    critical.stability.leadingEigenvalue))/(2.0*pi*timeScale);
end

function critical = firstCritical(model, search, runAllWindows)
if runAllWindows
    scan = scanPinhoFlutterWindows(model, search);
    critical = stabilityAtFirstWindow(model, scan, search);
else
    critical = findPinhoFlutterCriticalLambda(model, search);
end
end

function critical = stabilityAtFirstWindow(model, scan, search)
lambda = firstWindowStart(scan);
if ~isfinite(lambda)
    error("validate_real_experimental_panels:noWindow", ...
        "No flutter window was found in the requested interval.");
end
localSearch = search;
localSearch.lambdaMin = max(0.0, lambda-search.scanStep);
localSearch.lambdaMax = min(search.lambdaMax, lambda+search.scanStep);
critical = findPinhoFlutterCriticalLambda(model, localSearch);
end

function lambda = firstWindowStart(scan)
if isempty(scan.windows)
    lambda = NaN;
else
    lambda = scan.windows.lambdaStart(1);
end
end

function result = capabilityAudit()
testFamily = [ ...
    "Matsuzaki-Kobayashi complete circular cylinder"; ...
    "Flat/curved panel with measured turbulent boundary layer"];
requiredFeature = [ ...
    "periodic circumferential basis and closed-shell membrane modes"; ...
    "boundary-layer-aware unsteady aerodynamic operator"];
dowellStatus = [ ...
    "not supported by rectangular simply-supported sine basis"; ...
    "not supported by first-order piston theory"];
pinhoStatus = [ ...
    "not supported by open-panel C/S/F/R enriched basis"; ...
    "not supported by first-order piston theory"];
validationDecision = repmat( ...
    "do not compare numerically until capability is implemented", 2, 1);
result = table(testFamily, requiredFeature, dowellStatus, ...
    pinhoStatus, validationDecision);
end
