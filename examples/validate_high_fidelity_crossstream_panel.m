%% Validate the two panel models against high-fidelity curved-panel FSI
% The directly compatible case is Liu et al. (2026), Sec. 4.2:
% isotropic, square, SSSS, a/h=100, H/h=1.25, Ma=2.  Its Fig. 4 uses the
% benchmark of de Dominicis and Riso (2024).  The latter also publishes
% converged flutter points for H/h=0, 0.125, 1.25, 2 and 3, which are used
% here to expose the curvature trend.
%
% The Pinho run uses u=v=w=sin(m*pi*x/a)sin(n*pi*y/b), retained in-plane
% inertia and a shallow parabolic cross-stream cylinder.  Those choices
% reproduce the reference trial space and boundary interpretation.
%
% An et al. (2017) is not entered as a numerical target: its curved-panel
% cases are five-layer orthotropic CCCC panels coupled to an Euler solver.
% Matching them with an isotropic ABD matrix would change the problem.

clear; close all; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

outputDir = fullfile(projectRoot, "results", ...
    "high_fidelity_crossstream_validation");
if ~isfolder(outputDir)
    mkdir(outputDir);
end

HOverH = [0.0; 0.125; 1.25; 2.0; 3.0];
mMax = [6; 7; 7; 7; 7];
nMax = [1; 1; 3; 3; 5];

% de Dominicis and Riso (2024), Table 6 in the public preprint
lambdaReference = [514.090; 514.724; 520.596; 545.240; 721.945];
% Cabral et al. values quoted in the same table
lambdaCabral = [NaN; 517.700; 524.200; 548.200; 720.900];

search.lambdaMin = 0.0;
search.lambdaMax = 900.0;
search.scanStep = 10.0;
search.tolerance = 0.025;
search.maxBisections = 12;
search.stabilityTolerance = 1.0e-8;
search.staticTolerance = 1.0e-9;
search.inplaneInertia = "retain";

lambdaPinho = nan(size(HOverH));
lambdaDowell = nan(size(HOverH));
frequencyPinhoHz = nan(size(HOverH));
frequencyDowellHz = nan(size(HOverH));
massConditionPinho = nan(size(HOverH));
dominantPinhoM = nan(size(HOverH));
dominantPinhoN = nan(size(HOverH));
dominantDowellM = nan(size(HOverH));
dominantDowellN = nan(size(HOverH));

carrier = referenceCarrier();
abd = makeABD(carrier.material);
dowellTimeScale = sqrt(carrier.material.rho*carrier.material.h ...
    * carrier.domain.a^4/abd.D(1, 1));

for i = 1:numel(HOverH)
    H = HOverH(i);
    fprintf("\nH/h = %.4g, reference truncation %dx%d\n", ...
        H, mMax(i), nMax(i));

    cfg = makePinhoCase(carrier, H, mMax(i), nMax(i));
    pinhoModel = buildCurvedPanelModel(cfg);
    pinhoCritical = findPinhoFlutterCriticalLambda( ...
        pinhoModel, search);

    lambdaPinho(i) = pinhoCritical.lambda;
    frequencyPinhoHz(i) = abs(imag( ...
        pinhoCritical.stability.leadingEigenvalue))/(2*pi);
    massConditionPinho(i) = cond(pinhoModel.M);
    dominantPinhoM(i) = pinhoCritical.dominantWM;
    dominantPinhoN(i) = pinhoCritical.dominantWN;

    dowellCfg = defaultPinhoDowellConfig();
    dowellCfg.nu = carrier.material.nu;
    dowellCfg.streamwiseModes = mMax(i);
    dowellCfg.spanwiseModes = 1:nMax(i);
    dowellCfg.aspectAB = carrier.domain.a/carrier.domain.b;
    dowellCfg.gammaX = 0.0;
    dowellCfg.gammaY = 8.0*H;
    dowellCfg.muOverM = 0.01;
    dowellCfg.inplaneCondition = "restrained";
    dowellCfg.acceptanceArithmetic = "critical";
    dowellModel = buildPinhoDowellRitzModel(dowellCfg);
    dowellSearch = rmfield(search, "inplaneInertia");
    dowellCritical = findPinhoDowellCriticalLambda( ...
        dowellModel, dowellSearch);

    lambdaDowell(i) = dowellCritical.lambda;
    frequencyDowellHz(i) = abs(imag( ...
        dowellCritical.stability.leadingEigenvalue)) ...
        /(2*pi*dowellTimeScale);
    dominantDowellM(i) = dowellCritical.dominantM;
    dominantDowellN(i) = dowellCritical.dominantQ;

    fprintf("  Pinho:  lambda_cr=%10.6f, error=%+8.4f%%, f=%8.3f Hz\n", ...
        lambdaPinho(i), ...
        100*(lambdaPinho(i)/lambdaReference(i)-1), ...
        frequencyPinhoHz(i));
    fprintf("  Dowell: lambda_cr=%10.6f, error=%+8.4f%%, f=%8.3f Hz\n", ...
        lambdaDowell(i), ...
        100*(lambdaDowell(i)/lambdaReference(i)-1), ...
        frequencyDowellHz(i));
end

errorPinhoPercent = 100*(lambdaPinho./lambdaReference-1);
errorDowellPercent = 100*(lambdaDowell./lambdaReference-1);
comparison = table(HOverH, mMax, nMax, lambdaReference, lambdaCabral, ...
    lambdaPinho, errorPinhoPercent, lambdaDowell, errorDowellPercent, ...
    frequencyPinhoHz, frequencyDowellHz, dominantPinhoM, ...
    dominantPinhoN, dominantDowellM, dominantDowellN, ...
    massConditionPinho);
writetable(comparison, fullfile(outputDir, ...
    "critical_flutter_comparison.csv"));

% Frequency audit for the only case plotted by Liu et al. (2026).
targetId = find(abs(HOverH-1.25) < eps, 1);
fsiA = 0.305;
fsiH = fsiA/100;
fsiRho = 2700.0;
frequencyScale = (fsiH/fsiA^2)/ ...
    (carrier.material.h/carrier.domain.a^2) ...
    * sqrt(carrier.material.rho/fsiRho);
frequencyIfFsiDimensionsHz = frequencyPinhoHz(targetId)*frequencyScale;
frequencyAudit = table( ...
    ["Pinho, de Dominicis carrier a=1 m"; ...
     "de Dominicis Table 8 filter value"; ...
     "Liu 2026 Fig. 4(b), digitized near lambda=520"; ...
     "Pinho rescaled to Liu-declared a=0.305 m"], ...
    [frequencyPinhoHz(targetId); 132.941; 132.0; ...
     frequencyIfFsiDimensionsHz], ...
    'VariableNames', {'source','frequencyHz'});
writetable(frequencyAudit, fullfile(outputDir, ...
    "frequency_definition_audit.csv"));

scope = table( ...
    ["Liu2026_Sec4_2"; "Liu2026_Table1"; "Liu2026_multibay"; ...
     "An2017_curved"; "An2017_flat2D"], ...
    ["isotropic SSSS one-bay cross-stream curved"; ...
     "2/3-ply orthotropic SSSS free vibration"; ...
     "isotropic/composite two-bay with thermal load"; ...
     "5-ply orthotropic CCCC curved panel plus Euler"; ...
     "isotropic two-dimensional flat panel plus Euler"], ...
    ["direct for lambda_cr; nonlinear LCO data also available"; ...
     "requires laminate ABD/Reddy-TSDT extension"; ...
     "requires two-bay topology and thermal resultants"; ...
     "requires laminate ABD, CCCC and full/local Euler aerodynamics"; ...
     "partial aerodynamic/time-integrator check only"], ...
    [true; false; false; false; false], ...
    'VariableNames', {'caseId','paperProblem','useInCurrentModels', ...
    'strictNumericalValidation'});
writetable(scope, fullfile(outputDir, "validation_scope.csv"));

fig = figure("Color", "w", "Visible", "off");
plot(HOverH, lambdaReference, "ko-", ...
    "LineWidth", 1.4, "MarkerFaceColor", "k"); hold on;
plot(HOverH, lambdaPinho, "bs--", ...
    "LineWidth", 1.4, "MarkerFaceColor", "b");
plot(HOverH, lambdaDowell, "rd-.", ...
    "LineWidth", 1.4, "MarkerFaceColor", "r");
plot(HOverH, lambdaCabral, "^", ...
    "Color", [0.2 0.6 0.2], "LineWidth", 1.2, ...
    "MarkerFaceColor", [0.2 0.6 0.2]);
grid on; box on;
xlabel("H/h");
ylabel("\lambda_{cr}");
legend("de Dominicis and Riso", "Pinho sine", ...
    "Dowell-Airy corrected", "Cabral quoted values", ...
    "Location", "northwest");
title("Cross-stream curved isotropic SSSS panel");
exportgraphics(fig, fullfile(outputDir, ...
    "critical_flutter_comparison.png"), "Resolution", 220);
close(fig);

% Nonlinear LCO amplitudes digitized from Liu et al. Fig. 4(a).  The
% graphical reading uncertainty is approximately +/-0.02 in w/h.
lambdaLco = [525; 550; 575; 600; 625; 650; 675; 700];
amplitudeFsi = [0.15; 0.34; 0.46; 0.56; 0.64; 0.72; 0.77; 0.83];
amplitudePinho = runPinhoLcoSweep( ...
    carrier, 1.25, 7, 3, lambdaLco);
lcoDifference = amplitudePinho-amplitudeFsi;
lcoDifferencePercent = 100*lcoDifference./amplitudeFsi;
lcoComparison = table(lambdaLco, amplitudeFsi, amplitudePinho, ...
    lcoDifference, lcoDifferencePercent);
writetable(lcoComparison, fullfile(outputDir, ...
    "lco_amplitude_comparison.csv"));

fig = figure("Color", "w", "Visible", "off");
plot(lambdaLco, amplitudeFsi, "rs-", ...
    "LineWidth", 1.4, "MarkerFaceColor", "r"); hold on;
plot(lambdaLco, amplitudePinho, "bo--", ...
    "LineWidth", 1.4, "MarkerFaceColor", "b");
grid on; box on;
xlabel("\lambda");
ylabel("LCO amplitude, w/h");
legend("Liu 2026 high-fidelity FSI (digitized)", ...
    "Pinho + first-order piston", "Location", "northwest");
title("H/h=1.25 cross-stream curved panel");
exportgraphics(fig, fullfile(outputDir, ...
    "lco_amplitude_comparison.png"), "Resolution", 220);
close(fig);

disp(comparison(:, {'HOverH','lambdaReference','lambdaPinho', ...
    'errorPinhoPercent','lambdaDowell','errorDowellPercent'}));
disp(frequencyAudit);
disp(lcoComparison);
fprintf("\nResults written to %s\n", outputDir);

function carrier = referenceCarrier()
% de Dominicis and Riso cross-stream isotropic carrier (Table 2).
carrier.domain.a = 1.0;
carrier.domain.b = 1.0;
carrier.material.h = 0.01;
carrier.material.E = 69.0e9;
carrier.material.nu = 0.25;
carrier.material.rho = 2500.0;
carrier.material.ABD = [];
end

function cfg = makePinhoCase(carrier, HOverH, mMax, nMax)
cfg = pinhoFlutterPanelConfig( ...
    "SSSS", HOverH, 100.0, mMax, nMax);
cfg.domain = carrier.domain;
cfg.material = carrier.material;

% Shallow constant cross-stream curvature.  The additive vertical datum
% is immaterial; negative Hy follows the sign convention already used by
% pinhoFlutterPanelConfig.
cfg.surface.kind = "parabolic";
cfg.surface.Hx = 0.0;
cfg.surface.Hy = -HOverH*cfg.material.h;
cfg.surface.Hxy = 0.0;

% Same trial space and immovable SSSS interpretation as the reference.
cfg.ritz.basis = "sine";
cfg.quad.nx = max(16, 2*mMax+4);
cfg.quad.ny = max(16, 2*nMax+4);
cfg.nonlinear.precomputeTensors = false;
cfg.nonlinear.kinematics = "marguerreVonKarman";

cfg.aero.Mach = 2.0;
cfg.aero.nondimDampingParameter = 0.01;
beta = sqrt(cfg.aero.Mach^2-1);
abd = makeABD(cfg.material);
cfg.aero.dynamicPressure = 100.0*abd.D(1, 1)*beta ...
    /(2*cfg.domain.a^3);
end

function amplitude = runPinhoLcoSweep( ...
        carrier, HOverH, mMax, nMax, lambdaValues)
%RUNPINHOLCOSWEEP Continue the stable LCO branch from high to low lambda.
cfg = makePinhoCase(carrier, HOverH, mMax, nMax);
referenceModel = buildCurvedPanelModel(cfg);
baseModel = scalePinhoAerodynamics(referenceModel, 100.0);
qEquilibrium = zeros(baseModel.ndof, 1);
reducedBase = buildModalReducedModel( ...
    baseModel, qEquilibrium, 12, struct("modeFamily", "transverse"));

qPerturbation = zeros(baseModel.ndof, 1);
seedId = find(baseModel.basis.m == 2 ...
    & baseModel.basis.n == 1, 1);
qPerturbation(baseModel.dofs.w(seedId)) = ...
    0.01*carrier.material.h;
x = reducedBase.Phi.'*baseModel.M*qPerturbation;
xd = zeros(reducedBase.ndof, 1);

probe = evalSineBasis(baseModel.basis, ...
    0.75*carrier.domain.a, 0.5*carrier.domain.b);
descending = sort(lambdaValues(:), "descend");
amplitudeDescending = nan(size(descending));
for i = 1:numel(descending)
    lambda = descending(i);
    model = scalePinhoAerodynamics(referenceModel, lambda);
    reduced = reducedBase;
    reduced.source = model;
    reduced.K = reduced.Phi.' ...
        *(internalTangent(model, qEquilibrium)+model.Ka) ...
        * reduced.Phi;
    reduced.C = reduced.Phi.'*(model.Cs+model.Ca)*reduced.Phi;
    reduced.r0 = reduced.Phi.' ...
        *(internalForce(model, qEquilibrium)-model.Fstatic);

    response = simulateModalResponse( ...
        reduced, [0.0, 0.5], [x; xd], 2.0e-5);
    wProbe = response.q(:, model.dofs.w)*probe.w.phi(:);
    tail = response.t >= 0.35;
    amplitudeDescending(i) = 0.5 ...
        *(max(wProbe(tail))-min(wProbe(tail))) ...
        /carrier.material.h;
    x = response.x(end, :).';
    xd = response.xd(end, :).';
    fprintf("  LCO lambda=%g: Pinho amplitude w/h=%.6f\n", ...
        lambda, amplitudeDescending(i));
end

[~, location] = ismember(lambdaValues(:), descending);
amplitude = amplitudeDescending(location);
end
