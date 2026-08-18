%% Validate dry natural frequencies of the Dowell-Airy and Pinho models
% This script deliberately removes aerodynamic loading, damping and static
% deformation.  It checks:
%   1. the exact SSSS Kirchhoff-plate spectrum shared by both models;
%   2. the CCCC square-plate fundamental parameter for Pinho;
%   3. Azzouz's independent finite-element result for a streamwise-curved
%      SSSS panel at H/h=1;
%   4. the difference between both models as curvature is increased while
%      all dimensional parameters and essential boundary conditions are
%      kept fixed.

clear; close all; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));
outputDir = fullfile(projectRoot, "results", ...
    "two_model_dry_frequencies");
if ~isfolder(outputDir)
    mkdir(outputDir);
end

inch = 0.0254;

%% 1. Flat SSSS square: exact Kirchhoff spectrum
carrier.a = 9.0*inch;
carrier.b = carrier.a;
carrier.h = 0.0082*inch;
carrier.E = 103.4e9;
carrier.nu = 0.33;
carrier.rho = 8530.0;
carrier.mMax = 6;
carrier.nMax = 6;

pinhoCfg = makePinhoConfig(carrier, "SSSS", 0.0, "navier");
pinhoHz = pinhoDryHz(pinhoCfg);
dowellCfg = makeDowellConfig(carrier, 0.0, 0.0, "restrained");
dowellHz = dowellDryHz(dowellCfg, carrier);

[mGrid, nGrid] = ndgrid(1:carrier.mMax, 1:carrier.nMax);
mList = mGrid(:);
nList = nGrid(:);
aspect = carrier.a/carrier.b;
omegaExact = pi^2*(mList.^2 + (aspect*nList).^2);
timeScale = dryTimeScale(carrier);
exactHz = omegaExact/(2.0*pi*timeScale);
exact = table(mList, nList, omegaExact, exactHz);
exact = sortrows(exact, {'exactHz','mList','nList'});

count = min(12, height(exact));
flatSsss = exact(1:count, :);
flatSsss.modeOrder = (1:count).';
flatSsss.PinhoHz = pinhoHz(1:count);
flatSsss.DowellHz = dowellHz(1:count);
flatSsss.PinhoErrorPercent = 100.0 ...
    *(flatSsss.PinhoHz-flatSsss.exactHz)./flatSsss.exactHz;
flatSsss.DowellErrorPercent = 100.0 ...
    *(flatSsss.DowellHz-flatSsss.exactHz)./flatSsss.exactHz;
flatSsss = movevars(flatSsss, "modeOrder", "Before", 1);
writetable(flatSsss, fullfile(outputDir, ...
    "flat_ssss_analytic_comparison.csv"));

assert(max(abs(flatSsss.PinhoErrorPercent)) < 0.01, ...
    "Pinho failed the flat SSSS analytical spectrum check.");
assert(max(abs(flatSsss.DowellErrorPercent)) < 1.0e-9, ...
    "Dowell failed the flat SSSS analytical spectrum check.");

%% 2. Flat CCCC square: Leissa/NASA SP-160 fundamental parameter
% Omega = omega*a^2*sqrt(rho*h/D).  The thin square CCCC benchmark is
% Omega_1 = 35.985 (usually rounded to 35.99).
ccccReferenceOmega = 35.985;
ccccOrders = [4; 6; 8];
flatCccc = table();
for orderId = 1:numel(ccccOrders)
    order = ccccOrders(orderId);
    oneCarrier = carrier;
    oneCarrier.mMax = order;
    oneCarrier.nMax = order;
    cfg = makePinhoConfig(oneCarrier, "CCCC", 0.0, ...
        "enrichedCosine");
    frequencyHz = pinhoDryHz(cfg);
    omega = 2.0*pi*frequencyHz(1)*dryTimeScale(oneCarrier);
    errorPercent = 100.0 ...
        *(omega-ccccReferenceOmega)/ccccReferenceOmega;
    one = table(order, order, frequencyHz(1), omega, ...
        ccccReferenceOmega, errorPercent, ...
        'VariableNames', {'mMax','nMax','PinhoHz', ...
        'PinhoOmega','referenceOmega','errorPercent'});
    flatCccc = [flatCccc; one]; %#ok<AGROW>
end
writetable(flatCccc, fullfile(outputDir, ...
    "flat_cccc_leissa_comparison.csv"));
assert(abs(flatCccc.errorPercent(end)) < 0.01, ...
    "Pinho failed the flat CCCC square-plate benchmark.");

%% 3. Azzouz FEM: 3-D streamwise cylindrical SSSS panel, H/h=1
% Azzouz Table 4.2:
% a=b=12 in, h=0.04 in, E=71 GPa, nu=0.3, rho=2700 kg/m^3.
% The 17x17 finite-element result is f1=86.2511 Hz.
azzouz.a = 12.0*inch;
azzouz.b = azzouz.a;
azzouz.h = 0.04*inch;
azzouz.E = 71.0e9;
azzouz.nu = 0.30;
azzouz.rho = 2700.0;
azzouzReferenceHz = 86.2511;

azzouzOrders = [4, 4; 6, 6; 8, 6; 10, 6];
azzouzComparison = table();
for orderId = 1:size(azzouzOrders, 1)
    oneCarrier = azzouz;
    oneCarrier.mMax = azzouzOrders(orderId, 1);
    oneCarrier.nMax = azzouzOrders(orderId, 2);
    cfg = makePinhoConfig(oneCarrier, "SSSS", 1.0, "navier");
    frequencyHz = pinhoDryHz(cfg);
    errorPercent = 100.0 ...
        *(frequencyHz(1)-azzouzReferenceHz)/azzouzReferenceHz;
    model = "Pinho";
    inplaneClosure = "pointwise-normal-restraint";
    one = table(model, oneCarrier.mMax, oneCarrier.nMax, ...
        inplaneClosure, frequencyHz(1), azzouzReferenceHz, ...
        errorPercent, 'VariableNames', {'model','mMax','nMax', ...
        'inplaneClosure','frequencyHz','referenceHz','errorPercent'});
    azzouzComparison = [azzouzComparison; one]; %#ok<AGROW>
end

for condition = ["free", "restrained"]
    oneCarrier = azzouz;
    oneCarrier.mMax = 8;
    oneCarrier.nMax = 6;
    cfg = makeDowellConfig(oneCarrier, 8.0, 0.0, condition);
    frequencyHz = dowellDryHz(cfg, oneCarrier);
    errorPercent = 100.0 ...
        *(frequencyHz(1)-azzouzReferenceHz)/azzouzReferenceHz;
    model = "Dowell-Airy";
    inplaneClosure = condition;
    one = table(model, oneCarrier.mMax, oneCarrier.nMax, ...
        inplaneClosure, frequencyHz(1), azzouzReferenceHz, ...
        errorPercent, 'VariableNames', {'model','mMax','nMax', ...
        'inplaneClosure','frequencyHz','referenceHz','errorPercent'});
    azzouzComparison = [azzouzComparison; one]; %#ok<AGROW>
end
writetable(azzouzComparison, fullfile(outputDir, ...
    "azzouz2005_cylindrical_H1_comparison.csv"));

pinhoLimit = azzouzComparison( ...
    azzouzComparison.model == "Pinho" ...
    & azzouzComparison.mMax == max(azzouzOrders(:, 1)), :);
dowellRestrained = azzouzComparison( ...
    azzouzComparison.model == "Dowell-Airy" ...
    & azzouzComparison.inplaneClosure == "restrained", :);
assert(abs(pinhoLimit.errorPercent) < 1.0);
assert(abs(dowellRestrained.errorPercent) < 4.0);

%% 4. Controlled common-SSSS curvature comparison
% This is a model-difference diagnostic, not an external validation.
% Pinho imposes pointwise normal in-plane restraint.  Dowell imposes its
% average restrained-membrane closure; these coincide in the flat limit
% but need not remain identical for curved panels.
curvatures = [0.0; 1.0; 2.0; 5.0; 7.9; 14.6; 22.5];
commonCarrier = carrier;
commonCarrier.mMax = 8;
commonCarrier.nMax = 6;
commonComparison = table();
for caseId = 1:numel(curvatures)
    HOverH = curvatures(caseId);
    pinhoCfg = makePinhoConfig( ...
        commonCarrier, "SSSS", HOverH, "navier");
    pinhoHz = pinhoDryHz(pinhoCfg);
    dowellCfg = makeDowellConfig( ...
        commonCarrier, 8.0*HOverH, 0.0, "restrained");
    dowellHz = dowellDryHz(dowellCfg, commonCarrier);
    for modeOrder = 1:6
        differencePercent = 100.0 ...
            *(pinhoHz(modeOrder)-dowellHz(modeOrder)) ...
            / dowellHz(modeOrder);
        one = table(HOverH, modeOrder, pinhoHz(modeOrder), ...
            dowellHz(modeOrder), differencePercent, ...
            'VariableNames', {'H_over_h','frequencyOrder', ...
            'PinhoHz','DowellHz','differencePercent'});
        commonComparison = [commonComparison; one]; %#ok<AGROW>
    end
end
writetable(commonComparison, fullfile(outputDir, ...
    "common_ssss_curvature_comparison.csv"));

%% Console summary
fprintf("\nFlat SSSS: maximum error over first %d frequencies\n", count);
fprintf("  Pinho       %.3e %%\n", ...
    max(abs(flatSsss.PinhoErrorPercent)));
fprintf("  Dowell-Airy %.3e %%\n", ...
    max(abs(flatSsss.DowellErrorPercent)));
fprintf("Flat CCCC Pinho: Omega1=%.8f, reference=%.5f, error=%.4f %%\n", ...
    flatCccc.PinhoOmega(end), ccccReferenceOmega, ...
    flatCccc.errorPercent(end));
fprintf("Azzouz H/h=1 FEM reference: %.4f Hz\n", azzouzReferenceHz);
disp(azzouzComparison);
fprintf("Controlled common-SSSS first-frequency comparison:\n");
disp(commonComparison(commonComparison.frequencyOrder == 1, :));
fprintf("Results written to %s\n", outputDir);

function cfg = makePinhoConfig( ...
        carrier, boundary, HOverH, basisKind)
cfg = pinhoFlutterPanelConfig( ...
    boundary, HOverH, 100.0, carrier.mMax, carrier.nMax);
cfg.domain.a = carrier.a;
cfg.domain.b = carrier.b;
cfg.material.h = carrier.h;
cfg.material.E = carrier.E;
cfg.material.nu = carrier.nu;
cfg.material.rho = carrier.rho;
cfg.material.ABD = [];
cfg.ritz.basis = basisKind;
if HOverH == 0.0
    cfg.surface.kind = "flat";
else
    cfg.surface.kind = "parabolic";
    cfg.surface.Hx = -HOverH*carrier.h;
    cfg.surface.Hy = 0.0;
    cfg.surface.Hxy = 0.0;
end
abd = makeABD(cfg.material);
beta = sqrt(cfg.aero.Mach^2-1.0);
cfg.aero.dynamicPressure = 100.0*abd.D(1, 1)*beta ...
    /(2.0*carrier.a^3);
cfg.structural.zeta = 0.0;
cfg.loads.pressure = 0.0;
end

function frequencyHz = pinhoDryHz(cfg)
model = buildCurvedPanelModel(cfg);
model = scalePinhoAerodynamics(model, 0.0);
options.inplaneInertia = "neglect";
[~, ~, ~, reduction] = linearStateMatrixAt( ...
    model, zeros(model.ndof, 1), options);
values = eig(reduction.K, reduction.M, "vector");
valid = isfinite(values) & real(values) > 0.0 ...
    & abs(imag(values)) <= 1.0e-8*max(1.0, abs(real(values)));
frequencyHz = sqrt(sort(real(values(valid))))/(2.0*pi);
end

function cfg = makeDowellConfig( ...
        carrier, gammaX, gammaY, inplaneCondition)
cfg = defaultPinhoDowellConfig();
cfg.nu = carrier.nu;
cfg.streamwiseModes = carrier.mMax;
cfg.spanwiseModes = 1:carrier.nMax;
cfg.aspectAB = carrier.a/carrier.b;
cfg.gammaX = gammaX;
cfg.gammaY = gammaY;
cfg.lambda = 0.0;
cfg.muOverM = 0.0;
cfg.inplaneCondition = inplaneCondition;
cfg.staticPressure = 0.0;
cfg.structuralDamping = 0.0;
cfg.acceptanceArithmetic = "critical";
end

function frequencyHz = dowellDryHz(cfg, carrier)
model = buildPinhoDowellRitzModel(cfg);
J = pinhoDowellRitzJacobian( ...
    model, zeros(model.modeCount, 1), 0.0);
values = eig(-J);
valid = isfinite(values) & real(values) > 0.0 ...
    & abs(imag(values)) <= 1.0e-8*max(1.0, abs(real(values)));
frequencyHz = sqrt(sort(real(values(valid)))) ...
    /(2.0*pi*dryTimeScale(carrier));
end

function timeScale = dryTimeScale(carrier)
D = carrier.E*carrier.h^3 ...
    /(12.0*(1.0-carrier.nu^2));
timeScale = carrier.a^2*sqrt(carrier.rho*carrier.h/D);
end
