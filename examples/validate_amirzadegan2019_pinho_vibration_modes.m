%% Validate Pinho flutter using dry vibration modes as the final basis
% The uploaded elastic-boundary study first solves a reference
% free-vibration problem and then uses the same normalized mode shapes as
% trial and Galerkin weight functions.  This script applies the analogous
% construction to the 2-D Pinho shell:
%
%   1. assemble a 10x3 enriched parent model;
%   2. quasi-statically condense u and v at the dry reference state;
%   3. solve the transverse dry eigenproblem;
%   4. retain the lowest N mass-normalized vibration modes;
%   5. project every current structural/aerodynamic tangent onto them.
%
% The full nonlinear static equilibrium remains on the parent Pinho
% space, so this experiment isolates the dynamic-basis hypothesis without
% changing the membrane closure or the aerostatic equilibrium.

clear; close all; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

HOverH = [0.0; 7.9; 14.6; 22.5];
massRatio = [0.40; 0.13; 0.13; 0.11];
thicknessIn = [0.0082; 0.0076; 0.0082; 0.0077];
lambdaExperiment = pi^4*[16.50; 6.81; 5.73; 5.76];
lambdaPaperFirst = [893; 350; 670; 590];
frequencyExperimentHz = [84; 109; 82; 105];
frequencyPaperHz = [64.3; 107.3; 77.7; 89.8];
Mach = 2.81;

parentMMax = 10;
parentNMax = 3;
modeCounts = [4; 6; 8; 12; 16; 20];

search.lambdaMin = 0.0;
search.lambdaMax = 2000.0;
search.scanStep = 20.0;
search.tolerance = 1.0;
search.maxBisections = 10;
search.stabilityTolerance = 1.0e-7;
search.staticTolerance = 1.0e-8;
search.staticMaxIterations = 50;
search.inplaneInertia = "neglect";

summary = table();
nearSingularState = warning("query", "MATLAB:nearlySingularMatrix");
warning("off", "MATLAB:nearlySingularMatrix");
for caseId = 1:numel(HOverH)
    cfg = andersonConfig(HOverH(caseId), massRatio(caseId), ...
        thicknessIn(caseId), Mach, parentMMax, parentNMax);
    model = buildCurvedPanelModel(cfg);

    % The 2019 calculation used two spanwise-symmetric functions.  Odd
    % parent n indices span that symmetry class for the C-C Pinho set.
    basisOptions.parentTransverseModeMask = ...
        mod(model.basis.n, 2) == 1;

    previousLambda = NaN;
    previousFrequency = NaN;
    for countId = 1:numel(modeCounts)
        modeCount = modeCounts(countId);
        modalBasis = buildPinhoVibrationModeBasis( ...
            model, modeCount, basisOptions);

        oneSearch = search;
        oneSearch.transverseBasis = modalBasis.PhiW;
        critical = findPinhoFlutterCriticalLambda(model, oneSearch);

        lambdaCritical = critical.lambda;
        flutterFrequencyHz = NaN;
        if isfinite(lambdaCritical)
            flutterFrequencyHz = abs(imag( ...
                critical.stability.leadingEigenvalue))/(2.0*pi);
        end
        lambdaChangePercent = relativeChangePercent( ...
            lambdaCritical, previousLambda);
        frequencyChangePercent = relativeChangePercent( ...
            flutterFrequencyHz, previousFrequency);
        lambdaErrorPaperPercent = percentError( ...
            lambdaCritical, lambdaPaperFirst(caseId));
        lambdaErrorExperimentPercent = percentError( ...
            lambdaCritical, lambdaExperiment(caseId));
        frequencyErrorPaperPercent = percentError( ...
            flutterFrequencyHz, frequencyPaperHz(caseId));
        frequencyErrorExperimentPercent = percentError( ...
            flutterFrequencyHz, frequencyExperimentHz(caseId));

        one = table(HOverH(caseId), modeCount, parentMMax, ...
            parentNMax, sum(basisOptions.parentTransverseModeMask), ...
            lambdaExperiment(caseId), lambdaPaperFirst(caseId), ...
            lambdaCritical, lambdaErrorPaperPercent, ...
            lambdaErrorExperimentPercent, flutterFrequencyHz, ...
            frequencyPaperHz(caseId), frequencyExperimentHz(caseId), ...
            frequencyErrorPaperPercent, ...
            frequencyErrorExperimentPercent, ...
            lambdaChangePercent, frequencyChangePercent, ...
            modalBasis.massOrthogonalityError, ...
            modalBasis.stiffnessOffDiagonalError, ...
            'VariableNames', {'H_over_h','vibrationModeCount', ...
            'parentMMax','parentNMax','parentSymmetricCoordinateCount', ...
            'lambdaExperiment','lambdaPaperFirst','lambdaCritical', ...
            'lambdaErrorPaperPercent','lambdaErrorExperimentPercent', ...
            'flutterFrequencyHz','frequencyPaperHz', ...
            'frequencyExperimentHz','frequencyErrorPaperPercent', ...
            'frequencyErrorExperimentPercent','lambdaChangePercent', ...
            'frequencyChangePercent','massOrthogonalityError', ...
            'stiffnessOffDiagonalError'});
        summary = [summary; one]; %#ok<AGROW>

        fprintf(['H/h=%4.1f, Nmode=%2d: lambda=%9.3f, ', ...
            'f=%8.3f Hz, dry f1=%8.3f Hz\n'], ...
            HOverH(caseId), modeCount, lambdaCritical, ...
            flutterFrequencyHz, modalBasis.frequencyHz(1));
        previousLambda = lambdaCritical;
        previousFrequency = flutterFrequencyHz;
    end
end
warning(nearSingularState.state, "MATLAB:nearlySingularMatrix");

outputDir = fullfile(projectRoot, "results", ...
    "amirzadegan2019_pinho_vibration_modes");
if ~isfolder(outputDir)
    mkdir(outputDir);
end
writetable(summary, fullfile(outputDir, ...
    "vibration_mode_count_convergence.csv"));
plotComparison(outputDir, summary, HOverH, lambdaExperiment, ...
    lambdaPaperFirst, frequencyExperimentHz, frequencyPaperHz);
disp(summary);

function cfg = andersonConfig( ...
        HOverH, massRatio, thicknessIn, Mach, mMax, nMax)
inch = 0.0254;
cfg = pinhoFlutterPanelConfig("CCCC", HOverH, 100.0, mMax, nMax);
cfg.domain.a = 9.0*inch;
cfg.domain.b = cfg.domain.a;
cfg.material.h = thicknessIn*inch;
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
cfg.nonlinear.kinematics = "fullGreenLagrange";
end

function value = percentError(modelValue, referenceValue)
if isfinite(modelValue) && isfinite(referenceValue) ...
        && referenceValue ~= 0.0
    value = 100.0*(modelValue-referenceValue)/referenceValue;
else
    value = NaN;
end
end

function value = relativeChangePercent(current, previous)
if isfinite(current) && isfinite(previous) && previous ~= 0.0
    value = 100.0*(current-previous)/abs(previous);
else
    value = NaN;
end
end

function plotComparison(outputDir, summary, HOverH, ...
        lambdaExperiment, lambdaPaperFirst, ...
        frequencyExperimentHz, frequencyPaperHz)
figure("Color", "w", "Position", [100, 100, 1120, 460]);
tiledlayout(1, 2, "TileSpacing", "compact");

nexttile;
plot(HOverH, lambdaExperiment, "ro-", "LineWidth", 1.5, ...
    "DisplayName", "Anderson experiment"); hold on;
plot(HOverH, lambdaPaperFirst, "ks--", "LineWidth", 1.5, ...
    "DisplayName", "2019 computation");
plotModeCounts(summary, "lambdaCritical");
xlabel("H/h"); ylabel("\lambda_{cr}"); grid on;
title("Vibration-mode flutter boundary");
legend("Location", "best");

nexttile;
plot(HOverH, frequencyExperimentHz, "ro-", "LineWidth", 1.5, ...
    "DisplayName", "Anderson experiment"); hold on;
plot(HOverH, frequencyPaperHz, "ks--", "LineWidth", 1.5, ...
    "DisplayName", "2019 computation");
plotModeCounts(summary, "flutterFrequencyHz");
xlabel("H/h"); ylabel("Flutter frequency (Hz)"); grid on;
title("Vibration-mode flutter frequency");
legend("Location", "best");

exportgraphics(gcf, fullfile(outputDir, ...
    "vibration_mode_count_comparison.png"), "Resolution", 200);
close(gcf);
end

function plotModeCounts(summary, variableName)
counts = unique(summary.vibrationModeCount, "stable");
colors = lines(numel(counts));
for countId = 1:numel(counts)
    rows = summary.vibrationModeCount == counts(countId);
    plot(summary.H_over_h(rows), summary.(variableName)(rows), ...
        "o-", "Color", colors(countId, :), "LineWidth", 1.0, ...
        "DisplayName", sprintf("Pinho dry modes N=%d", counts(countId)));
end
end
