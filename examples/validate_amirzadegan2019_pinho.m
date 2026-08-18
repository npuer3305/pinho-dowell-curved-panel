%% Validate the Pinho model against Amirzadegan and Dowell (2019)
% Correlation of Experimental and Computational Results for Flutter of
% Streamwise Curved Plate, AIAA Journal 57(8), 3556-3561.
%
% The paper used 6 streamwise by 2 symmetric spanwise clamped transverse
% modes.  A 6x3 Pinho enriched set contains two symmetric spanwise
% functions (indices 1 and 3) and one antisymmetric function (index 2).
% Results are therefore reported both with all perturbations and with the
% paper-matched symmetric transverse subspace.

clear; close all; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

HOverH = [0.0; 7.9; 14.6; 22.5];
massRatio = [0.40; 0.13; 0.13; 0.11];
thicknessIn = [0.0082; 0.0076; 0.0082; 0.0077];
Mach = 2.81;

% Anderson's exact zero-pressure-difference flutter data are in his
% Table V as A/pi^4.  Amirzadegan and Dowell use the same lambda=A, so
% these experimental values do not need to be read from a plot.
andersonAOverPi4 = [16.50; 6.81; 5.73; 5.76];
lambdaExperiment = pi^4*andersonAOverPi4;

% The computational curves are not tabulated in the 2019 paper and are
% digitized approximately from Figs. 9 and 10.  At H/h about 8 the text
% additionally states that the first window is lambda=350--410 and the
% second window starts at lambda=860.
lambdaPaperFirst = [893; 350; 670; 590];
lambdaPaperSecond = [NaN; 860; NaN; NaN];
frequencyExperimentHz = [84; 109; 82; 105];
frequencyPaperHz = [64.3; 107.3; 77.7; 89.8];

variants = table( ...
    ["Pinho-fullGL-all"; ...
     "Pinho-fullGL-paper-symmetry"; ...
     "Pinho-MvK-paper-symmetry"], ...
    ["fullGreenLagrange"; ...
     "fullGreenLagrange"; ...
     "marguerreVonKarman"], ...
    [false; true; true], ...
    'VariableNames', {'name','kinematics','paperSymmetry'});

scanOptions.lambdaMin = 0.0;
scanOptions.lambdaMax = 2000.0;
scanOptions.scanStep = 20.0;
scanOptions.boundaryTolerance = 1.0;
scanOptions.maxBisections = 10;
scanOptions.stabilityTolerance = 1.0e-7;
scanOptions.staticTolerance = 1.0e-8;
scanOptions.staticMaxIterations = 50;
scanOptions.inplaneInertia = "neglect";
scanOptions.verbose = false;

outputDir = fullfile(projectRoot, "results", ...
    "amirzadegan2019_pinho_validation");
if ~isfolder(outputDir)
    mkdir(outputDir);
end

summary = table();
allWindows = table();
for variantId = 1:height(variants)
    variant = variants(variantId, :);
    for caseId = 1:numel(HOverH)
        cfg = andersonConfig(HOverH(caseId), massRatio(caseId), ...
            thicknessIn(caseId), Mach);
        cfg.nonlinear.kinematics = variant.kinematics;
        model = buildCurvedPanelModel(cfg);

        options = scanOptions;
        if variant.paperSymmetry
            options.transverseModeMask = ...
                mod(model.basis.n, 2) == 1;
        end
        scan = scanPinhoFlutterWindows(model, options);

        lambdaFirst = NaN;
        lambdaSecond = NaN;
        frequencyModelHz = NaN;
        dominantM = NaN;
        dominantN = NaN;
        if ~isempty(scan.windows)
            lambdaFirst = scan.windows.lambdaStart(1);
            [frequencyModelHz, dominantM, dominantN] = ...
                frequencyInsideFirstWindow(model, scan, options);
        end
        if height(scan.windows) >= 2
            lambdaSecond = scan.windows.lambdaStart(2);
        end

        paperCandidates = [lambdaPaperFirst(caseId), ...
            lambdaPaperSecond(caseId)];
        paperCandidates = paperCandidates(isfinite(paperCandidates));
        if isempty(paperCandidates) || ~isfinite(lambdaFirst)
            closestPaperLambda = NaN;
            closestPaperBranch = "";
        else
            [~, closestId] = min(abs(lambdaFirst-paperCandidates));
            closestPaperLambda = paperCandidates(closestId);
            if closestId == 1
                closestPaperBranch = "first";
            else
                closestPaperBranch = "second";
            end
        end

        modelName = string(variant.name);
        boundary = "CCCC";
        modeOrder = "6x3 enriched; 6x2 symmetric w when filtered";
        windowCount = height(scan.windows);
        errorExperimentPercent = percentError( ...
            lambdaFirst, lambdaExperiment(caseId));
        errorPaperFirstPercent = percentError( ...
            lambdaFirst, lambdaPaperFirst(caseId));
        errorClosestPaperPercent = percentError( ...
            lambdaFirst, closestPaperLambda);
        frequencyErrorExperimentPercent = percentError( ...
            frequencyModelHz, frequencyExperimentHz(caseId));
        frequencyErrorPaperPercent = percentError( ...
            frequencyModelHz, frequencyPaperHz(caseId));

        one = table(modelName, boundary, HOverH(caseId), ...
            massRatio(caseId), thicknessIn(caseId), Mach, ...
            string(variant.kinematics), variant.paperSymmetry, ...
            modeOrder, lambdaExperiment(caseId), ...
            lambdaPaperFirst(caseId), lambdaPaperSecond(caseId), ...
            lambdaFirst, lambdaSecond, windowCount, ...
            closestPaperLambda, closestPaperBranch, ...
            errorExperimentPercent, errorPaperFirstPercent, ...
            errorClosestPaperPercent, frequencyExperimentHz(caseId), ...
            frequencyPaperHz(caseId), frequencyModelHz, ...
            frequencyErrorExperimentPercent, ...
            frequencyErrorPaperPercent, dominantM, dominantN, ...
            'VariableNames', {'model','boundary','H_over_h', ...
            'massRatio','thicknessIn','Mach','kinematics', ...
            'paperSymmetry','modeOrder','lambdaExperiment', ...
            'lambdaPaperFirst','lambdaPaperSecond', ...
            'lambdaPinhoFirst','lambdaPinhoSecond','windowCount', ...
            'closestPaperLambda','closestPaperBranch', ...
            'lambdaErrorExperimentPercent', ...
            'lambdaErrorPaperFirstPercent', ...
            'lambdaErrorClosestPaperPercent', ...
            'frequencyExperimentHz','frequencyPaperHz', ...
            'frequencyPinhoHz','frequencyErrorExperimentPercent', ...
            'frequencyErrorPaperPercent','dominantWM','dominantWN'});
        summary = [summary; one]; %#ok<AGROW>

        if ~isempty(scan.windows)
            prefix = table( ...
                repmat(modelName, height(scan.windows), 1), ...
                repmat(HOverH(caseId), height(scan.windows), 1), ...
                'VariableNames', {'model','H_over_h'});
            allWindows = [allWindows; prefix, scan.windows]; %#ok<AGROW>
        end

        fprintf(['%-31s H/h=%4.1f: first=%8.3f, second=%8.3f, ', ...
            'f=%7.2f Hz, windows=%d\n'], modelName, HOverH(caseId), ...
            lambdaFirst, lambdaSecond, frequencyModelHz, windowCount);
    end
end

writetable(summary, fullfile(outputDir, "validation_summary.csv"));
writetable(allWindows, fullfile(outputDir, "all_flutter_windows.csv"));
writePaperData(outputDir, HOverH, lambdaExperiment, ...
    lambdaPaperFirst, lambdaPaperSecond, frequencyExperimentHz, ...
    frequencyPaperHz);
writeAndersonParameters(outputDir, HOverH, thicknessIn, ...
    andersonAOverPi4, lambdaExperiment, frequencyExperimentHz);
plotComparison(outputDir, summary, HOverH, lambdaExperiment, ...
    lambdaPaperFirst, lambdaPaperSecond, frequencyExperimentHz, ...
    frequencyPaperHz);

disp(summary(:, {'model','H_over_h','lambdaExperiment', ...
    'lambdaPaperFirst','lambdaPaperSecond','lambdaPinhoFirst', ...
    'lambdaPinhoSecond','frequencyExperimentHz','frequencyPaperHz', ...
    'frequencyPinhoHz','dominantWM','dominantWN'}));
fprintf("Validation results written to %s\n", outputDir);

function cfg = andersonConfig(HOverH, massRatio, thicknessIn, Mach)
inch = 0.0254;
cfg = pinhoFlutterPanelConfig("CCCC", HOverH, 100.0, 6, 3);
cfg.domain.a = 9.0*inch;
cfg.domain.b = cfg.domain.a;
cfg.material.h = thicknessIn*inch;
% Representative half-hard cartridge/spring-brass values.  Anderson
% specifies the alloy family but does not tabulate a coupon E or density.
% Lambda is independent of these carrier values; dimensional frequency
% is not and must therefore be interpreted together with the dry-mode
% and cavity checks.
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

function [frequencyHz, dominantM, dominantN] = ...
        frequencyInsideFirstWindow(referenceModel, scan, options)
window = scan.windows(1, :);
probeOffset = min(0.25, 0.1*window.width);
lambdaProbe = window.lambdaStart+max(probeOffset, 0.05);
model = scalePinhoAerodynamics(referenceModel, lambdaProbe);
[~, nearest] = min(abs(scan.scan.lambda-lambdaProbe));
staticOptions.maxIterations = options.staticMaxIterations;
staticOptions.tolerance = options.staticTolerance;
staticResult = solveStaticEquilibrium( ...
    model, scan.qHistory(:, nearest), staticOptions);
if ~staticResult.converged
    error("validate_amirzadegan2019_pinho:frequencyStatic", ...
        "Static solve failed at lambda=%.9g.", lambdaProbe);
end
stabilityOptions.inplaneInertia = options.inplaneInertia;
stabilityOptions.stabilityTolerance = options.stabilityTolerance;
if isfield(options, "transverseModeMask")
    stabilityOptions.transverseModeMask = ...
        options.transverseModeMask;
end
stability = pinhoFlutterLinearStability( ...
    model, staticResult.q, stabilityOptions);
frequencyHz = abs(imag(stability.leadingEigenvalue))/(2.0*pi);
dominantM = stability.dominantWM;
dominantN = stability.dominantWN;
end

function value = percentError(modelValue, referenceValue)
if isfinite(modelValue) && isfinite(referenceValue) ...
        && referenceValue ~= 0.0
    value = 100.0*(modelValue-referenceValue)/referenceValue;
else
    value = NaN;
end
end

function writePaperData(outputDir, HOverH, lambdaExperiment, ...
        lambdaPaperFirst, lambdaPaperSecond, ...
        frequencyExperimentHz, frequencyPaperHz)
source = repmat( ...
    "2019 paper: computed curves digitized approximately from Figs. 9-10", ...
    numel(HOverH), 1);
paper = table(HOverH, lambdaExperiment, lambdaPaperFirst, ...
    lambdaPaperSecond, frequencyExperimentHz, frequencyPaperHz, source);
writetable(paper, fullfile(outputDir, "paper_digitized_data.csv"));
end

function writeAndersonParameters(outputDir, HOverH, thicknessIn, ...
        AOverPi4, lambdaExperiment, frequencyExperimentHz)
% Anderson (1963), Table V, rows with DeltaP=0.
riseOverLength = [0.0; 0.007; 0.013; 0.020];
radiusIn = [Inf; 160.75; 86.60; 56.34];
cavityVolumeIn3 = [40.5; 45.6; 49.5; 55.0];
totalPressureCmHg = [60.5; 19.5; 21.0; 17.5];
staticPressurePsi = [0.4225; 0.137; 0.147; 0.123];
temperatureRankine = [207; 205; 208; 210];
source = repmat("Anderson (1963), Table V, DeltaP=0", ...
    numel(HOverH), 1);
parameters = table(HOverH, thicknessIn, riseOverLength, radiusIn, ...
    cavityVolumeIn3, totalPressureCmHg, staticPressurePsi, ...
    temperatureRankine, AOverPi4, lambdaExperiment, ...
    frequencyExperimentHz, source);
writetable(parameters, fullfile(outputDir, ...
    "anderson1963_tableV_parameters.csv"));
end

function plotComparison(outputDir, summary, HOverH, ...
        lambdaExperiment, lambdaPaperFirst, lambdaPaperSecond, ...
        frequencyExperimentHz, frequencyPaperHz)
figure("Color", "w", "Position", [100, 100, 1100, 440]);
tiledlayout(1, 2, "TileSpacing", "compact");

nexttile;
plot(HOverH, lambdaExperiment, "ro-", "LineWidth", 1.5, ...
    "DisplayName", "Anderson experiment"); hold on;
plot(HOverH, lambdaPaperFirst, "ks--", "LineWidth", 1.5, ...
    "DisplayName", "Paper first branch");
validSecond = isfinite(lambdaPaperSecond);
plot(HOverH(validSecond), lambdaPaperSecond(validSecond), ...
    "kd", "LineWidth", 1.5, "MarkerSize", 7, ...
    "DisplayName", "Paper second branch");
plotVariant(summary, "Pinho-fullGL-all", "b^-");
plotVariant(summary, "Pinho-fullGL-paper-symmetry", "mv-");
plotVariant(summary, "Pinho-MvK-paper-symmetry", "g>-");
xlabel("H/h"); ylabel("\lambda_{cr}"); grid on;
title("Flutter boundary");
legend("Location", "best");

nexttile;
plot(HOverH, frequencyExperimentHz, "ro-", "LineWidth", 1.5, ...
    "DisplayName", "Anderson experiment"); hold on;
plot(HOverH, frequencyPaperHz, "ks--", "LineWidth", 1.5, ...
    "DisplayName", "Paper computation");
names = ["Pinho-fullGL-all", ...
    "Pinho-fullGL-paper-symmetry", ...
    "Pinho-MvK-paper-symmetry"];
styles = ["b^-", "mv-", "g>-"];
for k = 1:numel(names)
    rows = summary.model == names(k);
    plot(summary.H_over_h(rows), summary.frequencyPinhoHz(rows), ...
        styles(k), "LineWidth", 1.2, "DisplayName", names(k));
end
xlabel("H/h"); ylabel("Flutter frequency (Hz)"); grid on;
title("Frequency at first onset");
legend("Location", "best");

exportgraphics(gcf, fullfile(outputDir, ...
    "pinho_vs_amirzadegan2019.png"), "Resolution", 200);
close(gcf);
end

function plotVariant(summary, name, style)
rows = summary.model == name;
plot(summary.H_over_h(rows), summary.lambdaPinhoFirst(rows), ...
    style, "LineWidth", 1.2, "DisplayName", name);
end
