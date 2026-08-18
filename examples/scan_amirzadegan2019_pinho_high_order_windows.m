%% High-order Pinho flutter-window scan for the Anderson panel cases
% Complements converge_amirzadegan2019_pinho.m by scanning every stable
% and unstable interval over 0 <= lambda <= 2000 at the largest audited
% streamwise order.  The spanwise perturbation space is restricted to
% the two symmetric functions used in the 2019 paper.

clear; close all; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

HOverH = [0.0; 7.9; 14.6; 22.5];
massRatio = [0.40; 0.13; 0.13; 0.11];
thicknessIn = [0.0082; 0.0076; 0.0082; 0.0077];
Mach = 2.81;

options.lambdaMin = 0.0;
options.lambdaMax = 2000.0;
options.scanStep = 20.0;
options.boundaryTolerance = 1.0;
options.maxBisections = 10;
options.stabilityTolerance = 1.0e-7;
options.staticTolerance = 1.0e-8;
options.staticMaxIterations = 50;
options.inplaneInertia = "neglect";
options.verbose = false;

allWindows = table();
summary = table();
nearSingularState = warning("query", "MATLAB:nearlySingularMatrix");
warning("off", "MATLAB:nearlySingularMatrix");
for caseId = 1:numel(HOverH)
    cfg = andersonConfig(HOverH(caseId), massRatio(caseId), ...
        thicknessIn(caseId), Mach, 10, 3);
    model = buildCurvedPanelModel(cfg);
    options.transverseModeMask = mod(model.basis.n, 2) == 1;
    scan = scanPinhoFlutterWindows(model, options);

    firstOnset = NaN;
    secondOnset = NaN;
    if ~isempty(scan.windows)
        firstOnset = scan.windows.lambdaStart(1);
    end
    if height(scan.windows) >= 2
        secondOnset = scan.windows.lambdaStart(2);
    end
    windowCount = height(scan.windows);
    oneSummary = table(HOverH(caseId), firstOnset, secondOnset, ...
        windowCount, ...
        'VariableNames', {'H_over_h','firstOnset','secondOnset', ...
        'windowCount'});
    summary = [summary; oneSummary]; %#ok<AGROW>

    if ~isempty(scan.windows)
        prefix = table( ...
            repmat(HOverH(caseId), height(scan.windows), 1), ...
            repmat(10, height(scan.windows), 1), ...
            repmat(3, height(scan.windows), 1), ...
            'VariableNames', {'H_over_h','mMax','nMax'});
        allWindows = [allWindows; prefix, scan.windows]; %#ok<AGROW>
    end
    fprintf("H/h=%4.1f: %d windows; first=%g, second=%g\n", ...
        HOverH(caseId), windowCount, firstOnset, secondOnset);
end
warning(nearSingularState.state, "MATLAB:nearlySingularMatrix");

outputDir = fullfile(projectRoot, "results", ...
    "amirzadegan2019_pinho_validation");
if ~isfolder(outputDir)
    mkdir(outputDir);
end
writetable(summary, fullfile(outputDir, ...
    "high_order_window_summary.csv"));
writetable(allWindows, fullfile(outputDir, ...
    "high_order_all_windows.csv"));
disp(summary);
disp(allWindows);

lambdaExperiment = pi^4*[16.50; 6.81; 5.73; 5.76];
lambdaPaperFirst = [893; 350; 670; 590];
figure("Color", "w", "Position", [100, 100, 720, 480]);
plot(HOverH, lambdaExperiment, "ro-", "LineWidth", 1.5, ...
    "DisplayName", "Anderson experiment"); hold on;
plot(HOverH, lambdaPaperFirst, "ks--", "LineWidth", 1.5, ...
    "DisplayName", "2019 paper computation");
plot(summary.H_over_h, summary.firstOnset, "b^-", ...
    "LineWidth", 1.5, "DisplayName", ...
    "Pinho 10x3, two symmetric spanwise modes");
xlabel("H/h"); ylabel("\lambda_{cr}"); grid on;
title("High-order Pinho first instability");
legend("Location", "best");
exportgraphics(gcf, fullfile(outputDir, ...
    "high_order_first_onset_comparison.png"), "Resolution", 200);
close(gcf);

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
