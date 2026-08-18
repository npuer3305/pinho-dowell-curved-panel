%% Full flutter windows for Pinho dry-vibration-mode truncations
% N=6 follows the uploaded study's modal truncation count.  N=12 is the
% smallest count that was converged for the present 10x3 parent space in
% validate_amirzadegan2019_pinho_vibration_modes.m.

clear; close all; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

HOverH = [0.0; 7.9; 14.6; 22.5];
massRatio = [0.40; 0.13; 0.13; 0.11];
thicknessIn = [0.0082; 0.0076; 0.0082; 0.0077];
Mach = 2.81;
modeCounts = [6; 12];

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

summary = table();
allWindows = table();
nearSingularState = warning("query", "MATLAB:nearlySingularMatrix");
warning("off", "MATLAB:nearlySingularMatrix");
for caseId = 1:numel(HOverH)
    cfg = andersonConfig(HOverH(caseId), massRatio(caseId), ...
        thicknessIn(caseId), Mach, 10, 3);
    model = buildCurvedPanelModel(cfg);
    basisOptions.parentTransverseModeMask = ...
        mod(model.basis.n, 2) == 1;

    for countId = 1:numel(modeCounts)
        modeCount = modeCounts(countId);
        modalBasis = buildPinhoVibrationModeBasis( ...
            model, modeCount, basisOptions);
        oneOptions = options;
        oneOptions.transverseBasis = modalBasis.PhiW;
        scan = scanPinhoFlutterWindows(model, oneOptions);

        firstOnset = NaN;
        secondOnset = NaN;
        if ~isempty(scan.windows)
            firstOnset = scan.windows.lambdaStart(1);
        end
        if height(scan.windows) >= 2
            secondOnset = scan.windows.lambdaStart(2);
        end
        windowCount = height(scan.windows);
        oneSummary = table(HOverH(caseId), modeCount, ...
            firstOnset, secondOnset, windowCount, ...
            'VariableNames', {'H_over_h','vibrationModeCount', ...
            'firstOnset','secondOnset','windowCount'});
        summary = [summary; oneSummary]; %#ok<AGROW>

        if ~isempty(scan.windows)
            prefix = table( ...
                repmat(HOverH(caseId), height(scan.windows), 1), ...
                repmat(modeCount, height(scan.windows), 1), ...
                'VariableNames', {'H_over_h','vibrationModeCount'});
            allWindows = [allWindows; prefix, scan.windows]; %#ok<AGROW>
        end
        fprintf("H/h=%4.1f, Nmode=%2d: windows=%d, first=%g, second=%g\n", ...
            HOverH(caseId), modeCount, windowCount, ...
            firstOnset, secondOnset);
    end
end
warning(nearSingularState.state, "MATLAB:nearlySingularMatrix");

outputDir = fullfile(projectRoot, "results", ...
    "amirzadegan2019_pinho_vibration_modes");
if ~isfolder(outputDir)
    mkdir(outputDir);
end
writetable(summary, fullfile(outputDir, ...
    "vibration_mode_window_summary.csv"));
writetable(allWindows, fullfile(outputDir, ...
    "vibration_mode_all_windows.csv"));
disp(summary);
disp(allWindows);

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
