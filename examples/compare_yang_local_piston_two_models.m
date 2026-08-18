%% Compare curvature-modified and Yang local piston aerodynamics
% Both structural formulations use the same streamwise local mean-flow
% profile.  The self-contained run uses a tangent-wedge shock-expansion
% estimate of that profile because Yang et al. did not publish their CFD
% field arrays.  Replace cfg.aero.localFlow by exported CFD tables for a
% strict quantitative reproduction of the 2014 paper.

clear; close all; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));
outputDir = fullfile(projectRoot, "results", ...
    "yang_local_piston_comparison");
if ~isfolder(outputDir)
    mkdir(outputDir);
end

HOverH = [0.0; 0.1; 1.0; 5.0; 10.0];
scan.lambdaMin = 0.0;
scan.lambdaMax = 2000.0;
scan.scanStep = 20.0;
scan.boundaryTolerance = 1.0;
scan.maxBisections = 10;
scan.stabilityTolerance = 1.0e-7;
scan.staticTolerance = 1.0e-8;
scan.staticMaxIterations = 45;
scan.inplaneInertia = "neglect";
scan.verbose = false;

allWindows = table();
onsetSummary = table();
for caseId = 1:numel(HOverH)
    curvature = HOverH(caseId);
    fprintf("\nYang local-piston comparison H/h=%.3g\n", curvature);

    pinhoCfg = yangCarrierConfig(curvature, 100.0);
    profileOptions.source = "tangentWedge";
    profileOptions.sampleCount = 401;
    profileOptions.compressionSlopeSign = 1.0;
    localFlow = makeYangLocalFlowProfile(pinhoCfg, profileOptions);
    writeLocalFlow(outputDir, curvature, localFlow);

    pinhoBaselineCfg = pinhoCfg;
    pinhoBaselineCfg.aero.model = "curvatureModified";
    pinhoBaseline = buildCurvedPanelModel(pinhoBaselineCfg);

    pinhoYangCfg = pinhoCfg;
    pinhoYangCfg.aero.model = "yangLocalPiston";
    pinhoYangCfg.aero.localFlow = localFlow;
    pinhoYang = buildCurvedPanelModel(pinhoYangCfg);

    dowellBaselineCfg = dowellCarrierConfig(curvature);
    dowellBaseline = buildPinhoDowellRitzModel(dowellBaselineCfg);

    dowellYangCfg = dowellBaselineCfg;
    dowellYangCfg.aero.model = "yangLocalPiston";
    dowellYangCfg.aero.localFlow = localFlow;
    dowellYang = buildPinhoDowellRitzModel(dowellYangCfg);

    results = { ...
        scanPinhoFlutterWindows(pinhoBaseline, scan), ...
        scanPinhoFlutterWindows(pinhoYang, scan), ...
        scanPinhoDowellFlutterWindows(dowellBaseline, scan), ...
        scanPinhoDowellFlutterWindows(dowellYang, scan)};
    structuralModel = [ ...
        "Pinho"; "Pinho"; "Dowell-Airy"; "Dowell-Airy"];
    aerodynamicModel = [ ...
        "curvatureModified"; "yangLocalPiston"; ...
        "curvatureModified"; "yangLocalPiston"];

    for resultId = 1:numel(results)
        result = results{resultId};
        tagged = tagWindows(result.windows, curvature, ...
            structuralModel(resultId), aerodynamicModel(resultId), ...
            localFlow.qualification);
        allWindows = [allWindows; tagged]; %#ok<AGROW>
        onsetSummary = [onsetSummary; summarizeOnset( ...
            result, curvature, structuralModel(resultId), ...
            aerodynamicModel(resultId), localFlow)]; %#ok<AGROW>
        writeScan(outputDir, curvature, structuralModel(resultId), ...
            aerodynamicModel(resultId), result);
    end
    writetable(allWindows, fullfile(outputDir, ...
        "all_flutter_windows.csv"));
    writetable(onsetSummary, fullfile(outputDir, ...
        "first_onset_summary.csv"));
    disp(onsetSummary(onsetSummary.H_over_h == curvature, ...
        {'structuralModel','aerodynamicModel','firstOnsetLambda', ...
        'firstRestabilizationLambda','minimumLocalMach', ...
        'maximumStaticPressureRatio'}));
end

plotOnsets(outputDir, onsetSummary);
fprintf("\nResults written to %s\n", outputDir);

function cfg = yangCarrierConfig(HOverH, lambdaReference)
cfg = pinhoFlutterPanelConfig("SSSS", HOverH, ...
    lambdaReference, 6, 4);
cfg.domain.a = 0.5;
cfg.domain.b = 0.5;
cfg.material.h = 0.002;
cfg.material.E = 78.55e9;
cfg.material.nu = 0.30;
cfg.material.rho = 2710.0;
cfg.material.ABD = [];
cfg.surface.kind = "parabolic";
cfg.surface.Hx = -HOverH*cfg.material.h;
cfg.surface.Hy = 0.0;
cfg.surface.Hxy = 0.0;
cfg.ritz.basis = "navier";
cfg.quad.nx = 20;
cfg.quad.ny = 16;
cfg.aero.Mach = 2.0;
cfg.aero.rhoInf = 0.364;
cfg.aero.soundSpeed = 295.065;
cfg.aero.UInf = cfg.aero.Mach*cfg.aero.soundSpeed;
cfg.aero.flowAngle = 0.0;
cfg.aero.pressureSign = -1.0;
cfg.aero.includeDamping = true;
cfg.aero.nondimDampingParameter = 0.01;
abd = makeABD(cfg.material);
beta = sqrt(cfg.aero.Mach^2-1.0);
cfg.aero.dynamicPressure = lambdaReference*abd.D(1, 1)*beta ...
    /(2.0*cfg.domain.a^3);
cfg.loads.pressure = 0.0;
cfg.structural.zeta = 0.0;
end

function cfg = dowellCarrierConfig(HOverH)
cfg = defaultPinhoDowellConfig();
cfg.nu = 0.30;
cfg.streamwiseModes = 8;
cfg.spanwiseModes = 1:3;
cfg.aspectAB = 1.0;
cfg.gammaX = 8.0*HOverH;
cfg.gammaY = 0.0;
cfg.muOverM = 0.01;
cfg.inplaneCondition = "restrained";
cfg.staticPressure = 0.0;
cfg.structuralDamping = 0.0;
cfg.acceptanceArithmetic = "critical";
cfg.aero.model = "curvatureModified";
cfg.aero.pressureSign = -1.0;
end

function tagged = tagWindows( ...
        windows, curvature, structuralModel, aerodynamicModel, qualification)
n = height(windows);
prefix = table(repmat(curvature, n, 1), ...
    repmat(structuralModel, n, 1), ...
    repmat(aerodynamicModel, n, 1), ...
    repmat(string(qualification), n, 1), ...
    'VariableNames', {'H_over_h','structuralModel', ...
    'aerodynamicModel','meanFlowQualification'});
tagged = [prefix, windows];
end

function row = summarizeOnset( ...
        result, curvature, structuralModel, aerodynamicModel, localFlow)
firstOnsetLambda = NaN;
firstRestabilizationLambda = NaN;
onsets = result.transitions.lambda( ...
    result.transitions.type == "onset");
restabilizations = result.transitions.lambda( ...
    result.transitions.type == "restabilization");
if ~isempty(onsets)
    firstOnsetLambda = onsets(1);
end
if ~isempty(restabilizations)
    afterFirst = restabilizations( ...
        restabilizations > firstOnsetLambda);
    if ~isempty(afterFirst)
        firstRestabilizationLambda = afterFirst(1);
    end
end
minimumLocalMach = min(localFlow.localMach);
maximumLocalMach = max(localFlow.localMach);
maximumStaticPressureRatio = max(abs( ...
    localFlow.localPressure/localFlow.referenceStaticPressure-1.0));
meanFlowSource = string(localFlow.source);
row = table(curvature, structuralModel, aerodynamicModel, ...
    firstOnsetLambda, firstRestabilizationLambda, ...
    height(result.windows), minimumLocalMach, maximumLocalMach, ...
    maximumStaticPressureRatio, meanFlowSource, ...
    'VariableNames', {'H_over_h','structuralModel', ...
    'aerodynamicModel','firstOnsetLambda', ...
    'firstRestabilizationLambda','unstableWindowCount', ...
    'minimumLocalMach','maximumLocalMach', ...
    'maximumStaticPressureRatio','meanFlowSource'});
end

function writeLocalFlow(outputDir, curvature, profile)
tag = curvatureTag(curvature);
data = table(profile.xi, profile.surfaceSlope, ...
    profile.surfaceAngle, profile.mu, profile.localMach, ...
    profile.localDynamicPressure, profile.localVelocity, ...
    profile.localPressure, profile.slopeRatio, ...
    profile.dampingRatio, profile.staticSlopeEquivalent, ...
    profile.waveKind, 'VariableNames', {'xi','surfaceSlope', ...
    'surfaceAngle','mu','localMach','localDynamicPressure', ...
    'localVelocity','localPressure','slopeRatio','dampingRatio', ...
    'staticSlopeEquivalent','waveKind'});
writetable(data, fullfile(outputDir, ...
    "local_flow_H_" + tag + ".csv"));
end

function writeScan( ...
        outputDir, curvature, structuralModel, aerodynamicModel, result)
tag = curvatureTag(curvature);
structuralTag = replace(structuralModel, "-", "_");
aeroTag = replace(aerodynamicModel, "-", "_");
base = structuralTag + "_" + aeroTag + "_H_" + tag;
writetable(result.scan, fullfile(outputDir, base + "_scan.csv"));
writetable(result.transitions, ...
    fullfile(outputDir, base + "_transitions.csv"));
writetable(result.windows, ...
    fullfile(outputDir, base + "_windows.csv"));
end

function plotOnsets(outputDir, summary)
figure('Color', 'w');
hold on;
combinations = unique(summary(:, ...
    {'structuralModel','aerodynamicModel'}), "rows");
styles = {'-o','--o','-s','--s'};
for i = 1:height(combinations)
    rows = summary.structuralModel == combinations.structuralModel(i) ...
        & summary.aerodynamicModel == combinations.aerodynamicModel(i);
    plot(summary.H_over_h(rows), summary.firstOnsetLambda(rows), ...
        styles{i}, 'LineWidth', 1.4, 'DisplayName', ...
        combinations.structuralModel(i) + " / " ...
        + combinations.aerodynamicModel(i));
end
xlabel('H/h');
ylabel('First onset \lambda');
grid on;
legend('Location', 'best');
exportgraphics(gcf, fullfile(outputDir, ...
    "first_onset_comparison.png"), 'Resolution', 180);
close(gcf);
end

function tag = curvatureTag(curvature)
tag = replace(sprintf("%.1f", curvature), ".", "p");
end
