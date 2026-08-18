%% Compare Pinho trigonometric bases with the Dowell-Airy SSSS model
% This is a controlled basis experiment.  Geometry, material, quadrature,
% aerodynamic damping, transverse-only inertia and lambda search settings
% are identical for all Pinho runs.  Only cfg.ritz.basis changes:
%
%   enrichedCosine : Pinho/ShellPy C0-C1 enriched basis;
%   navier         : u=sin*cos, v=cos*sin, w=sin*sin.  This preserves the
%                    sliding in-plane SSSS constraints;
%   sine           : u=v=w=sin*sin.  This additionally restrains both
%                    in-plane displacement components on all four edges.
%
% The last choice is therefore a diagnostic, not merely a change of the
% transverse basis.  Dowell-Airy eliminates u and v analytically, so exact
% agreement away from the flat limit is not expected from a basis change
% alone.

clear; close all; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

HOverH = (0.0:1.0:5.0).';
mMax = 6;
nMax = 4;
basisKinds = ["enrichedCosine"; "navier"; "sine"];
basisDescriptions = [
    "Pinho enriched C0-C1";
    "field-compatible sliding SSSS trigonometric";
    "all-fields sine, in-plane immovable on every edge"
];

search.lambdaMin = 0.0;
search.lambdaMax = 2000.0;
search.scanStep = 20.0;
search.tolerance = 1.0;
search.maxBisections = 10;
search.stabilityTolerance = 1.0e-7;
search.staticTolerance = 1.0e-8;
% Dowell neglects in-plane inertia.  Use the same assumption so that the
% comparison changes the spatial basis rather than the inertia model.
search.inplaneInertia = "neglect";

outputDir = fullfile(projectRoot, "results", ...
    "pinho_sine_vs_dowell");
if ~isfolder(outputDir)
    mkdir(outputDir);
end

nH = numel(HOverH);
nBasis = numel(basisKinds);
lambdaDowell = nan(nH, 1);
lambdaDowellSecond = nan(nH, 1);
lambdaPinho = nan(nH, nBasis);
massCondition = nan(nH, nBasis);
dominantM = nan(nH, nBasis);
dominantN = nan(nH, nBasis);

for i = 1:nH
    H = HOverH(i);
    fprintf("\n===== H/h = %.3g =====\n", H);

    dowellCfg = defaultPinhoDowellConfig();
    dowellCfg.streamwiseModes = mMax;
    dowellCfg.spanwiseModes = 1:nMax;
    dowellCfg.gammaX = 8.0*H;
    dowellCfg.gammaY = 0.0;
    dowellCfg.muOverM = 0.01;
    dowellCfg.acceptanceArithmetic = "critical";
    dowellModel = buildPinhoDowellRitzModel(dowellCfg);
    dowellWindowOptions = search;
    dowellWindowOptions.boundaryTolerance = search.tolerance;
    dowellWindows = scanPinhoDowellFlutterWindows( ...
        dowellModel, dowellWindowOptions);
    if ~isempty(dowellWindows.windows)
        lambdaDowell(i) = dowellWindows.windows.lambdaStart(1);
    end
    if height(dowellWindows.windows) >= 2
        lambdaDowellSecond(i) = ...
            dowellWindows.windows.lambdaStart(2);
    end

    for j = 1:nBasis
        cfg = pinhoFlutterPanelConfig( ...
            "SSSS", H, 100.0, mMax, nMax);
        cfg.ritz.basis = basisKinds(j);
        model = buildCurvedPanelModel(cfg);
        critical = findPinhoFlutterCriticalLambda(model, search);

        lambdaPinho(i, j) = critical.lambda;
        massCondition(i, j) = cond(model.M);
        dominantM(i, j) = critical.dominantWM;
        dominantN(i, j) = critical.dominantWN;
        fprintf("%-16s lambda_cr=%9.4f, w-mode=(%g,%g), cond(M)=%.3e\n", ...
            basisKinds(j), lambdaPinho(i, j), ...
            dominantM(i, j), dominantN(i, j), massCondition(i, j));
    end
    fprintf("%-16s lambda_cr=%9.4f\n", ...
        "Dowell-Airy", lambdaDowell(i));
end

rows = table();
for j = 1:nBasis
    basis = repmat(basisKinds(j), nH, 1);
    basisDescription = repmat(basisDescriptions(j), nH, 1);
    mOrder = repmat(mMax, nH, 1);
    nOrder = repmat(nMax, nH, 1);
    inplaneInertia = repmat("neglect", nH, 1);
    lambdaModel = lambdaPinho(:, j);
    difference = lambdaModel-lambdaDowell;
    differencePercent = 100.0*difference./lambdaDowell;
    differenceFromSecond = lambdaModel-lambdaDowellSecond;
    differenceFromSecondPercent = ...
        100.0*differenceFromSecond./lambdaDowellSecond;
    one = table(HOverH, basis, basisDescription, mOrder, nOrder, ...
        inplaneInertia, lambdaModel, lambdaDowell, difference, ...
        differencePercent, lambdaDowellSecond, differenceFromSecond, ...
        differenceFromSecondPercent, dominantM(:, j), ...
        dominantN(:, j), massCondition(:, j), ...
        'VariableNames', {'H_over_h','basis','basisDescription', ...
        'mMax','nMax','inplaneInertia','lambdaPinho', ...
        'lambdaDowellFirst','difference','differencePercent', ...
        'lambdaDowellSecond','differenceFromSecond', ...
        'differenceFromSecondPercent','dominantWM','dominantWN', ...
        'massConditionNumber'});
    rows = [rows; one]; %#ok<AGROW>
end

rows = sortrows(rows, {'H_over_h','basis'});
writetable(rows, fullfile(outputDir, ...
    "critical_lambda_comparison.csv"));
disp(rows(:, {'H_over_h','basis','lambdaPinho', ...
    'lambdaDowellFirst','differencePercent','dominantWM','dominantWN'}));
fprintf("Comparison written to %s\n", outputDir);
