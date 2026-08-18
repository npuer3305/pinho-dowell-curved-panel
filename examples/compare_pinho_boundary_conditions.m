%% Compare flutter boundaries using one Pinho enriched-Ritz formulation
% Edge order for the four-letter preset is
% [xi1=0, xi1=a, xi2=0, xi2=b].

clear; close all; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

boundaryPresets = ["SSSS", "CCCC", "CFFF"];
HOverH = 0.0;
lambdaReference = 100.0;

search.lambdaMin = 0.0;
search.lambdaMax = 3000.0;
search.scanStep = 50.0;
search.tolerance = 1.0;
search.maxBisections = 12;
search.stabilityTolerance = 1.0e-7;

result = table();
for i = 1:numel(boundaryPresets)
    boundary = boundaryPresets(i);
    if boundary == "CFFF"
        mMax = 5;
        nMax = 5;
    elseif boundary == "SSSS"
        % Six streamwise terms are sufficient for the flat Dowell check.
        mMax = 6;
        nMax = 4;
    else
        mMax = 5;
        nMax = 4;
    end

    cfg = pinhoFlutterPanelConfig( ...
        boundary, HOverH, lambdaReference, mMax, nMax);
    model = buildCurvedPanelModel(cfg);
    critical = findPinhoFlutterCriticalLambda(model, search);

    [~, dryValues] = eig(model.Ks, model.M, "vector");
    dryValues = real(dryValues(isfinite(dryValues) & real(dryValues) > 1.0));
    firstFrequencyHz = sqrt(min(dryValues)) / (2.0*pi);

    row = table(boundary, model.ndof, firstFrequencyHz, ...
        critical.lambda, critical.lambdaLow, critical.lambdaHigh, ...
        critical.stability.maxReal, critical.dominantField, ...
        critical.dominantM, critical.dominantN, ...
        'VariableNames', {'boundary','full_dofs','first_frequency_Hz', ...
        'lambda_critical','lambda_low','lambda_high','growth_rate', ...
        'dominant_field','dominant_m','dominant_n'});
    result = [result; row]; %#ok<AGROW>
end

disp(result);

figureHandle = figure( ...
    "Name", "Pinho boundary-condition comparison", "Color", "w");
bar(categorical(result.boundary), result.lambda_critical, ...
    "FaceColor", [0.20, 0.48, 0.76]);
grid on; box on;
ylabel("critical nondimensional pressure \lambda_{cr}");
title("Same Pinho model, different enriched-Ritz boundaries");

outputDir = fullfile(projectRoot, "results", "pinho_boundary_comparison");
if ~isfolder(outputDir)
    mkdir(outputDir);
end
writetable(result, fullfile(outputDir, "critical_flutter_by_boundary.csv"));
exportgraphics(figureHandle, ...
    fullfile(outputDir, "critical_flutter_by_boundary.png"), ...
    "Resolution", 300);
