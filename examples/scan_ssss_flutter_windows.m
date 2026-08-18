%% Scan every SSSS flutter window from lambda=0 to 2000
% Pinho enriched model: 6x4.
% Dowell-Airy acceptance model: m=1:8, q=1:3.

clear; close all; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

HOverH = [0.0; 0.5; 1.0; 2.0; 3.0; 4.0; 5.0];
outputDir = fullfile(projectRoot, "results", "ssss_flutter_windows");
if ~isfolder(outputDir)
    mkdir(outputDir);
end

scan.lambdaMin = 0.0;
scan.lambdaMax = 2000.0;
scan.scanStep = 10.0;
scan.boundaryTolerance = 0.5;
scan.maxBisections = 12;
scan.stabilityTolerance = 1.0e-7;
scan.staticTolerance = 1.0e-8;
scan.verbose = true;
scan.progressEvery = 20;

allWindows = table();
for i = 1:numel(HOverH)
    curvature = HOverH(i);
    fprintf("\n===== H/h = %.3g (%d/%d) =====\n", ...
        curvature, i, numel(HOverH));
    oneCase = scanSsssFlutterWindowCase( ...
        curvature, outputDir, scan);
    disp(oneCase.summary(:, {'model','windowId','lambdaStart', ...
        'lambdaEnd','leftBoundary','rightBoundary'}));
    allWindows = [allWindows; oneCase.summary]; %#ok<AGROW>

    writetable(allWindows, fullfile(outputDir, "all_flutter_windows.csv"));
    % Release quadrature caches before constructing the next curved model.
    clear oneCase;
    if usejava("jvm")
        java.lang.System.gc();
    end
end

disp(allWindows);
fprintf("Window summary: %s\n", ...
    fullfile(outputDir, "all_flutter_windows.csv"));
