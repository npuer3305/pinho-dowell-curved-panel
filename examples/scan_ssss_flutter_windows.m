%% 扫描从 lambda=0 到 2000 的每个SSSS颤振区间
% Pinho 富集模型：6x4。
% Dowell-Airy验收模型：m=1:8，q=1:3。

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
    % 在构建下一个曲线模型之前释放数值积分缓存。
    clear oneCase;
    if usejava("jvm")
        java.lang.System.gc();
    end
end

disp(allWindows);
fprintf("窗口概要：%s\n", ...
    fullfile(outputDir, "all_flutter_windows.csv"));
