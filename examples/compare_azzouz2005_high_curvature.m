%% 渐进式高曲率与Azzouz (2005)比较，图4.33
% 该基准有意关注 H/h = 4、4.5 和 5。
% 比较 H/h=5 时的每个物理激励模型改进，然后
% 评估高曲率范围内的最终SSSSNavier-FSDT模型
% 范围。  没有系数适合数字化参考值。

clear; close all; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

outputDir = fullfile(projectRoot, "results", ...
    "azzouz2005_high_curvature");
if ~isfolder(outputDir)
    mkdir(outputDir);
end

benchmark = readtable(fullfile(projectRoot, "data", ...
    "azzouz2005_fig4_33_digitized.csv"), ...
    "Delimiter", ",", "TextType", "string");

search.lambdaMin = 0.0;
search.lambdaMax = 1000.0;
search.scanStep = 20.0;
search.tolerance = 0.3125;
search.maxBisections = 12;
search.inplaneInertia = "neglect";

%% 1. H/h=5时的渐进变化
stageName = [ ...
    "Pinho KL 富集，完整 GL，保留u/v惯性"
    "Pinho KL 富集+准静态u/v"
    "Pinho KL 富集基 + Marguerre–von Kármán"
    "KL Navier + Marguerre-vK"
    "FSDT Navier + Marguerre-vK"];
stageOrder = [6,4; 6,4; 6,4; 8,5; 8,5];
stageLambda = nan(numel(stageName), 1);
stageFrequency = nan(numel(stageName), 1);
stageWM = nan(numel(stageName), 1);
stageWN = nan(numel(stageName), 1);

for stage = 1:numel(stageName)
    switch stage
        case 1
            cfg = pinhoFlutterPanelConfig("SSSS", 5.0, 100.0, 6, 4);
            cfg.nonlinear.kinematics = "fullGreenLagrange";
            model = buildCurvedPanelModel(cfg);
            oneSearch = search;
            oneSearch.inplaneInertia = "retain";
        case 2
            cfg = pinhoFlutterPanelConfig("SSSS", 5.0, 100.0, 6, 4);
            cfg.nonlinear.kinematics = "fullGreenLagrange";
            model = buildCurvedPanelModel(cfg);
            oneSearch = search;
        case 3
            cfg = pinhoFlutterPanelConfig("SSSS", 5.0, 100.0, 6, 4);
            cfg.nonlinear.kinematics = "marguerreVonKarman";
            model = buildCurvedPanelModel(cfg);
            oneSearch = search;
        case 4
            cfg = azzouz2005PanelConfig(5.0, 100.0, 8, 5);
            cfg.nonlinear.precomputeTensors = false;
            cfg.nonlinear.kinematics = "marguerreVonKarman";
            model = buildCurvedPanelModel(cfg);
            oneSearch = search;
        case 5
            cfg = azzouz2005PanelConfig(5.0, 100.0, 8, 5);
            model = buildAzzouzFSDTRitzModel(cfg);
            oneSearch = search;
    end

    critical = findPinhoFlutterCriticalLambda(model, oneSearch);
    stageLambda(stage) = critical.lambda;
    stageFrequency(stage) = abs( ...
        imag(critical.stability.leadingEigenvalue))/(2*pi);
    stageWM(stage) = critical.dominantWM;
    stageWN(stage) = critical.dominantWN;
    fprintf("%s: lambda_cr=%.6f, f=%.6f Hz, w(%g,%g)\n", ...
        stageName(stage), stageLambda(stage), ...
        stageFrequency(stage), stageWM(stage), stageWN(stage));
end

azzouzWeakH5 = referenceAt(benchmark, 5.0, "modes_6_7");
azzouzMainH5 = referenceAt(benchmark, 5.0, "modes_1_2");
progressive = table(stageName, stageOrder(:,1), stageOrder(:,2), ...
    stageLambda, stageFrequency, stageWM, stageWN, ...
    repmat(azzouzWeakH5, numel(stageName), 1), ...
    100*(stageLambda-azzouzWeakH5)/azzouzWeakH5, ...
    repmat(azzouzMainH5, numel(stageName), 1), ...
    100*(stageLambda-azzouzMainH5)/azzouzMainH5, ...
    'VariableNames', {'stage','mMax','nMax','lambdaFirstInstability', ...
    'frequencyHz','dominantWM','dominantWN','azzouzModes67', ...
    'errorVsModes67Percent','azzouzModes12', ...
    'errorVsModes12Percent'});
writetable(progressive, fullfile(outputDir, ...
    "H5_progressive_improvements.csv"));

%% 2. 最终高曲率对比
heightRise = [4.0; 4.5; 5.0];
computed = nan(size(heightRise));
frequencyHz = nan(size(heightRise));
dominantWM = nan(size(heightRise));
dominantWN = nan(size(heightRise));
azzouzModes67 = nan(size(heightRise));
azzouzModes12 = nan(size(heightRise));

for i = 1:numel(heightRise)
    cfg = azzouz2005PanelConfig(heightRise(i), 100.0, 8, 5);
    model = buildAzzouzFSDTRitzModel(cfg);
    critical = findPinhoFlutterCriticalLambda(model, search);
    computed(i) = critical.lambda;
    frequencyHz(i) = abs( ...
        imag(critical.stability.leadingEigenvalue))/(2*pi);
    dominantWM(i) = critical.dominantWM;
    dominantWN(i) = critical.dominantWN;
    azzouzModes67(i) = referenceAt( ...
        benchmark, heightRise(i), "modes_6_7");
    azzouzModes12(i) = referenceAt( ...
        benchmark, heightRise(i), "modes_1_2");
end

comparison = table(heightRise, computed, frequencyHz, ...
    dominantWM, dominantWN, azzouzModes67, ...
    100*(computed-azzouzModes67)./azzouzModes67, ...
    azzouzModes12, 100*(computed-azzouzModes12)./azzouzModes12, ...
    'VariableNames', {'H_over_h','lambdaFirstInstability', ...
    'frequencyHz','dominantWM','dominantWN','azzouzModes67', ...
    'errorVsModes67Percent','azzouzModes12', ...
    'errorVsModes12Percent'});
writetable(comparison, fullfile(outputDir, ...
    "final_high_curvature_comparison.csv"));

fig = figure("Color", "w", ...
    "Name", "Azzouz 高曲率比较");
plot(heightRise, azzouzModes12, "o-", "LineWidth", 1.5, ...
    "DisplayName", "Azzouz 模态 1/2"); hold on;
plot(heightRise, azzouzModes67, "s--", "LineWidth", 1.5, ...
    "DisplayName", "Azzouz 模态 6/7");
plot(heightRise, computed, "d-", "LineWidth", 1.8, ...
    "DisplayName", "Navier-FSDT Ritz，首次失稳");
grid on; box on;
xlabel("H/h");
ylabel("无量纲压力\lambda");
title("高曲率 SSSS 曲板：无拟合参数");
legend("Location", "best");
exportgraphics(fig, fullfile(outputDir, ...
    "final_high_curvature_comparison.png"), "Resolution", 250);
savefig(fig, fullfile(outputDir, ...
    "final_high_curvature_comparison.fig"));

%% 3. H/h=5空间阶收敛
orders = [4,3; 6,4; 8,5; 10,6];
orderLambda = nan(size(orders,1), 1);
orderFrequency = nan(size(orders,1), 1);
orderWM = nan(size(orders,1), 1);
orderWN = nan(size(orders,1), 1);
for i = 1:size(orders,1)
    cfg = azzouz2005PanelConfig( ...
        5.0, 100.0, orders(i,1), orders(i,2));
    model = buildAzzouzFSDTRitzModel(cfg);
    critical = findPinhoFlutterCriticalLambda(model, search);
    orderLambda(i) = critical.lambda;
    orderFrequency(i) = abs( ...
        imag(critical.stability.leadingEigenvalue))/(2*pi);
    orderWM(i) = critical.dominantWM;
    orderWN(i) = critical.dominantWN;
end
orderConvergence = table(orders(:,1), orders(:,2), orderLambda, ...
    orderFrequency, orderWM, orderWN, ...
    100*(orderLambda-azzouzWeakH5)/azzouzWeakH5, ...
    100*(orderLambda-azzouzMainH5)/azzouzMainH5, ...
    'VariableNames', {'mMax','nMax','lambdaFirstInstability', ...
    'frequencyHz','dominantWM','dominantWN', ...
    'errorVsModes67Percent','errorVsModes12Percent'});
writetable(orderConvergence, fullfile(outputDir, ...
    "H5_spatial_order_convergence.csv"));

%% 4. 最终模型窗口审计从 lambda=0 到 2000
cfg = azzouz2005PanelConfig(5.0, 100.0, 8, 5);
model = buildAzzouzFSDTRitzModel(cfg);
windowOptions.lambdaMin = 0.0;
windowOptions.lambdaMax = 2000.0;
windowOptions.scanStep = 20.0;
windowOptions.boundaryTolerance = 0.3125;
windowOptions.maxBisections = 12;
windowOptions.inplaneInertia = "neglect";
windowOptions.trackModeCount = 12;
windowOptions.verbose = true;
windowOptions.progressEvery = 10;
windowResult = scanPinhoFlutterWindows(model, windowOptions);
writetable(windowResult.scan, fullfile(outputDir, ...
    "H5_scan_0_2000.csv"));
writetable(windowResult.windows, fullfile(outputDir, ...
    "H5_windows_0_2000.csv"));
writetable(windowResult.branchScan, fullfile(outputDir, ...
    "H5_tracked_branches_0_2000.csv"));

disp(progressive);
disp(comparison);
disp(orderConvergence);
disp(windowResult.windows);
fprintf("结果已写入：%s\n", outputDir);

function value = referenceAt(benchmark, heightRise, family)
mask = abs(benchmark.H_over_h-heightRise) < 1.0e-10 ...
    & benchmark.mode_family == family;
if nnz(mask) ~= 1
    error("compare_azzouz2005_high_curvature:reference", ...
        "H/h=%g、%s 的预期值为 Azzouz。", ...
        heightRise, family);
end
value = benchmark.lambda_critical(mask);
end
