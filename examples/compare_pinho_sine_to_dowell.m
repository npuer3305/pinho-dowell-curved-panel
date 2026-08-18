%% 将Pinho三角底与Dowell-Airy SSSS模型进行比较
% 这是一个受控的基函数对比算例。几何、材料、数值积分、
% 气动动力、仅横向惯性和 lambda 搜索设置
% 所有 Pinho 运行都是相同的。  仅 cfg.ritz.basis 发生变化：
%
% enrichedCosine : Pinho/ShellPy C0-C1 富集基函数；
% 纳维：u=sin*cos，v=cos*sin，w=sin*sin。  这保留了
% 滑动面内SSSS约束；
% 正弦：u=v=w=sin*sin。  这还限制了两者
% 所有四个边上的面内位移分量。
%
% 因此，最后的选择是一种诊断，而不仅仅是改变
% 横向基函数。  Dowell-Airy 解析地消除了 u 和 v，非常精确
% 预计基差变化不会导致协议偏离统一限制
% 独自一人。

clear; close all; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

HOverH = (0.0:1.0:5.0).';
mMax = 6;
nMax = 4;
basisKinds = ["enrichedCosine"; "navier"; "sine"];
basisDescriptions = [
    "Pinho enriched C0-C1";
    "场相容滑动 SSSS 三角函数";
    "全场正弦，面内每条边不可移动"
];

search.lambdaMin = 0.0;
search.lambdaMax = 2000.0;
search.scanStep = 20.0;
search.tolerance = 1.0;
search.maxBisections = 10;
search.stabilityTolerance = 1.0e-7;
search.staticTolerance = 1.0e-8;
% Dowell忽略面内惯性。  使用相同的假设，使得
% 比较仅改变空间基函数，不改变惯性模型。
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
        fprintf("%-16s lambda_cr=%9.4f, w 模态=(%g,%g), cond(M)=%.3e\n", ...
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
fprintf("比较结果已写入：%s\n", outputDir);
