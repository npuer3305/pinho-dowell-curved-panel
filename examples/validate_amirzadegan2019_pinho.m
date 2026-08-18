%% 根据Amirzadegan和Dowell验证Pinho模型（2019）
% 颤振实验与计算结果的相关性
% 流向曲板，AIAA Journal 57(8), 3556-3561.
%
% 本文采用6流向2对称展向夹紧横向
% 模态。  一个 6x3 Pinho 富集集合包含两个对称展向
% functions（索引1和3）和一个反对称function（索引2）。
% 因此，报告的结果包括所有扰动和
% 论文匹配对称横向子空间。

clear; close all; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

HOverH = [0.0; 7.9; 14.6; 22.5];
massRatio = [0.40; 0.13; 0.13; 0.11];
thicknessIn = [0.0082; 0.0076; 0.0082; 0.0077];
Mach = 2.81;

% Anderson准确的零压差颤振数据在他的
% 表 V 为 A/pi^4。  Amirzadegan和Dowell使用相同的lambda=A，所以
% 这些实验值不需要从图中读取。
andersonAOverPi4 = [16.50; 6.81; 5.73; 5.76];
lambdaExperiment = pi^4*andersonAOverPi4;

% 2019年的论文中没有列出计算曲线，而是
% 大约从图1和图2数字化。 9 和 10. 上午 8 点左右，文本
% 另外还指出第一个窗口是 lambda=350--410 并且
% 第二个窗口从 lambda=860 开始。
lambdaPaperFirst = [893; 350; 670; 590];
lambdaPaperSecond = [NaN; 860; NaN; NaN];
frequencyExperimentHz = [84; 109; 82; 105];
frequencyPaperHz = [64.3; 107.3; 77.7; 89.8];

variants = table( ...
    ["Pinho-fullGL-all"; ...
     "Pinho-fullGL-论文对称约束"; ...
     "Pinho-MvK-论文对称约束"], ...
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
        modeOrder = "6x3 富集基；筛选后保留 6x2 对称 w 模态";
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

        fprintf(['%-31s H/h=%4.1f: 第一=%8.3f, 第二=%8.3f,', ...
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
fprintf("验证结果已写入：%s\n", outputDir);

function cfg = andersonConfig(HOverH, massRatio, thicknessIn, Mach)
inch = 0.0254;
cfg = pinhoFlutterPanelConfig("CCCC", HOverH, 100.0, 6, 3);
cfg.domain.a = 9.0*inch;
cfg.domain.b = cfg.domain.a;
cfg.material.h = thicknessIn*inch;
% 代表性的半硬墨盒/弹簧黄铜值。  Anderson
% 指定合金系列，但未列出优惠券 E 或密度。
% Lambda 与这些载波值无关；维度频率
% 不是，因此必须与干模态一起解释
% 和空腔检查。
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
        "静态求解在 lambda=%.9g 处失败。", lambdaProbe);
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
    "2019 年论文：根据图 1 和 2 近似数字化的计算曲线。 9-10", ...
    numel(HOverH), 1);
paper = table(HOverH, lambdaExperiment, lambdaPaperFirst, ...
    lambdaPaperSecond, frequencyExperimentHz, frequencyPaperHz, source);
writetable(paper, fullfile(outputDir, "paper_digitized_data.csv"));
end

function writeAndersonParameters(outputDir, HOverH, thicknessIn, ...
        AOverPi4, lambdaExperiment, frequencyExperimentHz)
% Anderson (1963)，表 V，DeltaP=0 的行。
riseOverLength = [0.0; 0.007; 0.013; 0.020];
radiusIn = [Inf; 160.75; 86.60; 56.34];
cavityVolumeIn3 = [40.5; 45.6; 49.5; 55.0];
totalPressureCmHg = [60.5; 19.5; 21.0; 17.5];
staticPressurePsi = [0.4225; 0.137; 0.147; 0.123];
temperatureRankine = [207; 205; 208; 210];
source = repmat("Anderson（1963）表 V，DeltaP=0", ...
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
    "DisplayName", "Anderson 实验"); hold on;
plot(HOverH, lambdaPaperFirst, "ks--", "LineWidth", 1.5, ...
    "DisplayName", "论文第一分支");
validSecond = isfinite(lambdaPaperSecond);
plot(HOverH(validSecond), lambdaPaperSecond(validSecond), ...
    "kd", "LineWidth", 1.5, "MarkerSize", 7, ...
    "DisplayName", "论文第二分支");
plotVariant(summary, "Pinho-fullGL-all", "b^-");
plotVariant(summary, "Pinho-fullGL-论文对称约束", "mv-");
plotVariant(summary, "Pinho-MvK-论文对称约束", "g>-");
xlabel("H/h"); ylabel("\lambda_{cr}"); grid on;
title("颤振边界");
legend("Location", "best");

nexttile;
plot(HOverH, frequencyExperimentHz, "ro-", "LineWidth", 1.5, ...
    "DisplayName", "Anderson 实验"); hold on;
plot(HOverH, frequencyPaperHz, "ks--", "LineWidth", 1.5, ...
    "DisplayName", "论文计算");
names = ["Pinho-fullGL-all", ...
    "Pinho-fullGL-论文对称约束", ...
    "Pinho-MvK-论文对称约束"];
styles = ["b^-", "mv-", "g>-"];
for k = 1:numel(names)
    rows = summary.model == names(k);
    plot(summary.H_over_h(rows), summary.frequencyPinhoHz(rows), ...
        styles(k), "LineWidth", 1.2, "DisplayName", names(k));
end
xlabel("H/h"); ylabel("颤振频率 (Hz)"); grid on;
title("首次失稳频率");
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
