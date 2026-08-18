%% 使用干振动模态作为最终基函数验证Pinho颤振
% 上传的弹性边界研究首先解决了一个参考
% 自由振动问题，然后使用相同的归一化振型
% 试验权重函数和伽辽金权重函数。  该脚本应用类似的
% 构建二维Pinho壳：
%
% 1. 组装一个10x3富集父模型；
% 2.在干参考状态下准静态凝聚u和v；
% 3、解决横向干本征问题；
% 4.保留最低N个质量归一化振动模态；
% 5. 将当前的每个结构/空气动力学切线投影到它们上。
%
% 完全的非线性静态平衡保持在母体上Pinho
% 空间，因此该算例只考察动力学基函数假设，而不
% 改变膜闭合或空气静力平衡。

clear; close all; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

HOverH = [0.0; 7.9; 14.6; 22.5];
massRatio = [0.40; 0.13; 0.13; 0.11];
thicknessIn = [0.0082; 0.0076; 0.0082; 0.0077];
lambdaExperiment = pi^4*[16.50; 6.81; 5.73; 5.76];
lambdaPaperFirst = [893; 350; 670; 590];
frequencyExperimentHz = [84; 109; 82; 105];
frequencyPaperHz = [64.3; 107.3; 77.7; 89.8];
Mach = 2.81;

parentMMax = 10;
parentNMax = 3;
modeCounts = [4; 6; 8; 12; 16; 20];

search.lambdaMin = 0.0;
search.lambdaMax = 2000.0;
search.scanStep = 20.0;
search.tolerance = 1.0;
search.maxBisections = 10;
search.stabilityTolerance = 1.0e-7;
search.staticTolerance = 1.0e-8;
search.staticMaxIterations = 50;
search.inplaneInertia = "neglect";

summary = table();
nearSingularState = warning("query", "MATLAB:nearlySingularMatrix");
warning("off", "MATLAB:nearlySingularMatrix");
for caseId = 1:numel(HOverH)
    cfg = andersonConfig(HOverH(caseId), massRatio(caseId), ...
        thicknessIn(caseId), Mach, parentMMax, parentNMax);
    model = buildCurvedPanelModel(cfg);

    % 2019年的计算使用了两个展向对称函数。  奇数
    % 父 n 个索引跨越 C-C Pinho 集的对称类。
    basisOptions.parentTransverseModeMask = ...
        mod(model.basis.n, 2) == 1;

    previousLambda = NaN;
    previousFrequency = NaN;
    for countId = 1:numel(modeCounts)
        modeCount = modeCounts(countId);
        modalBasis = buildPinhoVibrationModeBasis( ...
            model, modeCount, basisOptions);

        oneSearch = search;
        oneSearch.transverseBasis = modalBasis.PhiW;
        critical = findPinhoFlutterCriticalLambda(model, oneSearch);

        lambdaCritical = critical.lambda;
        flutterFrequencyHz = NaN;
        if isfinite(lambdaCritical)
            flutterFrequencyHz = abs(imag( ...
                critical.stability.leadingEigenvalue))/(2.0*pi);
        end
        lambdaChangePercent = relativeChangePercent( ...
            lambdaCritical, previousLambda);
        frequencyChangePercent = relativeChangePercent( ...
            flutterFrequencyHz, previousFrequency);
        lambdaErrorPaperPercent = percentError( ...
            lambdaCritical, lambdaPaperFirst(caseId));
        lambdaErrorExperimentPercent = percentError( ...
            lambdaCritical, lambdaExperiment(caseId));
        frequencyErrorPaperPercent = percentError( ...
            flutterFrequencyHz, frequencyPaperHz(caseId));
        frequencyErrorExperimentPercent = percentError( ...
            flutterFrequencyHz, frequencyExperimentHz(caseId));

        one = table(HOverH(caseId), modeCount, parentMMax, ...
            parentNMax, sum(basisOptions.parentTransverseModeMask), ...
            lambdaExperiment(caseId), lambdaPaperFirst(caseId), ...
            lambdaCritical, lambdaErrorPaperPercent, ...
            lambdaErrorExperimentPercent, flutterFrequencyHz, ...
            frequencyPaperHz(caseId), frequencyExperimentHz(caseId), ...
            frequencyErrorPaperPercent, ...
            frequencyErrorExperimentPercent, ...
            lambdaChangePercent, frequencyChangePercent, ...
            modalBasis.massOrthogonalityError, ...
            modalBasis.stiffnessOffDiagonalError, ...
            'VariableNames', {'H_over_h','vibrationModeCount', ...
            'parentMMax','parentNMax','parentSymmetricCoordinateCount', ...
            'lambdaExperiment','lambdaPaperFirst','lambdaCritical', ...
            'lambdaErrorPaperPercent','lambdaErrorExperimentPercent', ...
            'flutterFrequencyHz','frequencyPaperHz', ...
            'frequencyExperimentHz','frequencyErrorPaperPercent', ...
            'frequencyErrorExperimentPercent','lambdaChangePercent', ...
            'frequencyChangePercent','massOrthogonalityError', ...
            'stiffnessOffDiagonalError'});
        summary = [summary; one]; %#ok<AGROW>

        fprintf(['H/h=%4.1f，Nmode=%2d：lambda=%9.3f，', ...
            'f=%8.3f Hz，干态 f1=%8.3f Hz\n'], ...
            HOverH(caseId), modeCount, lambdaCritical, ...
            flutterFrequencyHz, modalBasis.frequencyHz(1));
        previousLambda = lambdaCritical;
        previousFrequency = flutterFrequencyHz;
    end
end
warning(nearSingularState.state, "MATLAB:nearlySingularMatrix");

outputDir = fullfile(projectRoot, "results", ...
    "amirzadegan2019_pinho_vibration_modes");
if ~isfolder(outputDir)
    mkdir(outputDir);
end
writetable(summary, fullfile(outputDir, ...
    "vibration_mode_count_convergence.csv"));
plotComparison(outputDir, summary, HOverH, lambdaExperiment, ...
    lambdaPaperFirst, frequencyExperimentHz, frequencyPaperHz);
disp(summary);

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

function value = percentError(modelValue, referenceValue)
if isfinite(modelValue) && isfinite(referenceValue) ...
        && referenceValue ~= 0.0
    value = 100.0*(modelValue-referenceValue)/referenceValue;
else
    value = NaN;
end
end

function value = relativeChangePercent(current, previous)
if isfinite(current) && isfinite(previous) && previous ~= 0.0
    value = 100.0*(current-previous)/abs(previous);
else
    value = NaN;
end
end

function plotComparison(outputDir, summary, HOverH, ...
        lambdaExperiment, lambdaPaperFirst, ...
        frequencyExperimentHz, frequencyPaperHz)
figure("Color", "w", "Position", [100, 100, 1120, 460]);
tiledlayout(1, 2, "TileSpacing", "compact");

nexttile;
plot(HOverH, lambdaExperiment, "ro-", "LineWidth", 1.5, ...
    "DisplayName", "Anderson 实验"); hold on;
plot(HOverH, lambdaPaperFirst, "ks--", "LineWidth", 1.5, ...
    "DisplayName", "2019 论文计算");
plotModeCounts(summary, "lambdaCritical");
xlabel("H/h"); ylabel("\lambda_{cr}"); grid on;
title("振动模态颤振边界");
legend("Location", "best");

nexttile;
plot(HOverH, frequencyExperimentHz, "ro-", "LineWidth", 1.5, ...
    "DisplayName", "Anderson 实验"); hold on;
plot(HOverH, frequencyPaperHz, "ks--", "LineWidth", 1.5, ...
    "DisplayName", "2019 论文计算");
plotModeCounts(summary, "flutterFrequencyHz");
xlabel("H/h"); ylabel("颤振频率 (Hz)"); grid on;
title("振动模态颤振频率");
legend("Location", "best");

exportgraphics(gcf, fullfile(outputDir, ...
    "vibration_mode_count_comparison.png"), "Resolution", 200);
close(gcf);
end

function plotModeCounts(summary, variableName)
counts = unique(summary.vibrationModeCount, "stable");
colors = lines(numel(counts));
for countId = 1:numel(counts)
    rows = summary.vibrationModeCount == counts(countId);
    plot(summary.H_over_h(rows), summary.(variableName)(rows), ...
        "o-", "Color", colors(countId, :), "LineWidth", 1.0, ...
        "DisplayName", sprintf("Pinho 干态模态 N=%d", counts(countId)));
end
end
