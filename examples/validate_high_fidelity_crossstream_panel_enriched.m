%% 根据展向FSI数据验证富集余弦Pinho模型
% 两种边界解释是分开的：
% defaultSliding : SSSS 仅限制正常面内位移；
% immovableEdges：每条边上的 u=v=0，与正弦基准匹配。
%
% 第一个收敛研究检查差异是否是由以下原因引起的
% 截断。  第二次扫描将两个富集变体与
% de Liu等人使用的Dominicis/Riso值。 （2026），图 4。

clear; close all; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));
outputDir = fullfile(projectRoot, "results", ...
    "high_fidelity_crossstream_enriched_validation");
if ~isfolder(outputDir)
    mkdir(outputDir);
end

boundaryKinds = ["defaultSliding"; "immovableEdges"];
orders = [4 3; 6 4; 8 5; 10 6];
referenceH = 1.25;
referenceLambdaAtH = 520.596;

search = searchOptions();
convergenceRows = table();
for boundaryId = 1:numel(boundaryKinds)
    boundaryKind = boundaryKinds(boundaryId);
    cfg = makeEnrichedCase( ...
        referenceH, orders(1, 1), orders(1, 2), boundaryKind);

    options.analysis = "undeformed";
    options.formulation = "threeField";
    options.search = search;
    options.quadratureNx = 28;
    options.quadratureNy = 22;
    options.relativeLambdaTolerance = 0.01;
    options.relativeFrequencyTolerance = 0.01;
    options.requiredConsecutive = 2;
    result = assessPinhoFlutterOrderConvergence(cfg, orders, options);

    one = result.table;
    one.boundaryKind = repmat(boundaryKind, height(one), 1);
    one.lambdaReference = repmat(referenceLambdaAtH, height(one), 1);
    one.errorPercent = 100*(one.lambda/referenceLambdaAtH-1);
    convergenceRows = [convergenceRows; one]; %#ok<AGROW>
    fprintf("\n%s收敛状态：%s\n", ...
        boundaryKind, result.status);
    disp(one(:, {'boundaryKind','mMax','nMax','lambda', ...
        'errorPercent','relativeLambdaChange','rawMassRcond', ...
        'scaledMassRcond','retainedRank','originalRank'}));
end
writetable(convergenceRows, fullfile(outputDir, ...
    "enriched_order_convergence.csv"));

HOverH = [0.0; 0.125; 1.25; 2.0; 3.0];
lambdaReference = [514.090; 514.724; 520.596; 545.240; 721.945];
sweepOrder = [8, 5];
sweepRows = table();
for boundaryId = 1:numel(boundaryKinds)
    boundaryKind = boundaryKinds(boundaryId);
    for i = 1:numel(HOverH)
        cfg = makeEnrichedCase( ...
            HOverH(i), sweepOrder(1), sweepOrder(2), boundaryKind);
        model = buildCurvedPanelModel(cfg);
        critical = findPinhoUndeformedCriticalLambda(model, search);

        lambdaModel = critical.lambda;
        errorPercent = 100*(lambdaModel/lambdaReference(i)-1);
        frequencyHz = critical.flutterCircularFrequency/(2*pi);
        rawMassRcond = critical.massConditioning.rawReciprocalCondition;
        scaledMassRcond = ...
            critical.massConditioning.scaledReciprocalCondition;
        retainedRank = critical.massConditioning.retainedRank;
        originalRank = critical.massConditioning.originalSize;
        dominantWM = critical.dominantWM;
        dominantWN = critical.dominantWN;
        mMax = sweepOrder(1);
        nMax = sweepOrder(2);

        row = table(HOverH(i), boundaryKind, mMax, nMax, ...
            lambdaReference(i), lambdaModel, errorPercent, ...
            frequencyHz, rawMassRcond, scaledMassRcond, ...
            retainedRank, originalRank, dominantWM, dominantWN, ...
            'VariableNames', {'HOverH','boundaryKind','mMax','nMax', ...
            'lambdaReference','lambdaModel','errorPercent', ...
            'frequencyHz','rawMassRcond','scaledMassRcond', ...
            'retainedRank','originalRank','dominantWM','dominantWN'});
        sweepRows = [sweepRows; row]; %#ok<AGROW>
        fprintf("%s H/h=%g: lambda_cr=%.6f，误差=%+.4f%%\n", ...
            boundaryKind, HOverH(i), lambdaModel, errorPercent);
    end
end
writetable(sweepRows, fullfile(outputDir, ...
    "enriched_crossstream_flutter_comparison.csv"));

% 正弦值是同伴已经验证的结果
% 示例。  读取它们可以避免重复单独的正弦求解。
sineFile = fullfile(projectRoot, "results", ...
    "high_fidelity_crossstream_validation", ...
    "critical_flutter_comparison.csv");
lambdaSine = nan(size(HOverH));
if isfile(sineFile)
    sineTable = readtable(sineFile);
    lambdaSine = sineTable.lambdaPinho;
end

fig = figure("Color", "w", "Visible", "off");
plot(HOverH, lambdaReference, "ko-", ...
    "LineWidth", 1.5, "MarkerFaceColor", "k"); hold on;
if all(isfinite(lambdaSine))
    plot(HOverH, lambdaSine, "bs--", ...
        "LineWidth", 1.3, "MarkerFaceColor", "b");
end
sliding = sweepRows.boundaryKind == "defaultSliding";
immovable = sweepRows.boundaryKind == "immovableEdges";
plot(sweepRows.HOverH(sliding), sweepRows.lambdaModel(sliding), ...
    "md-.", "LineWidth", 1.3, "MarkerFaceColor", "m");
plot(sweepRows.HOverH(immovable), sweepRows.lambdaModel(immovable), ...
    "g^:", "LineWidth", 1.5, "MarkerFaceColor", "g");
grid on; box on;
xlabel("H/h");
ylabel("\lambda_{cr}");
legendEntries = "参考值";
if all(isfinite(lambdaSine))
    legendEntries(end+1) = "Pinho 正弦基，面内不可移动";
end
legendEntries(end+1:end+2) = [ ...
    "富集基，默认滑移", ...
    "富集基，面内不可移动"];
legend(legendEntries, "Location", "northwest");
title("展向弯曲 SSSS 曲板：基函数与边界效应");
exportgraphics(fig, fullfile(outputDir, ...
    "enriched_crossstream_flutter_comparison.png"), ...
    "Resolution", 220);
close(fig);

disp(sweepRows(:, {'HOverH','boundaryKind','lambdaReference', ...
    'lambdaModel','errorPercent','rawMassRcond', ...
    'scaledMassRcond','retainedRank','originalRank'}));
fprintf("\n结果已写入：%s\n", outputDir);

function cfg = makeEnrichedCase(HOverH, mMax, nMax, boundaryKind)
cfg = pinhoFlutterPanelConfig("SSSS", HOverH, 100.0, mMax, nMax);
cfg.domain.a = 1.0;
cfg.domain.b = 1.0;
cfg.material.h = 0.01;
cfg.material.E = 69.0e9;
cfg.material.nu = 0.25;
cfg.material.rho = 2500.0;
cfg.material.ABD = [];

cfg.surface.kind = "parabolic";
cfg.surface.Hx = 0.0;
cfg.surface.Hy = -HOverH*cfg.material.h;
cfg.surface.Hxy = 0.0;

cfg.ritz.basis = "enrichedCosine";
if boundaryKind == "immovableEdges"
    allSupported = ["S", "S"];
    cfg.ritz.boundary.u.xi1 = allSupported;
    cfg.ritz.boundary.u.xi2 = allSupported;
    cfg.ritz.boundary.v.xi1 = allSupported;
    cfg.ritz.boundary.v.xi2 = allSupported;
elseif boundaryKind ~= "defaultSliding"
    error("未知的富集边界类型“%s”。", boundaryKind);
end

cfg.quad.nx = max(20, 2*mMax+4);
cfg.quad.ny = max(18, 2*nMax+4);
cfg.nonlinear.precomputeTensors = false;
cfg.nonlinear.kinematics = "marguerreVonKarman";

cfg.aero.Mach = 2.0;
cfg.aero.nondimDampingParameter = 0.01;
beta = sqrt(cfg.aero.Mach^2-1);
abd = makeABD(cfg.material);
cfg.aero.dynamicPressure = 100.0*abd.D(1, 1)*beta ...
    /(2*cfg.domain.a^3);
end

function options = searchOptions()
options.lambdaMin = 0.0;
options.lambdaMax = 1000.0;
options.scanStep = 10.0;
options.tolerance = 0.05;
options.maxBisections = 12;
options.stabilityTolerance = 1.0e-8;
options.relativeStabilityTolerance = 1.0e-8;
options.inplaneInertia = "retain";
end
