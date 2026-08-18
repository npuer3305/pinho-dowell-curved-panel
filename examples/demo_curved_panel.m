%% Pinho 富集 Ritz具有可切换BC的非线性曲板响应
% 仅更改boundaryPreset即可使用不同的边缘集。  边序为
% [xi1=0, xi1=a, xi2=0, xi2=b]:
% “SSSS”为简支式，“CCCC”为夹紧式，“CFFF”为悬臂式。

clear; close all; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

boundaryPreset = "SSSS";
HOverH = 3.0;
lambda = 800.0;
mMax = 6;
nMax = 4;
modeCount = 8;

cfg = pinhoFlutterPanelConfig( ...
    boundaryPreset, HOverH, lambda, mMax, nMax);
referenceModel = buildCurvedPanelModel(cfg);

continuationOptions.lambdaStep = 50.0;
continuationOptions.minimumLambdaStep = 0.1;
continuationOptions.maxIterations = 35;
continuationOptions.tolerance = 1.0e-8;
continuation = solvePinhoStaticAtLambda( ...
    referenceModel, lambda, continuationOptions);
if ~continuation.converged
    error("demo_curved_panel:static", ...
        "静态平衡未收敛（相对残差%.3e）。", ...
        continuation.static.residualNorm);
end
model = continuation.model;
equilibrium = continuation.static;
stability = pinhoFlutterLinearStability(model, equilibrium.q);

% 直接数值积分投影保留完整的三次方
% 去除高频面内坐标时的格林拉格朗日力。
reductionOptions.modeFamily = "transverse";
reduced = buildModalReducedModel( ...
    model, equilibrium.q, modeCount, reductionOptions);

probeXi1 = 0.75 * cfg.domain.a;
probeXi2 = 0.50 * cfg.domain.b;
probeValues = evalSineBasis(model.basis, probeXi1, probeXi2);
probeRow = zeros(1, model.ndof);
probeRow(model.dofs.w) = probeValues.w.phi;
modalProbe = probeRow * reduced.Phi;
[~, excitedMode] = max(abs(modalProbe));

x0 = zeros(reduced.ndof, 1);
targetPerturbation = 0.02 * cfg.material.h;
x0(excitedMode) = targetPerturbation / modalProbe(excitedMode);

fMin = max(min(reduced.naturalFrequencyHz), eps);
fMax = max(reduced.naturalFrequencyHz);
stepsPerHighestPeriod = 80;
nSteps = ceil(40.0 * fMax / fMin * stepsPerHighestPeriod);
nSteps = min(max(nSteps, 4000), 30000);
tEnd = 40.0 / fMin;
dt = tEnd / nSteps;
response = simulateModalResponse(reduced, [0.0, tEnd], x0, dt);

displacement = evaluateDisplacementAt( ...
    model, probeXi1, probeXi2, response.q.');
Wprobe = displacement(3, :) / cfg.material.h;

figureHandle = figure( ...
    "Name", "Pinho 富集 Ritz曲板响应", "Color", "w");
axesHandle = axes(figureHandle);
plot(axesHandle, response.t * fMin, Wprobe, ...
    "Color", [0.00, 0.35, 0.85], "LineWidth", 1.3);
grid(axesHandle, "on");
box(axesHandle, "on");
xlabel(axesHandle, "t f_1");
ylabel(axesHandle, "W=w/h at (0.75a,0.50b)");
title(axesHandle, sprintf( ...
    "Pinho 富集 Ritz：%s，H/h=%.2f，\\lambda=%.1f", ...
    boundaryPreset, HOverH, lambda));

fprintf("Pinho 富集 Ritz 非线性曲板模型\n");
fprintf("BC=%s，基函数=%s，全自由度=%d，响应模态=%d\n", ...
    boundaryPreset, model.basis.kind, model.ndof, reduced.ndof);
fprintf("H/h=%.6g，lambda=%.6g，静态残差=%.3e\n", ...
    HOverH, lambda, equilibrium.residualNorm);
fprintf("静态续接步骤=%d，拒绝=%d\n", ...
    height(continuation.history)-1, continuation.rejectedSteps);
fprintf("f1=%.9g Hz，最大Re(s)=%.9g 1/s，不稳定=%d\n", ...
    fMin, stability.maxReal, stability.isUnstable);
fprintf("主导态场=%s，富集指数=(%d,%d)\n", ...
    stability.dominantField, stability.dominantM, stability.dominantN);
fprintf("最大|W_probe|=%.9g，最终W_probe=%.9g\n", ...
    max(abs(Wprobe)), Wprobe(end));
