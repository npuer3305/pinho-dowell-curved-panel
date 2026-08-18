%% Pinho enriched-Ritz nonlinear curved-panel response with switchable BCs
% Change only boundaryPreset to use a different edge set.  Edge order is
% [xi1=0, xi1=a, xi2=0, xi2=b]:
%   "SSSS" simply supported, "CCCC" clamped, "CFFF" cantilever.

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
        "Static equilibrium did not converge (relative residual %.3e).", ...
        continuation.static.residualNorm);
end
model = continuation.model;
equilibrium = continuation.static;
stability = pinhoFlutterLinearStability(model, equilibrium.q);

% Direct quadrature projection preserves the complete cubic
% Green-Lagrange force while removing high-frequency in-plane coordinates.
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
    "Name", "Pinho enriched-Ritz curved-panel response", "Color", "w");
axesHandle = axes(figureHandle);
plot(axesHandle, response.t * fMin, Wprobe, ...
    "Color", [0.00, 0.35, 0.85], "LineWidth", 1.3);
grid(axesHandle, "on");
box(axesHandle, "on");
xlabel(axesHandle, "t f_1");
ylabel(axesHandle, "W=w/h at (0.75a,0.50b)");
title(axesHandle, sprintf( ...
    "Pinho enriched Ritz: %s, H/h=%.2f, \\lambda=%.1f", ...
    boundaryPreset, HOverH, lambda));

fprintf("Pinho enriched-Ritz nonlinear curved-panel model\n");
fprintf("BC=%s, basis=%s, full dofs=%d, response modes=%d\n", ...
    boundaryPreset, model.basis.kind, model.ndof, reduced.ndof);
fprintf("H/h=%.6g, lambda=%.6g, static residual=%.3e\n", ...
    HOverH, lambda, equilibrium.residualNorm);
fprintf("static continuation steps=%d, rejected=%d\n", ...
    height(continuation.history)-1, continuation.rejectedSteps);
fprintf("f1=%.9g Hz, max Re(s)=%.9g 1/s, unstable=%d\n", ...
    fMin, stability.maxReal, stability.isUnstable);
fprintf("dominant state field=%s, enriched index=(%d,%d)\n", ...
    stability.dominantField, stability.dominantM, stability.dominantN);
fprintf("max |W_probe|=%.9g, final W_probe=%.9g\n", ...
    max(abs(Wprobe)), Wprobe(end));
