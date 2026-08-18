%% Validate the enriched-cosine Pinho model against cross-stream FSI data
% Two boundary interpretations are kept separate:
%   defaultSliding  : SSSS restrains normal in-plane displacement only;
%   immovableEdges  : u=v=0 on every edge, matching the sine benchmark.
%
% The first convergence study checks whether a discrepancy is caused by
% truncation.  The second sweep compares both enriched variants with the
% de Dominicis/Riso values used by Liu et al. (2026), Fig. 4.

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
    fprintf("\n%s convergence status: %s\n", ...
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
        fprintf("%s H/h=%g: lambda_cr=%.6f, error=%+.4f%%\n", ...
            boundaryKind, HOverH(i), lambdaModel, errorPercent);
    end
end
writetable(sweepRows, fullfile(outputDir, ...
    "enriched_crossstream_flutter_comparison.csv"));

% The sine values are the already validated results from the companion
% example.  Reading them avoids repeating a separate sine solve.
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
legendEntries = "reference";
if all(isfinite(lambdaSine))
    legendEntries(end+1) = "Pinho sine, immovable";
end
legendEntries(end+1:end+2) = [ ...
    "enriched, default sliding", ...
    "enriched, immovable"];
legend(legendEntries, "Location", "northwest");
title("Cross-stream curved SSSS panel: basis and boundary effects");
exportgraphics(fig, fullfile(outputDir, ...
    "enriched_crossstream_flutter_comparison.png"), ...
    "Resolution", 220);
close(fig);

disp(sweepRows(:, {'HOverH','boundaryKind','lambdaReference', ...
    'lambdaModel','errorPercent','rawMassRcond', ...
    'scaledMassRcond','retainedRank','originalRank'}));
fprintf("\nResults written to %s\n", outputDir);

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
    error("Unknown enriched boundary kind '%s'.", boundaryKind);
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
