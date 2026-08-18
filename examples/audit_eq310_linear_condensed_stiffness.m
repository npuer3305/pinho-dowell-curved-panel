%% Audit Dowell Eq. (3.10) linear closure against Pinho static condensation
% This script performs three independent checks for the cross-stream
% parabolic SSSS panel:
%   1) the linear terms of Eq. (3.10a,b) are evaluated from their closed
%      form and compared with the coefficients stored by the Dowell code;
%   2) the complete Dowell transverse tangent is decomposed into bending,
%      curvature-Airy-particular and mean-membrane-closure contributions;
%   3) the result is compared entry by entry with
%
%          Kww_cond = Kww - Kwi*(Kii\Kiw)
%
%      from the dimensional Pinho shell model, after conversion to the
%      nondimensional Dowell modal-force normalization.
%
% The "sine" Pinho basis sets u=v=0 on all four edges.  The "navier"
% basis restrains only the in-plane displacement normal to each edge and
% permits tangential sliding.  Neither condition is identical to Dowell's
% average in-plane constraints in Eq. (3.7); both are reported so that
% this modelling difference is visible rather than hidden.

clear; close all; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));
outputDir = fullfile(projectRoot, "results", ...
    "eq310_linear_condensed_stiffness_audit");
if ~isfolder(outputDir)
    mkdir(outputDir);
end

carrier = referenceCarrier();
HOverHList = [0.0; 0.125; 1.25; 2.0; 3.0];
mMaxList = [6; 7; 7; 7; 7];
nMaxList = [1; 1; 3; 3; 5];
basisKinds = ["sine", "navier"];

summary = table();
eq310Audit = table();
detailH = 1.25;

for caseId = 1:numel(HOverHList)
    HOverH = HOverHList(caseId);
    mMax = mMaxList(caseId);
    nMax = nMaxList(caseId);

    dowell = buildDowellCase(carrier, HOverH, mMax, 1:nMax);
    decomposition = decomposeDowellStiffness(dowell);
    [rxClosed, ryClosed] = eq310LinearClosedForm(dowell.cfg, ...
        dowell.modeM, dowell.modeQ);

    rxCode = dowell.coefficient.membrane.rxLinear;
    ryCode = dowell.coefficient.membrane.ryLinear;
    rxAbsoluteError = rxCode-rxClosed;
    ryAbsoluteError = ryCode-ryClosed;
    HColumn = repmat(HOverH, dowell.modeCount, 1);
    oneEq310 = table(HColumn, dowell.modeM, dowell.modeQ, ...
        rxClosed, rxCode, rxAbsoluteError, ...
        ryClosed, ryCode, ryAbsoluteError, ...
        'VariableNames', {'H_over_h','m','q', ...
        'RxLinearClosedForm','RxLinearCode','RxAbsoluteError', ...
        'RyLinearClosedForm','RyLinearCode','RyAbsoluteError'});
    eq310Audit = [eq310Audit; oneEq310]; %#ok<AGROW>

    for basisId = 1:numel(basisKinds)
        basisKind = basisKinds(basisId);
        pinho = buildPinhoCase(carrier, HOverH, mMax, nMax, basisKind);
        pinhoFlat = buildPinhoCase(carrier, 0.0, mMax, nMax, basisKind);
        pinhoCondensed = staticallyCondense(pinho);
        pinhoFlatCondensed = staticallyCondense(pinhoFlat);

        scale = 4.0*carrier.domain.a^3 ...
            /(carrier.domain.b*pinho.abd.D(1, 1));
        Kpinho = scale*pinhoCondensed.K;
        KpinhoFlat = scale*pinhoFlatCondensed.K;
        KpinhoCurvatureIncrement = Kpinho-KpinhoFlat;
        KpinhoRawW = scale*pinhoCondensed.Kww;
        KpinhoSchurReduction = scale*pinhoCondensed.schurReduction;

        assert(isequal(pinho.basis.m(:), dowell.modeM(:)));
        assert(isequal(pinho.basis.n(:), dowell.modeQ(:)));

        comparison = matrixMetrics(decomposition.K, Kpinho);
        flatComparison = matrixMetrics(decomposition.Kbending, KpinhoFlat);
        curvatureComparison = matrixMetrics( ...
            decomposition.Kparticular+decomposition.Kmean, ...
            KpinhoCurvatureIncrement);
        schurContributionComparison = matrixMetrics( ...
            decomposition.Kmean, -KpinhoSchurReduction);
        lowModeIds = find(dowell.modeQ == 1 & dowell.modeM <= 3);
        lowModeComparison = matrixMetrics( ...
            decomposition.K(lowModeIds, lowModeIds), ...
            Kpinho(lowModeIds, lowModeIds));

        row = table(HOverH, mMax, nMax, basisKind, ...
            comparison.relativeFrobeniusError, ...
            comparison.diagonalRelativeError, ...
            comparison.offDiagonalRelativeError, ...
            comparison.referenceOffDiagonalFraction, ...
            decomposition.symmetryError, ...
            pinhoCondensed.symmetryError, ...
            flatComparison.relativeFrobeniusError, ...
            curvatureComparison.relativeFrobeniusError, ...
            schurContributionComparison.relativeFrobeniusError, ...
            lowModeComparison.relativeFrobeniusError, ...
            norm(decomposition.Kparticular, "fro") ...
                /max(norm(decomposition.K, "fro"), realmin), ...
            norm(decomposition.Kmean, "fro") ...
                /max(norm(decomposition.K, "fro"), realmin), ...
            norm(KpinhoCurvatureIncrement, "fro") ...
                /max(norm(Kpinho, "fro"), realmin), ...
            pinhoCondensed.inplaneCondition, ...
            max(abs(rxAbsoluteError)), max(abs(ryAbsoluteError)), ...
            'VariableNames', {'H_over_h','mMax','nMax','PinhoBasis', ...
            'relativeFrobeniusError','diagonalRelativeError', ...
            'offDiagonalRelativeError','PinhoOffDiagonalFraction', ...
            'DowellSymmetryError','PinhoSymmetryError', ...
            'flatNormalizationError', ...
            'curvatureIncrementRelativeError', ...
            'meanVsSchurContributionRelativeError', ...
            'lowModeQ1M1to3RelativeError', ...
            'DowellParticularFraction','DowellMeanClosureFraction', ...
            'PinhoCurvatureIncrementFraction','KiiCondition', ...
            'maxRxClosedFormError','maxRyClosedFormError'});
        summary = [summary; row]; %#ok<AGROW>

        if abs(HOverH-detailH) < 10*eps
            tag = sprintf("H1p25_q1to%d_%s", nMax, basisKind);
            writeDetailedComparison(outputDir, tag, dowell, ...
                decomposition, Kpinho, KpinhoFlat, ...
                KpinhoRawW, KpinhoSchurReduction);
            writeMatrixFigures(outputDir, tag, dowell, ...
                decomposition.K, Kpinho);
        end
    end
end

% Repeat H/h=1.25 with the single-q restriction used in Dowell's original
% Eq. (3.9).  This separates the original single-q formulation from the
% later multi-q code extension.
HOverH = detailH;
mMax = 7;
dowellSingleQ = buildDowellCase(carrier, HOverH, mMax, 1);
decompositionSingleQ = decomposeDowellStiffness(dowellSingleQ);
for basisId = 1:numel(basisKinds)
    basisKind = basisKinds(basisId);
    pinhoSingleQ = buildPinhoCase(carrier, HOverH, mMax, 1, basisKind);
    pinhoSingleQCondensed = staticallyCondense(pinhoSingleQ);
    scale = 4.0*carrier.domain.a^3 ...
        /(carrier.domain.b*pinhoSingleQ.abd.D(1, 1));
    KpinhoSingleQ = scale*pinhoSingleQCondensed.K;
    KpinhoSingleQFlat = scale*staticallyCondense( ...
        buildPinhoCase(carrier, 0.0, mMax, 1, basisKind)).K;
    tag = sprintf("H1p25_singleq_%s", basisKind);
    writeDetailedComparison(outputDir, tag, dowellSingleQ, ...
        decompositionSingleQ, KpinhoSingleQ, KpinhoSingleQFlat, ...
        scale*pinhoSingleQCondensed.Kww, ...
        scale*pinhoSingleQCondensed.schurReduction);
    writeMatrixFigures(outputDir, tag, dowellSingleQ, ...
        decompositionSingleQ.K, KpinhoSingleQ);
end

% Pinho requires an in-plane trial space rich enough to relax a selected
% transverse mode.  Since the present implementation uses the same
% (mMax,nMax) carrier for u, v and w, compare the Dowell q=1 block with
% the q=1 principal block of increasingly rich Pinho carriers.
nEnrichment = [1; 3; 5; 7];
enrichmentConvergence = table();
for basisId = 1:numel(basisKinds)
    basisKind = basisKinds(basisId);
    for nId = 1:numel(nEnrichment)
        nCarrier = nEnrichment(nId);
        pinhoRich = buildPinhoCase( ...
            carrier, detailH, mMax, nCarrier, basisKind);
        richCondensed = staticallyCondense(pinhoRich);
        scale = 4.0*carrier.domain.a^3 ...
            /(carrier.domain.b*pinhoRich.abd.D(1, 1));
        KpinhoRich = scale*richCondensed.K;
        q1Ids = find(pinhoRich.basis.n == 1);
        KpinhoQ1Block = KpinhoRich(q1Ids, q1Ids);
        comparison = matrixMetrics( ...
            decompositionSingleQ.K, KpinhoQ1Block);
        firstModeRelativeDifferencePercent = 100.0 ...
            *(decompositionSingleQ.K(1, 1)/KpinhoQ1Block(1, 1)-1.0);
        row = table(basisKind, nCarrier, ...
            comparison.relativeFrobeniusError, ...
            comparison.diagonalRelativeError, ...
            comparison.offDiagonalRelativeError, ...
            firstModeRelativeDifferencePercent, ...
            richCondensed.inplaneCondition, ...
            'VariableNames', {'PinhoBasis','PinhoCarrierNMax', ...
            'q1BlockRelativeFrobeniusError', ...
            'q1BlockDiagonalRelativeError', ...
            'q1BlockOffDiagonalRelativeError', ...
            'firstModeRelativeDifferencePercent','KiiCondition'});
        enrichmentConvergence = [ ...
            enrichmentConvergence; row]; %#ok<AGROW>
    end
end

writetable(eq310Audit, fullfile(outputDir, ...
    "eq310_linear_closed_form_code_audit.csv"));
writetable(summary, fullfile(outputDir, ...
    "matrix_summary_by_curvature.csv"));
writetable(enrichmentConvergence, fullfile(outputDir, ...
    "pinho_inplane_spanwise_enrichment_convergence.csv"));
save(fullfile(outputDir, "audit_workspace.mat"), ...
    "summary", "eq310Audit", "enrichmentConvergence", "carrier");

fprintf("\nEq. (3.10) linear closed-form audit:\n");
fprintf("  max |Rx(code)-Rx(closed)| = %.3e\n", ...
    max(abs(eq310Audit.RxAbsoluteError)));
fprintf("  max |Ry(code)-Ry(closed)| = %.3e\n", ...
    max(abs(eq310Audit.RyAbsoluteError)));
fprintf("\nDowell versus statically condensed Pinho Kww:\n");
disp(summary);
fprintf("\nPinho spanwise carrier enrichment, q=1 stiffness block:\n");
disp(enrichmentConvergence);
fprintf("Results written to %s\n", outputDir);

function carrier = referenceCarrier()
carrier.domain.a = 1.0;
carrier.domain.b = 1.0;
carrier.material.h = 0.01;
carrier.material.E = 69.0e9;
carrier.material.nu = 0.25;
carrier.material.rho = 2500.0;
carrier.material.ABD = [];
end

function model = buildDowellCase(carrier, HOverH, mMax, qModes)
cfg = defaultPinhoDowellConfig();
cfg.nu = carrier.material.nu;
cfg.streamwiseModes = mMax;
cfg.spanwiseModes = qModes;
cfg.aspectAB = carrier.domain.a/carrier.domain.b;
cfg.gammaX = 0.0;
cfg.gammaY = 8.0*HOverH;
cfg.lambda = 0.0;
cfg.muOverM = 0.0;
cfg.inplaneCondition = "restrained";
cfg.staticPressure = 0.0;
cfg.structuralDamping = 0.0;
if numel(qModes) == 1
    cfg.acceptanceArithmetic = "response";
else
    cfg.acceptanceArithmetic = "critical";
end
model = buildPinhoDowellRitzModel(cfg);
end

function model = buildPinhoCase( ...
        carrier, HOverH, mMax, nMax, basisKind)
cfg = pinhoFlutterPanelConfig("SSSS", HOverH, 0.0, mMax, nMax);
cfg.domain = carrier.domain;
cfg.material = carrier.material;
cfg.surface.kind = "parabolic";
cfg.surface.Hx = 0.0;
cfg.surface.Hy = -HOverH*cfg.material.h;
cfg.surface.Hxy = 0.0;
cfg.ritz.basis = basisKind;
cfg.quad.nx = max(18, 2*mMax+6);
cfg.quad.ny = max(18, 2*nMax+6);
cfg.nonlinear.precomputeTensors = false;
cfg.nonlinear.kinematics = "marguerreVonKarman";
cfg.aero.enabled = false;
cfg.loads.pressure = 0.0;
cfg.loads.thermalResultants = [0.0; 0.0; 0.0];
cfg.structural.zeta = 0.0;
model = buildCurvedPanelModel(cfg);
end

function result = staticallyCondense(model)
inplane = [model.dofs.u(:); model.dofs.v(:)];
transverse = model.dofs.w(:);
Kii = model.Ks(inplane, inplane);
Kiw = model.Ks(inplane, transverse);
Kwi = model.Ks(transverse, inplane);
Kww = model.Ks(transverse, transverse);
singularValues = svd(Kii);
if singularValues(end) <= 1.0e-12*singularValues(1)
    error("audit_eq310:singularKii", ...
        "Pinho in-plane tangent is numerically singular.");
end
schurReduction = Kwi*(Kii\Kiw);
K = Kww-schurReduction;
result.K = 0.5*(K+K.');
result.Kunsymmetrized = K;
result.Kww = Kww;
result.schurReduction = schurReduction;
result.inplaneCondition = singularValues(1)/singularValues(end);
result.symmetryError = norm(K-K.', "fro")/max(norm(K, "fro"), realmin);
end

function decomposition = decomposeDowellStiffness(model)
zero = zeros(model.modeCount, 1);
J = pinhoDowellRitzJacobian(model, zero, 0.0);
alphaQ = model.cfg.aspectAB*model.modeQ;
Kbending = diag(pi^4*(model.modeM.^2+alphaQ.^2).^2);
Kparticular = -model.coefficient.linearCurvature;
K = -J;
Kmean = K-Kbending-Kparticular;
decomposition.K = K;
decomposition.Kbending = Kbending;
decomposition.Kparticular = Kparticular;
decomposition.Kmean = Kmean;
decomposition.symmetryError = norm(K-K.', "fro") ...
    /max(norm(K, "fro"), realmin);
end

function [rxLinear, ryLinear] = eq310LinearClosedForm(cfg, m, q)
alphaQ = cfg.aspectAB*q;
sm = (1.0-(-1.0).^m)./(m*pi);
sq = (1.0-(-1.0).^q)./(q*pi);
denominator = (m.^2+alphaQ.^2).^2;
curvatureMix = (cfg.gammaX*alphaQ.^2 ...
    + cfg.gammaY*m.^2)./denominator;

rxLinear = 12.0*(cfg.gammaX+cfg.nu*cfg.gammaY).*sm.*sq ...
    - 12.0*(1.0-cfg.nu^2).*sm.*sq.*alphaQ.^2 ...
    .*curvatureMix;
ryLinear = 12.0*(cfg.gammaY+cfg.nu*cfg.gammaX).*sm.*sq ...
    - 12.0*(1.0-cfg.nu^2).*sm.*sq.*m.^2 ...
    .*curvatureMix;
end

function metrics = matrixMetrics(candidate, reference)
candidateDiagonal = diag(diag(candidate));
referenceDiagonal = diag(diag(reference));
candidateOffDiagonal = candidate-candidateDiagonal;
referenceOffDiagonal = reference-referenceDiagonal;
metrics.relativeFrobeniusError = norm(candidate-reference, "fro") ...
    /max(norm(reference, "fro"), realmin);
metrics.diagonalRelativeError = ...
    norm(candidateDiagonal-referenceDiagonal, "fro") ...
    /max(norm(referenceDiagonal, "fro"), realmin);
metrics.offDiagonalRelativeError = ...
    norm(candidateOffDiagonal-referenceOffDiagonal, "fro") ...
    /max(norm(referenceOffDiagonal, "fro"), realmin);
metrics.referenceOffDiagonalFraction = norm(referenceOffDiagonal, "fro") ...
    /max(norm(reference, "fro"), realmin);
end

function writeDetailedComparison(outputDir, tag, model, decomposition, ...
        Kpinho, KpinhoFlat, KpinhoRawW, KpinhoSchurReduction)
n = model.modeCount;
KpinhoSchurContribution = -KpinhoSchurReduction;
diagonal = table(model.modeM, model.modeQ, ...
    diag(decomposition.Kbending), ...
    diag(decomposition.Kparticular), diag(decomposition.Kmean), ...
    diag(decomposition.K), diag(KpinhoFlat), diag(KpinhoRawW), ...
    diag(KpinhoSchurReduction), diag(KpinhoSchurContribution), ...
    diag(Kpinho), ...
    diag(decomposition.K)-diag(Kpinho), ...
    100.0*(diag(decomposition.K)./diag(Kpinho)-1.0), ...
    'VariableNames', {'m','q','DowellBending', ...
    'DowellAiryParticular','DowellMeanClosure','DowellTotal', ...
    'PinhoFlat','PinhoRawW','PinhoSchurReduction', ...
    'PinhoSchurContribution','PinhoCondensed', ...
    'absoluteDifference','relativeDifferencePercent'});
writetable(diagonal, fullfile(outputDir, ...
    "mode_diagonal_comparison_"+tag+".csv"));

[target, source] = ndgrid(1:n, 1:n);
target = target(:);
source = source(:);
linear = sub2ind([n, n], target, source);
targetM = model.modeM(target);
targetQ = model.modeQ(target);
sourceM = model.modeM(source);
sourceQ = model.modeQ(source);
matrixEntries = table(targetM, targetQ, sourceM, sourceQ, ...
    decomposition.Kbending(linear), ...
    decomposition.Kparticular(linear), ...
    decomposition.Kmean(linear), decomposition.K(linear), ...
    KpinhoFlat(linear), KpinhoRawW(linear), ...
    KpinhoSchurReduction(linear), KpinhoSchurContribution(linear), ...
    Kpinho(linear), ...
    decomposition.K(linear)-Kpinho(linear), ...
    'VariableNames', {'targetM','targetQ','sourceM','sourceQ', ...
    'DowellBending','DowellAiryParticular','DowellMeanClosure', ...
    'DowellTotal','PinhoFlat','PinhoRawW','PinhoSchurReduction', ...
    'PinhoSchurContribution','PinhoCondensed','difference'});
writetable(matrixEntries, fullfile(outputDir, ...
    "matrix_entry_comparison_"+tag+".csv"));
end

function writeMatrixFigures(outputDir, tag, model, Kdowell, Kpinho)
labels = compose("(%d,%d)", model.modeM, model.modeQ);
normalization = max(abs(Kpinho), [], "all");
if normalization == 0.0
    normalization = 1.0;
end
matrices = {Kdowell/normalization, Kpinho/normalization, ...
    (Kdowell-Kpinho)/normalization};
titles = ["Dowell / max|K_P|", "Pinho condensed / max|K_P|", ...
    "(Dowell-Pinho) / max|K_P|"];
fig = figure("Color", "w", "Visible", "off", ...
    "Position", [100, 100, 1400, 420]);
layout = tiledlayout(fig, 1, 3, "Padding", "compact");
for k = 1:3
    ax = nexttile(layout);
    imagesc(ax, matrices{k});
    axis(ax, "image");
    colorbar(ax);
    title(ax, titles(k));
    if numel(labels) <= 12
        xticks(ax, 1:numel(labels));
        yticks(ax, 1:numel(labels));
        xticklabels(ax, labels);
        yticklabels(ax, labels);
        xtickangle(ax, 90);
    end
end
title(layout, "Modewise transverse stiffness, "+tag, ...
    "Interpreter", "none");
exportgraphics(fig, fullfile(outputDir, ...
    "matrix_heatmap_"+tag+".png"), "Resolution", 220);
close(fig);
end
