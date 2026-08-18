%% Nonlinear LCO check for the enriched-cosine Pinho basis
% The test keeps basis order, reduction order, time step and aerodynamic
% model fixed.  Only the in-plane interpretation of SSSS is changed.

clear; close all; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));
outputDir = fullfile(projectRoot, "results", ...
    "high_fidelity_crossstream_enriched_validation");
if ~isfolder(outputDir)
    mkdir(outputDir);
end

lambdaAscending = [550; 600; 700];
amplitudeFsi = [0.34; 0.56; 0.83];
boundaryKinds = ["defaultSliding"; "immovableEdges"];
rows = table();
for boundaryId = 1:numel(boundaryKinds)
    boundaryKind = boundaryKinds(boundaryId);
    amplitudeModel = runSweep(boundaryKind, lambdaAscending);
    difference = amplitudeModel-amplitudeFsi;
    differencePercent = 100*difference./amplitudeFsi;
    boundary = repmat(boundaryKind, numel(lambdaAscending), 1);
    one = table(lambdaAscending, boundary, amplitudeFsi, ...
        amplitudeModel, difference, differencePercent);
    rows = [rows; one]; %#ok<AGROW>
end
writetable(rows, fullfile(outputDir, ...
    "enriched_lco_amplitude_comparison.csv"));

fig = figure("Color", "w", "Visible", "off");
plot(lambdaAscending, amplitudeFsi, "ks-", ...
    "LineWidth", 1.5, "MarkerFaceColor", "k"); hold on;
sliding = rows.boundary == "defaultSliding";
immovable = rows.boundary == "immovableEdges";
plot(rows.lambdaAscending(sliding), rows.amplitudeModel(sliding), ...
    "md--", "LineWidth", 1.4, "MarkerFaceColor", "m");
plot(rows.lambdaAscending(immovable), rows.amplitudeModel(immovable), ...
    "g^:", "LineWidth", 1.5, "MarkerFaceColor", "g");
grid on; box on;
xlabel("\lambda");
ylabel("LCO amplitude, w/h");
legend("Liu 2026 FSI (digitized)", ...
    "enriched, default sliding", "enriched, immovable", ...
    "Location", "northwest");
title("H/h=1.25 enriched-basis nonlinear response");
exportgraphics(fig, fullfile(outputDir, ...
    "enriched_lco_amplitude_comparison.png"), "Resolution", 220);
close(fig);

disp(rows);
fprintf("\nResults written to %s\n", outputDir);

function amplitude = runSweep(boundaryKind, lambdaAscending)
cfg = makeCase(boundaryKind);
referenceModel = buildCurvedPanelModel(cfg);
baseModel = scalePinhoAerodynamics(referenceModel, 100.0);
q0 = zeros(baseModel.ndof, 1);
reducedBase = buildModalReducedModel( ...
    baseModel, q0, 12, struct("modeFamily", "transverse"));

% Excite the two lowest reduced transverse modes.  This is more robust
% than assigning an enriched-basis index, whose numbering is not a
% physical sine-wave number.
probe = evalSineBasis(baseModel.basis, ...
    0.75*cfg.domain.a, 0.5*cfg.domain.b);
x = zeros(reducedBase.ndof, 1);
firstProbe = probe.w.phi(:).' ...
    * reducedBase.Phi(baseModel.dofs.w, 1);
secondProbe = probe.w.phi(:).' ...
    * reducedBase.Phi(baseModel.dofs.w, 2);
x(1) = 0.01*cfg.material.h/firstProbe;
if abs(secondProbe) > 1.0e-10*abs(firstProbe)
    x(2) = 0.003*cfg.material.h/secondProbe;
end
xd = zeros(reducedBase.ndof, 1);

descending = sort(lambdaAscending, "descend");
amplitudeDescending = nan(size(descending));
for i = 1:numel(descending)
    lambda = descending(i);
    model = scalePinhoAerodynamics(referenceModel, lambda);
    reduced = reducedBase;
    reduced.source = model;
    reduced.K = reduced.Phi.' ...
        *(internalTangent(model, q0)+model.Ka)*reduced.Phi;
    reduced.C = reduced.Phi.'*(model.Cs+model.Ca)*reduced.Phi;
    reduced.r0 = reduced.Phi.' ...
        *(internalForce(model, q0)-model.Fstatic);

    response = simulateModalResponse( ...
        reduced, [0.0, 0.6], [x; xd], 2.0e-5);
    wProbe = response.q(:, model.dofs.w)*probe.w.phi(:);
    tail = response.t >= 0.4;
    amplitudeDescending(i) = 0.5 ...
        *(max(wProbe(tail))-min(wProbe(tail))) ...
        /cfg.material.h;
    x = response.x(end, :).';
    xd = response.xd(end, :).';
    fprintf("%s lambda=%g: amplitude w/h=%.6f\n", ...
        boundaryKind, lambda, amplitudeDescending(i));
end

[~, location] = ismember(lambdaAscending, descending);
amplitude = amplitudeDescending(location);
end

function cfg = makeCase(boundaryKind)
cfg = pinhoFlutterPanelConfig("SSSS", 1.25, 100.0, 8, 5);
cfg.domain.a = 1.0;
cfg.domain.b = 1.0;
cfg.material.h = 0.01;
cfg.material.E = 69.0e9;
cfg.material.nu = 0.25;
cfg.material.rho = 2500.0;
cfg.material.ABD = [];
cfg.surface.kind = "parabolic";
cfg.surface.Hx = 0.0;
cfg.surface.Hy = -1.25*cfg.material.h;
cfg.surface.Hxy = 0.0;
cfg.ritz.basis = "enrichedCosine";
if boundaryKind == "immovableEdges"
    allSupported = ["S", "S"];
    cfg.ritz.boundary.u.xi1 = allSupported;
    cfg.ritz.boundary.u.xi2 = allSupported;
    cfg.ritz.boundary.v.xi1 = allSupported;
    cfg.ritz.boundary.v.xi2 = allSupported;
end
cfg.quad.nx = 24;
cfg.quad.ny = 20;
cfg.nonlinear.precomputeTensors = false;
cfg.nonlinear.kinematics = "marguerreVonKarman";
cfg.aero.Mach = 2.0;
cfg.aero.nondimDampingParameter = 0.01;
abd = makeABD(cfg.material);
cfg.aero.dynamicPressure = 100.0*abd.D(1, 1)*sqrt(3) ...
    /(2*cfg.domain.a^3);
end
