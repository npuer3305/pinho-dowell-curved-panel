%% Pinho dry-frequency check against Anderson's curved-panel bench tests
% Source: Anderson (1963), Table III.  The experimental sketches identify
% nodal patterns, but a direct MAC comparison is impossible because no
% measured mode-shape ordinates are published.  This script therefore
% compares the frequencies in ascending order and labels that limitation
% explicitly in the output.

clear; close all; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

HOverH = [0.0; 7.9; 14.6; 22.5];
thicknessIn = [0.0082; 0.0076; 0.0082; 0.0077];
radiusIn = [Inf; 160.75; 86.60; 56.34];
measured = { ...
    [37.0, 45.3, 59.2, 88.6], ...
    [49.2, 76.8, 86.2, 88.4, 116, 121, 127, 130, 155], ...
    [85, 96, 136, 148, 152, 157, 196, 202, 210], ...
    [113, 115, 172, 182, 208, 209, 232, 240, 257]};
geometryNames = ["paper-parabolic"; "experiment-circular"];

comparison = table();
for geometryId = 1:numel(geometryNames)
    for caseId = 1:numel(HOverH)
        cfg = dryConfig(HOverH(caseId), thicknessIn(caseId), ...
            radiusIn(caseId), geometryNames(geometryId));
        model = buildCurvedPanelModel(cfg);
        model = scalePinhoAerodynamics(model, 0.0);

        options.inplaneInertia = "neglect";
        [~, ~, ~, reduction] = linearStateMatrixAt( ...
            model, zeros(model.ndof, 1), options);
        values = eig(reduction.K, reduction.M, "vector");
        values = real(values(isfinite(values) ...
            & real(values) > 0.0 ...
            & abs(imag(values)) <= 1.0e-8 ...
            * max(1.0, abs(real(values)))));
        pinhoHz = sqrt(sort(values))/(2.0*pi);

        measuredHz = measured{caseId}(:);
        count = min(numel(measuredHz), numel(pinhoHz));
        modeOrder = (1:count).';
        measuredHz = measuredHz(1:count);
        pinhoHz = pinhoHz(1:count);
        errorPercent = 100.0*(pinhoHz-measuredHz)./measuredHz;
        geometry = repmat(geometryNames(geometryId), count, 1);
        HColumn = repmat(HOverH(caseId), count, 1);
        matchMethod = repmat( ...
            "ascending-frequency only; published mode ordinates unavailable", ...
            count, 1);
        one = table(geometry, HColumn, modeOrder, measuredHz, ...
            pinhoHz, errorPercent, matchMethod, ...
            'VariableNames', {'geometry','H_over_h','modeOrder', ...
            'AndersonBenchHz','PinhoDryHz','errorPercent', ...
            'matchMethod'});
        comparison = [comparison; one]; %#ok<AGROW>

        fprintf("%-19s H/h=%4.1f: first four dry frequencies [Hz]\n", ...
            geometryNames(geometryId), HOverH(caseId));
        disp([measuredHz(1:min(4,count)), pinhoHz(1:min(4,count))]);
    end
end

outputDir = fullfile(projectRoot, "results", ...
    "amirzadegan2019_pinho_validation");
if ~isfolder(outputDir)
    mkdir(outputDir);
end
writetable(comparison, fullfile(outputDir, ...
    "anderson1963_dry_frequency_comparison.csv"));

function cfg = dryConfig(HOverH, thicknessIn, radiusIn, geometryName)
inch = 0.0254;
cfg = pinhoFlutterPanelConfig("CCCC", HOverH, 100.0, 6, 3);
cfg.domain.a = 9.0*inch;
cfg.domain.b = cfg.domain.a;
cfg.material.h = thicknessIn*inch;
cfg.material.E = 103.4e9;
cfg.material.nu = 0.33;
cfg.material.rho = 8530.0;
cfg.material.ABD = [];
cfg.aero.Mach = 2.81;
cfg.aero.nondimDampingParameter = 0.1;
abd = makeABD(cfg.material);
beta = sqrt(cfg.aero.Mach^2-1.0);
cfg.aero.dynamicPressure = 100.0*abd.D(1, 1)*beta ...
    /(2.0*cfg.domain.a^3);
cfg.loads.pressure = 0.0;
cfg.structural.zeta = 0.0;

if HOverH == 0.0
    cfg.surface.kind = "flat";
elseif geometryName == "paper-parabolic"
    cfg.surface.kind = "parabolic";
    cfg.surface.Hx = -HOverH*cfg.material.h;
    cfg.surface.Hy = 0.0;
    cfg.surface.Hxy = 0.0;
else
    cfg.surface.kind = "cylindrical";
    cfg.surface.axis = "xi1";
    % A negative radius gives the same signed curvature as the
    % centre-zero parabolic carrier used for the paper's positive rise.
    cfg.surface.radius = -radiusIn*inch;
end
end
