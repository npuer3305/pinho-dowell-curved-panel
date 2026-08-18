%% Pinho-Ritz critical flutter curve checked against the project benchmark
% The model and eigensolution are evaluated entirely inside shell-mat.
% If the canonical script's CSV is present, it is read only as acceptance
% data and never used in the calculation.

clear; close all; clc;

shellMatRoot = fileparts(fileparts(mfilename("fullpath")));
projectRoot = fileparts(shellMatRoot);
addpath(genpath(fullfile(shellMatRoot, "src")));

outputDir = fullfile(shellMatRoot, "results", "pinho_dowell_acceptance");
if ~isfolder(outputDir)
    mkdir(outputDir);
end

streamwiseModes = 8;
spanwiseTruncations = {1, 1:2, 1:3};
HOverH = (0:0.5:5).';

search.lambdaMin = 50.0;
search.lambdaMax = 2000.0;
search.scanStep = 10.0;
search.tolerance = 0.5;
search.maxBisections = 16;
search.staticMaxIterations = 30;
search.staticTolerance = 1.0e-8;
search.stabilityTolerance = 1.0e-7;

rows = table();
for qCase = 1:numel(spanwiseTruncations)
    qModes = spanwiseTruncations{qCase};
    qLabel = formatQLabel(qModes);
    fprintf("\n%s, m=1:%d\n", qLabel, streamwiseModes);
    for i = 1:numel(HOverH)
        cfg = defaultPinhoDowellConfig();
        cfg.streamwiseModes = streamwiseModes;
        cfg.spanwiseModes = qModes;
        cfg.aspectAB = 1.0;
        cfg.nu = 0.30;
        cfg.muOverM = 0.01;
        cfg.gammaX = 8*HOverH(i);
        cfg.gammaY = 0.0;
        cfg.inplaneCondition = "restrained";
        cfg.staticPressure = 0.0;
        cfg.structuralDamping = 0.0;
        cfg.acceptanceArithmetic = "critical";

        model = buildPinhoDowellRitzModel(cfg);
        critical = findPinhoDowellCriticalLambda(model, search);
        fprintf("  H/h=%4.1f  lambda_cr=%9.4f  bracket=[%9.4f,%9.4f]\n", ...
            HOverH(i), critical.lambda, ...
            critical.lambdaLow, critical.lambdaHigh);

        newRow = table(qCase, string(qLabel), numel(qModes), max(qModes), ...
            HOverH(i), cfg.gammaX, cfg.gammaY, critical.lambda, ...
            critical.lambdaLow, critical.lambdaHigh, ...
            critical.stability.maxReal, ...
            real(critical.stability.leadingEigenvalue), ...
            imag(critical.stability.leadingEigenvalue), ...
            critical.dominantM, critical.dominantQ, string(critical.status), ...
            'VariableNames', {'q_case_id','q_case_label','N_spanwise_modes', ...
            'q_max','H_over_h','gammaX','gammaY','lambda_critical', ...
            'lambda_low','lambda_high','linear_max_real_part', ...
            'leading_eigenvalue_real','leading_eigenvalue_imag', ...
            'dominant_m','dominant_q','status'});
        rows = [rows; newRow]; %#ok<AGROW>
    end
end

outputCsv = fullfile(outputDir, "pinho_ritz_critical_flutter.csv");
writetable(rows, outputCsv);

benchmarkCsv = fullfile(projectRoot, ...
    "azzouz2005_fig4_33_galerkin_results.csv");
comparison = table();
if isfile(benchmarkCsv)
    benchmark = readtable(benchmarkCsv, "TextType", "string");
    comparison = compareWithBenchmark(rows, benchmark);
    writetable(comparison, fullfile(outputDir, ...
        "pinho_ritz_vs_canonical_dowell.csv"));
    fprintf("\nmax |Delta lambda| = %.3e\n", ...
        max(abs(comparison.delta_lambda), [], "omitnan"));
end

comparisonFigure = figure( ...
    "Name", "Pinho-Ritz critical flutter acceptance", "Color", "w");
hold on;
colors = lines(numel(spanwiseTruncations));
for qCase = 1:numel(spanwiseTruncations)
    mask = rows.q_case_id == qCase;
    plot(rows.H_over_h(mask), rows.lambda_critical(mask), "-", ...
        "Color", colors(qCase, :), "LineWidth", 1.6, ...
        "DisplayName", "shell-mat " + rows.q_case_label(find(mask,1)));
    if ~isempty(comparison)
        cmask = comparison.q_case_id == qCase;
        plot(comparison.H_over_h(cmask), comparison.benchmark_lambda(cmask), ...
            "o", "Color", colors(qCase, :), "LineWidth", 1.0, ...
            "DisplayName", "canonical " + ...
            comparison.q_case_label(find(cmask,1)));
    end
end
grid on; box on;
xlabel("H/h");
ylabel("critical nondimensional pressure \lambda_{cr}");
title("Pinho unified-Ritz shallow-shell acceptance");
legend("Location", "best");

outputPng = fullfile(outputDir, "pinho_ritz_critical_flutter.png");
outputFig = fullfile(outputDir, "pinho_ritz_critical_flutter.fig");
exportgraphics(comparisonFigure, outputPng, "Resolution", 300);
savefig(comparisonFigure, outputFig);

fprintf("Results: %s\n", outputCsv);
fprintf("Figure:  %s\n", outputPng);

function label = formatQLabel(qModes)
if isequal(qModes, 1:max(qModes))
    if numel(qModes) == 1
        label = "q=1";
    else
        label = "q=1:" + string(max(qModes));
    end
else
    label = "q=" + string(mat2str(qModes));
end
end

function comparison = compareWithBenchmark(rows, benchmark)
comparison = rows(:, {'q_case_id','q_case_label','H_over_h', ...
    'lambda_critical'});
comparison.benchmark_lambda = nan(height(comparison), 1);
for i = 1:height(comparison)
    mask = string(benchmark.q_case_label) == comparison.q_case_label(i) ...
        & abs(benchmark.H_over_h-comparison.H_over_h(i)) < 1.0e-12;
    if any(mask)
        comparison.benchmark_lambda(i) = benchmark.lambda_critical( ...
            find(mask, 1));
    end
end
comparison.delta_lambda = comparison.lambda_critical ...
    - comparison.benchmark_lambda;
end
