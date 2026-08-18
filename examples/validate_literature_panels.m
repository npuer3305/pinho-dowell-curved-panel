%VALIDATE_LITERATURE_PANELS Compare both panel models with three FE papers.
% References:
%   Pany (2023), Table 1 and Figs. 3-4
%   Hashimoto et al. (2007), Fig. 4(a)
%   Ganapathi & Varadan (1995), Fig. 2
%
% Results are written to results/literature_validation.  Table values and
% explicitly annotated figure values are exact as printed.  Graph-only
% values carry a digitization uncertainty and are not treated as exact.
clear; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));
dataRoot = fullfile(projectRoot, "data", "literature_benchmarks");
resultRoot = fullfile(projectRoot, "results", "literature_validation");
if ~exist(resultRoot, "dir")
    mkdir(resultRoot);
end

orders.mMax = 6;
orders.nMax = 4;
orders.dowellMMax = 6;
% Dowell Eq. (3.11) is a fixed-single-q specialization.
orders.dowellQMax = 1;

fprintf("\nPany 2023 benchmarks\n");
pany = readtable(fullfile(dataRoot, "pany2023.csv"), ...
    "TextType", "string", "VariableNamingRule", "preserve");
panyResults = runPanyCases(pany, orders);
writetable(panyResults, fullfile(resultRoot, "pany2023_comparison.csv"));
disp(compactView(panyResults));

fprintf("\nHashimoto et al. 2007 benchmarks\n");
hashimoto = readtable(fullfile(dataRoot, "hashimoto2007_fig4a.csv"), ...
    "TextType", "string", "VariableNamingRule", "preserve");
hashimotoResults = runStandardCases( ...
    hashimoto, "Hashimoto 2007 Fig.4a", orders, 0.30);
writetable(hashimotoResults, ...
    fullfile(resultRoot, "hashimoto2007_comparison.csv"));
disp(compactView(hashimotoResults));

fprintf("\nGanapathi & Varadan 1995 benchmarks\n");
ganapathi = readtable(fullfile(dataRoot, "ganapathi1995_fig2.csv"), ...
    "TextType", "string", "VariableNamingRule", "preserve");
ganapathiResults = runGanapathiCases(ganapathi, orders);
writetable(ganapathiResults, ...
    fullfile(resultRoot, "ganapathi1995_comparison.csv"));
disp(compactView(ganapathiResults));

allResults = [panyResults; hashimotoResults; ganapathiResults];
writetable(allResults, fullfile(resultRoot, "all_literature_comparison.csv"));
summary = summarizeByPaperAndModel(allResults);
writetable(summary, fullfile(resultRoot, "summary_by_paper_model.csv"));

fprintf("\nMean absolute percentage errors (available numeric rows only)\n");
disp(summary);
fprintf("Results written to:\n  %s\n", resultRoot);

function results = runPanyCases(reference, orders)
results = emptyResultTable();
for i = 1:height(reference)
    row = reference(i, :);
    spec = commonSpec(row, 0.30);
    caseOrders = orders;
    if row.a_over_b > 5.0
        caseOrders.mMax = 8;
        caseOrders.dowellMMax = 8;
    end
    benchmark = literatureFlutterBenchmarkConfig(spec, caseOrders);
    search = searchOptions(row.lambda_ref);
    rows = evaluateBothModels( ...
        benchmark, row.case_id, "Pany 2023", row.lambda_ref, ...
        row.lambda_uncertainty, row.data_quality, search);

    for j = 1:height(rows)
        if isfinite(rows.lambda_calc(j))
            if rows.model(j) == "Pinho enriched"
                omega = rows.omega_dimensional(j);
                rows.omega_calc(j) = nondimensionalFrequency( ...
                    omega, benchmark, row.omega_definition);
            elseif rows.model(j) == "Dowell-Airy"
                rows.omega_calc(j) = dowellFrequency( ...
                    rows.omega_dimensional(j), benchmark, ...
                    row.omega_definition);
            end
            rows.omega_ref(j) = row.omega_ref;
            rows.omega_error_pct(j) = 100.0 ...
                *(rows.omega_calc(j)-row.omega_ref)/row.omega_ref;
        end
    end
    results = [results; rows]; %#ok<AGROW>
end
end

function results = runStandardCases(reference, paperName, orders, nu)
results = emptyResultTable();
for i = 1:height(reference)
    row = reference(i, :);
    spec = commonSpec(row, nu);
    benchmark = literatureFlutterBenchmarkConfig(spec, orders);
    rows = evaluateBothModels( ...
        benchmark, row.case_id, paperName, row.lambda_ref, ...
        row.lambda_uncertainty, row.data_quality, ...
        searchOptions(row.lambda_ref));
    results = [results; rows]; %#ok<AGROW>
end
end

function results = runGanapathiCases(reference, orders)
results = emptyResultTable();
for i = 1:height(reference)
    row = reference(i, :);
    spec.boundaryModel = row.boundary_model;
    spec.aOverB = row.a_over_b;
    spec.aOverH = row.a_over_b*row.b_over_h;
    spec.HOverH = row.H_over_h;
    spec.Mach = row.mach;
    spec.dampingParameter = row.damping_parameter;
    spec.dowellInplaneCondition = row.dowell_inplane;
    spec.nu = 0.33;
    spec.E = 8.9647e10;
    spec.rho = 8903.94;
    spec.lambdaReference = 100.0;
    benchmark = literatureFlutterBenchmarkConfig(spec, orders);
    rows = evaluateBothModels( ...
        benchmark, row.case_id, "Ganapathi 1995 Fig.2", ...
        row.lambda_ref, row.lambda_uncertainty, row.data_quality, ...
        searchOptions(row.lambda_ref));
    results = [results; rows]; %#ok<AGROW>
end
end

function spec = commonSpec(row, nu)
spec.boundaryModel = row.boundary_model;
spec.aOverB = row.a_over_b;
spec.aOverH = row.a_over_h;
spec.HOverH = row.H_over_h;
spec.Mach = row.mach;
spec.dampingParameter = row.damping_parameter;
spec.dowellInplaneCondition = row.dowell_inplane;
spec.nu = nu;
spec.E = 210.0e9;
spec.rho = 7800.0;
spec.lambdaReference = 100.0;
end

function rows = evaluateBothModels(benchmark, caseId, paperName, ...
        lambdaReference, uncertainty, quality, search)
rows = emptyResultTable();

fprintf("  %-28s Pinho ... ", caseId);
pinhoModel = buildCurvedPanelModel(benchmark.pinho);
pinhoCritical = findPinhoUndeformedCriticalLambda(pinhoModel, search);
pinhoRow = resultRow( ...
    paperName, caseId, "Pinho enriched", benchmark, lambdaReference, ...
    uncertainty, quality, pinhoCritical.lambda, ...
    pinhoCritical.flutterCircularFrequency, ...
    sprintf("(%d,%d)", pinhoCritical.dominantWM, ...
    pinhoCritical.dominantWN), "exact cross-flow cylinder");
rows = [rows; pinhoRow];
fprintf("lambda=%.3f\n", pinhoCritical.lambda);

if benchmark.dowellTransverseSupported
    fprintf("  %-28s Dowell ...", "");
    dowellModel = buildPinhoDowellRitzModel(benchmark.dowell);
    dowellCritical = findPinhoDowellCriticalLambda(dowellModel, search);
    dowellOmega = abs(imag(dowellCritical.stability.leadingEigenvalue));
    dowellRow = resultRow( ...
        paperName, caseId, "Dowell-Airy", benchmark, lambdaReference, ...
        uncertainty, quality, dowellCritical.lambda, dowellOmega, ...
        sprintf("(%d,%d)", dowellCritical.dominantM, ...
        dowellCritical.dominantQ), ...
        "shallow-shell Airy; " ...
        + string(benchmark.dowell.inplaneCondition) + " membrane");
    rows = [rows; dowellRow];
    fprintf(" lambda=%.3f\n", dowellCritical.lambda);
else
    unavailable = resultRow( ...
        paperName, caseId, "Dowell-Airy", benchmark, lambdaReference, ...
        uncertainty, quality, NaN, NaN, "-", ...
        "not available: Dowell sine model cannot impose this transverse BC");
    rows = [rows; unavailable];
end
end

function row = resultRow(paper, caseId, modelName, benchmark, ...
        lambdaReference, uncertainty, quality, lambda, omega, mode, note)
if isfinite(lambda)
    errorPct = 100.0*(lambda-lambdaReference)/lambdaReference;
    withinDigitization = abs(lambda-lambdaReference) <= uncertainty;
else
    errorPct = NaN;
    withinDigitization = false;
end
row = table( ...
    string(paper), string(caseId), string(modelName), ...
    string(benchmark.pinhoBoundaryName), ...
    benchmark.geometry.aOverB, benchmark.geometry.aOverH, ...
    benchmark.geometry.HOverH, benchmark.geometry.gammaY, ...
    lambdaReference, uncertainty, lambda, errorPct, ...
    withinDigitization, NaN, omega, NaN, NaN, ...
    string(mode), string(quality), string(note), ...
    'VariableNames', emptyResultTable().Properties.VariableNames);
end

function options = searchOptions(lambdaReference)
options.lambdaMin = 0.0;
if lambdaReference < 3000.0
    % Deep-shell cases can differ from a digitized curve by well over
    % 100%; keep searching so a disagreement is reported numerically
    % rather than as an artificial "not found".
    options.lambdaMax = max(2000.0, 3.25*lambdaReference+250.0);
else
    options.lambdaMax = 1.35*lambdaReference+250.0;
end
if lambdaReference > 10000.0
    options.scanStep = 500.0;
elseif lambdaReference > 3000.0
    options.scanStep = 100.0;
else
    options.scanStep = 25.0;
end
options.tolerance = 1.0;
options.maxBisections = 24;
options.stabilityTolerance = 1.0e-7;
end

function omegaNondim = nondimensionalFrequency(omega, benchmark, definition)
cfg = benchmark.pinho;
if lower(string(definition)) == "shell"
    omegaNondim = omega*benchmark.geometry.radius ...
        *sqrt(cfg.material.rho*(1.0-cfg.material.nu^2)/cfg.material.E);
else
    abd = makeABD(cfg.material);
    omegaNondim = omega*benchmark.geometry.a^2 ...
        *sqrt(cfg.material.rho*cfg.material.h/abd.D(1, 1));
end
end

function omegaNondim = dowellFrequency(dowellOmega, benchmark, definition)
if lower(string(definition)) == "plate"
    omegaNondim = dowellOmega;
    return;
end
cfg = benchmark.pinho;
abd = makeABD(cfg.material);
timeScale = benchmark.geometry.a^2 ...
    *sqrt(cfg.material.rho*cfg.material.h/abd.D(1, 1));
omegaPhysical = dowellOmega/timeScale;
omegaNondim = omegaPhysical*benchmark.geometry.radius ...
    *sqrt(cfg.material.rho*(1.0-cfg.material.nu^2)/cfg.material.E);
end

function view = compactView(results)
view = results(:, ["case_id", "model", "H_over_h", ...
    "lambda_ref", "lambda_calc", "lambda_error_pct", ...
    "omega_ref", "omega_calc", "note"]);
end

function summary = summarizeByPaperAndModel(results)
valid = isfinite(results.lambda_calc);
source = results(valid, :);
if isempty(source)
    summary = table();
    return;
end
[groups, paper, model] = findgroups(source.paper, source.model);
caseCount = splitapply(@numel, source.lambda_calc, groups);
meanAbsError = splitapply(@(x) mean(abs(x)), ...
    source.lambda_error_pct, groups);
maxAbsError = splitapply(@(x) max(abs(x)), ...
    source.lambda_error_pct, groups);
summary = table(paper, model, caseCount, meanAbsError, maxAbsError, ...
    'VariableNames', ["paper", "model", "case_count", ...
    "mean_abs_error_pct", "max_abs_error_pct"]);
end

function results = emptyResultTable()
results = table( ...
    strings(0, 1), strings(0, 1), strings(0, 1), strings(0, 1), ...
    zeros(0, 1), zeros(0, 1), zeros(0, 1), zeros(0, 1), ...
    zeros(0, 1), zeros(0, 1), zeros(0, 1), zeros(0, 1), ...
    false(0, 1), zeros(0, 1), zeros(0, 1), ...
    zeros(0, 1), zeros(0, 1), strings(0, 1), strings(0, 1), ...
    strings(0, 1), ...
    'VariableNames', ["paper", "case_id", "model", "boundary_model", ...
    "a_over_b", "a_over_h", "H_over_h", "gamma_y", ...
    "lambda_ref", "lambda_uncertainty", "lambda_calc", ...
    "lambda_error_pct", "within_digitization_uncertainty", ...
    "omega_ref", "omega_dimensional", "omega_calc", ...
    "omega_error_pct", "dominant_mode", "data_quality", "note"]);
end
