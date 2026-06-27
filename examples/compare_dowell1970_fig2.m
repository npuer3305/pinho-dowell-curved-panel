%COMPARE_DOWELL1970_FIG2 Compare the present model with Dowell 1970 Fig. 2.
% 读取 WebPlotDigitizer 导出的 Fig. 2 数据点，并用当前 Pinho-Dowell
% 三维曲板模型计算相同 H/h 下的临界无量纲动压，最后画在同一张图上。

clear; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

csvPath = "C:\Users\lenovo\Downloads\wpd_datasets.csv";
outputDir = fullfile(projectRoot, "results", "dowell1970_fig2");
if ~isfolder(outputDir)
    mkdir(outputDir);
end

wpd = loadWpdDatasets(csvPath);

cfg = defaultPanelConfig();
% Dowell 1970 Fig. 2 使用方形板 a/b=1，并主要比较 H/h 对 flutter lambda 的影响。
cfg.domain.a = 0.50;
cfg.domain.b = cfg.domain.a;
cfg.surface.kind = "parabolic";
cfg.surface.Hxy = 0.0;
cfg.aero.enabled = true;
cfg.aero.includeDamping = true;
cfg.aero.dynamicPressure = 1.0;
% 很小的结构阻尼用于让线性稳定性判据避开 q=0 的中性特征值。
cfg.structural.zeta = 1.0e-5;
cfg.ritz.mMax = 6;
cfg.ritz.nMax = 1;
cfg.quad.nx = 16;
cfg.quad.ny = 6;

lambdaMax = 2500.0;
nScan = 120;
minFlutterFrequencyHz = 1.0;

modelSets = struct([]);
allRows = table();

fprintf("Dowell 1970 Fig. 2 comparison\n");
fprintf("Ritz modes: mMax=%d, nMax=%d, quadrature=%dx%d\n", ...
    cfg.ritz.mMax, cfg.ritz.nMax, cfg.quad.nx, cfg.quad.ny);

for k = 1:numel(wpd)
    curveName = wpd(k).name;
    cfgCurve = configureCurvatureCase(cfg, curveName);
    Hh = wpd(k).x(:);
    lambdaModel = nan(size(Hh));
    qModel = nan(size(Hh));
    growthAtRoot = nan(size(Hh));

    fprintf("Solving curve %s (%d points) ...\n", curveName, numel(Hh));
    for i = 1:numel(Hh)
        cfgPoint = cfgCurve;
        cfgPoint.surface.Hx = cfgCurve.surface.HxFactor * Hh(i) * cfg.material.h;
        cfgPoint.surface.Hy = cfgCurve.surface.HyFactor * Hh(i) * cfg.material.h;

        flutter = solveFlutterLambda(cfgPoint, lambdaMax, nScan, minFlutterFrequencyHz);
        lambdaModel(i) = flutter.lambda;
        qModel(i) = flutter.dynamicPressure;
        growthAtRoot(i) = flutter.growth;
    end

    modelSets(k).name = curveName;
    modelSets(k).label = curveLabel(curveName);
    modelSets(k).Hh = Hh;
    modelSets(k).dowellLambda = wpd(k).y(:);
    modelSets(k).modelLambda = lambdaModel;
    modelSets(k).dynamicPressure = qModel;
    modelSets(k).growth = growthAtRoot;

    curveRows = table( ...
        repmat(string(curveName), numel(Hh), 1), ...
        Hh, wpd(k).y(:), lambdaModel, ...
        lambdaModel - wpd(k).y(:), ...
        (lambdaModel - wpd(k).y(:)) ./ wpd(k).y(:), ...
        qModel, growthAtRoot, ...
        'VariableNames', {'curve', 'H_over_h', 'dowell_lambda', ...
        'model_lambda', 'abs_error', 'rel_error', ...
        'model_dynamic_pressure_Pa', 'growth_at_root'});
    allRows = [allRows; curveRows]; %#ok<AGROW>
end

writetable(allRows, fullfile(outputDir, "dowell1970_fig2_model_comparison.csv"));

fig = figure("Name", "Dowell 1970 Fig. 2 comparison", "Color", "w");
hold on;
colors = lines(numel(modelSets));
markers = ["o", "s", "^"];

for k = 1:numel(modelSets)
    plot(modelSets(k).Hh, modelSets(k).dowellLambda, markers(k), ...
        "Color", colors(k, :), ...
        "MarkerFaceColor", "none", ...
        "LineWidth", 1.1, ...
        "DisplayName", "Dowell 1970 " + modelSets(k).label);
    plot(modelSets(k).Hh, modelSets(k).modelLambda, "-", ...
        "Color", colors(k, :), ...
        "LineWidth", 1.8, ...
        "DisplayName", "Present model " + modelSets(k).label);
end

grid on;
box on;
xlabel("H/h");
ylabel("nondimensional dynamic pressure \lambda_f");
title("Comparison with Dowell 1970 Fig. 2");
legend("Location", "best");

pngPath = fullfile(outputDir, "dowell1970_fig2_comparison.png");
figPath = fullfile(outputDir, "dowell1970_fig2_comparison.fig");
exportgraphics(fig, pngPath, "Resolution", 300);
savefig(fig, figPath);

fprintf("Saved figure: %s\n", pngPath);
fprintf("Saved data:   %s\n", fullfile(outputDir, "dowell1970_fig2_model_comparison.csv"));

function datasets = loadWpdDatasets(csvPath)
%LOADWPDDATASETS 读取 WebPlotDigitizer 的多曲线 CSV。
raw = readcell(csvPath);
names = string(raw(1, 1:2:end));
num = readmatrix(csvPath, "NumHeaderLines", 2);

datasets = struct([]);
for k = 1:numel(names)
    x = num(:, 2*k - 1);
    y = num(:, 2*k);
    mask = isfinite(x) & isfinite(y);
    x = x(mask);
    y = y(mask);
    [x, idx] = sort(x);
    y = y(idx);

    datasets(k).name = names(k);
    datasets(k).x = x;
    datasets(k).y = y;
end
end

function cfg = configureCurvatureCase(cfg, curveName)
%CONFIGURECURVATURECASE 将 Fig. 2 曲线名映射为 Hx/Hy 曲率方向。
cfg.surface.HxFactor = 0.0;
cfg.surface.HyFactor = 0.0;

switch string(curveName)
    case "8_8"
        cfg.surface.HxFactor = 1.0;
        cfg.surface.HyFactor = 1.0;
    case "8_0"
        cfg.surface.HxFactor = 1.0;
        cfg.surface.HyFactor = 0.0;
    case "0_8"
        cfg.surface.HxFactor = 0.0;
        cfg.surface.HyFactor = 1.0;
    otherwise
        error("compareDowell1970:curve", "Unknown WPD curve '%s'.", curveName);
end
end

function label = curveLabel(curveName)
%CURVELABEL 图例中使用的曲率说明。
switch string(curveName)
    case "8_8"
        label = "(T_x=8H/h, T_y=8H/h)";
    case "8_0"
        label = "(T_x=8H/h, T_y=0)";
    case "0_8"
        label = "(T_x=0, T_y=8H/h)";
    otherwise
        label = "(" + curveName + ")";
end
end

function flutter = solveFlutterLambda(cfg, lambdaMax, nScan, minFlutterFrequencyHz)
%SOLVEFLUTTERLAMBDA 在给定曲率下求最大实部首次过零的 lambda。
unit = buildUnitAeroModel(cfg);
unit.minFlutterOmega = 2.0 * pi * minFlutterFrequencyHz;

lambdaMin = 1.0e-6;
lambdaUpper = lambdaMax;
lambda = NaN;
growthRoot = NaN;

for attempt = 1:4
    lambdaGrid = linspace(lambdaMin, lambdaUpper, nScan).';
    growth = zeros(size(lambdaGrid));
    for i = 1:numel(lambdaGrid)
        growth(i) = oscillatoryGrowthAtLambda(unit, lambdaGrid(i));
    end

    idx = find(growth(1:end-1) < 0.0 & growth(2:end) >= 0.0, 1, "first");
    if ~isempty(idx)
        bracket = [lambdaGrid(idx), lambdaGrid(idx + 1)];
        try
            lambda = fzero(@(lam) oscillatoryGrowthAtLambda(unit, lam), bracket);
            growthRoot = oscillatoryGrowthAtLambda(unit, lambda);
        catch
            lambda = interp1(growth(idx:idx+1), lambdaGrid(idx:idx+1), 0.0, "linear", "extrap");
            growthRoot = oscillatoryGrowthAtLambda(unit, lambda);
        end
        break;
    end

    lambdaUpper = 1.5 * lambdaUpper;
end

if isnan(lambda)
    [~, best] = min(abs(growth));
    lambda = lambdaGrid(best);
    growthRoot = growth(best);
end

flutter.lambda = lambda;
flutter.dynamicPressure = lambdaToDynamicPressure(unit.cfg, lambda);
flutter.growth = growthRoot;
end

function unit = buildUnitAeroModel(cfg)
%BUILDUNITAEROMODEL 组装单位动压下的线性模型，利用气动矩阵对 q_inf 的线性性。
cfg.aero.dynamicPressure = 1.0;
model = buildCurvedPanelModel(cfg);

unit.cfg = cfg;
unit.M = model.M;
unit.Ks = model.Ks;
unit.Cs = model.Cs;
unit.KaPerPa = model.Ka;
unit.CaPerPa = model.Ca;
unit.ndof = model.ndof;
end

function growth = oscillatoryGrowthAtLambda(unit, lambda)
%OSCILLATORYGROWTHATLAMBDA 返回振荡型特征值的最大实部。
% Dowell Fig. 2 标的是 flutter 边界；这里过滤掉近零频静态发散模态。
qInf = lambdaToDynamicPressure(unit.cfg, lambda);
n = unit.ndof;
Z = zeros(n, n);
I = eye(n);
K = unit.Ks + qInf * unit.KaPerPa;
C = unit.Cs + qInf * unit.CaPerPa;
A = [Z, I; -(unit.M \ K), -(unit.M \ C)];
eigVals = eig(A);
oscMask = abs(imag(eigVals)) > unit.minFlutterOmega;
if any(oscMask)
    growth = max(real(eigVals(oscMask)));
else
    growth = NaN;
end
end

function qInf = lambdaToDynamicPressure(cfg, lambda)
%LAMBDATODYNAMICPRESSURE Dowell lambda -> 物理动压。
% lambda = 2*q*a^3/(D*sqrt(M^2-1))，这里 M 取 cfg.aero.Mach。
abd = makeABD(cfg.material);
Dref = abd.D(1, 1);
beta = sqrt(cfg.aero.Mach^2 - 1.0);
qInf = lambda * Dref * beta / (2.0 * cfg.domain.a^3);
end
