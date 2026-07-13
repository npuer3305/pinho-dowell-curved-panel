%COMPARE_DOWELL1970_FIG2 Nonlinear time-domain comparison with Dowell 1970 Fig. 2.
% 读取 WebPlotDigitizer 导出的 Dowell 1970 Fig. 2 三条曲线数据。
% 对每一个 H/h 点，用当前 Pinho-Dowell 三维曲板模型进行非线性时域积分，
% 通过响应幅值是否持续增长来搜索临界颤振无量纲动压，并与文献数据同图对比。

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
% Dowell 1970 Fig. 2 为方形板 a/b=1，横坐标为 H/h，纵坐标为 lambda_f。
cfg.domain.a = 0.50;
cfg.domain.b = cfg.domain.a;
cfg.surface.kind = "parabolic";
cfg.surface.Hxy = 0.0;
cfg.aero.enabled = true;
cfg.aero.includeDamping = true;
cfg.aero.dynamicPressure = 1.0;
cfg.structural.zeta = 1.0e-3;
% 非线性时域扫描计算量较大。这里先用 4 个流向模态做批量对比；
% 若要做最终高精度复核，可把 mMax 改回 6 并增大积分点数。
cfg.ritz.mMax = 6;
cfg.ritz.nMax = 1;
cfg.quad.nx = 10;
cfg.quad.ny = 10;

% 非线性时域 flutter 判据和搜索参数。
opts.lambdaMax = 2500.0;
opts.bracketLowerFactor = 0.55;
opts.bracketUpperFactor = 1.45;
opts.maxBracketExpand = 5;
opts.nBisection = 3;
opts.tEnd = 1.000;
% 按对比要求采用 1e-3 s；若高频面内模态导致数值发散，应减小到约 1e-5 s。
opts.timeStep = 1.0e-3; % 四阶 Runge-Kutta 固定时间步长，单位 s
opts.initialW = 0.006 * cfg.material.h;
opts.growthRatioThreshold = 1.25;
opts.growthRateThreshold = 2.0;
opts.minLateRms = 2.0e-5 * cfg.material.h;
opts.earlyWindow = [0.25, 0.45];
opts.lateWindow = [0.75, 1.00];
opts.staticTol = 1.0e-7;
opts.staticMaxIter = 10;

modelSets = struct([]);
allRows = table();

fprintf("Dowell 1970 Fig. 2 nonlinear time-domain comparison\n");
fprintf("Ritz modes: mMax=%d, nMax=%d, quadrature=%dx%d\n", ...
    cfg.ritz.mMax, cfg.ritz.nMax, cfg.quad.nx, cfg.quad.ny);
fprintf("Time-domain criterion: envelope growth rate above baseline >= %.3f 1/s\n", opts.growthRateThreshold);
fprintf("Time integrator: classical RK4, fixed dt=%.6e s\n", opts.timeStep);

for k = 1:numel(wpd)
    curveName = wpd(k).name;
    cfgCurve = configureCurvatureCase(cfg, curveName);
    Hh = wpd(k).x(:);
    dowellLambda = wpd(k).y(:);
    lambdaModel = nan(size(Hh));
    qModel = nan(size(Hh));
    ratioAtRoot = nan(size(Hh));
    rateAtRoot = nan(size(Hh));
    lateRmsAtRoot = nan(size(Hh));
    status = strings(size(Hh));

    fprintf("Solving curve %s (%d points) ...\n", curveName, numel(Hh));
    for i = 1:numel(Hh)
        cfgPoint = cfgCurve;
        cfgPoint.surface.Hx = cfgCurve.surface.HxFactor * Hh(i) * cfg.material.h;
        cfgPoint.surface.Hy = cfgCurve.surface.HyFactor * Hh(i) * cfg.material.h;

        flutter = solveFlutterLambdaByTime(cfgPoint, dowellLambda(i), opts);
        lambdaModel(i) = flutter.lambda;
        qModel(i) = flutter.dynamicPressure;
        ratioAtRoot(i) = flutter.growthRatio;
        rateAtRoot(i) = flutter.growthRate;
        lateRmsAtRoot(i) = flutter.lateRms;
        status(i) = flutter.status;

        fprintf("  %s H/h=%6.3f: lambda=%.3f, rate=%.3f 1/s, %s\n", ...
            curveName, Hh(i), lambdaModel(i), rateAtRoot(i), status(i));
    end

    modelSets(k).name = curveName;
    modelSets(k).label = curveLabel(curveName);
    modelSets(k).Hh = Hh;
    modelSets(k).dowellLambda = dowellLambda;
    modelSets(k).modelLambda = lambdaModel;
    modelSets(k).dynamicPressure = qModel;
    modelSets(k).growthRatio = ratioAtRoot;
    modelSets(k).growthRate = rateAtRoot;
    modelSets(k).status = status;

    curveRows = table( ...
        repmat(string(curveName), numel(Hh), 1), ...
        Hh, dowellLambda, lambdaModel, ...
        lambdaModel - dowellLambda, ...
        (lambdaModel - dowellLambda) ./ dowellLambda, ...
        qModel, ratioAtRoot, rateAtRoot, lateRmsAtRoot, status, ...
        'VariableNames', {'curve', 'H_over_h', 'dowell_lambda', ...
        'model_lambda', 'abs_error', 'rel_error', ...
        'model_dynamic_pressure_Pa', 'relative_time_growth_ratio', ...
        'relative_envelope_growth_rate_1_per_s', 'late_rms_m', 'status'});
    allRows = [allRows; curveRows]; %#ok<AGROW>
end

csvOut = fullfile(outputDir, "dowell1970_fig2_nonlinear_time_comparison.csv");
writetable(allRows, csvOut);

fig = figure("Name", "Dowell 1970 Fig. 2 nonlinear time-domain comparison", "Color", "w");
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
        "DisplayName", "Present nonlinear time " + modelSets(k).label);
end

grid on;
box on;
xlabel("H/h");
ylabel("nondimensional dynamic pressure \lambda_f");
title("Nonlinear Time-Domain Comparison with Dowell 1970 Fig. 2");
legend("Location", "best");

pngPath = fullfile(outputDir, "dowell1970_fig2_nonlinear_time_comparison.png");
figPath = fullfile(outputDir, "dowell1970_fig2_nonlinear_time_comparison.fig");
exportgraphics(fig, pngPath, "Resolution", 300);
savefig(fig, figPath);

fprintf("Saved figure: %s\n", pngPath);
fprintf("Saved data:   %s\n", csvOut);

function datasets = loadWpdDatasets(csvPath)
%LOADWPDDATASETS 读取 WebPlotDigitizer 多曲线 CSV。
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

function flutter = solveFlutterLambdaByTime(cfg, lambdaGuess, opts)
%SOLVEFLUTTERLAMBDABYTIME 用非线性时域响应搜索临界 lambda。
base = buildUnitAeroBase(cfg, opts);
baseline = runTimeCase(base, 0.0, opts);
localOpts = opts;
localOpts.referenceGrowthRatio = max(baseline.growthRatio, 1.0e-8);
localOpts.referenceGrowthRate = baseline.growthRate;

low = max(1.0e-6, opts.bracketLowerFactor * lambdaGuess);
high = min(opts.lambdaMax, opts.bracketUpperFactor * lambdaGuess);

lowResp = runTimeCase(base, low, localOpts);
highResp = runTimeCase(base, high, localOpts);

% 保证下界为稳定、上界为 flutter；不满足时向两侧扩展。
for i = 1:opts.maxBracketExpand
    if ~lowResp.isFlutter
        break;
    end
    high = low;
    highResp = lowResp;
    low = max(1.0e-6, 0.5 * low);
    lowResp = runTimeCase(base, low, localOpts);
end

for i = 1:opts.maxBracketExpand
    if highResp.isFlutter
        break;
    end
    low = high;
    lowResp = highResp;
    high = min(opts.lambdaMax, 1.5 * high);
    highResp = runTimeCase(base, high, localOpts);
    if high >= opts.lambdaMax
        break;
    end
end

if ~lowResp.isFlutter && highResp.isFlutter
    for i = 1:opts.nBisection
        mid = 0.5 * (low + high);
        midResp = runTimeCase(base, mid, localOpts);
        if midResp.isFlutter
            high = mid;
            highResp = midResp;
        else
            low = mid;
            lowResp = midResp; %#ok<NASGU>
        end
    end
    lambda = high;
    resp = highResp;
    status = "bracketed";
elseif highResp.isFlutter
    lambda = high;
    resp = highResp;
    status = "lower-bound-flutter";
else
    lambda = high;
    resp = highResp;
    status = "not-found";
end

flutter.lambda = lambda;
flutter.dynamicPressure = lambdaToDynamicPressure(base.cfg, lambda);
flutter.growthRatio = resp.growthRatio;
flutter.growthRate = resp.growthRate;
flutter.lateRms = resp.lateRms;
flutter.status = status;
end

function base = buildUnitAeroBase(cfg, opts)
%BUILDUNITAEROBASE 组装单位动压模型，后续按 q_inf 线性缩放气动项。
cfg.aero.dynamicPressure = 1.0;
cfg.time.tspan = [0.0, opts.tEnd];
cfg.time.dt = opts.timeStep;
cfg.time.initialW = opts.initialW;

model = buildCurvedPanelModel(cfg);
base.model = model;
base.cfg = cfg;
base.KaPerPa = model.Ka;
base.CaPerPa = model.Ca;
base.FcurvPerPa = model.Fcurv;
end

function resp = runTimeCase(base, lambda, opts)
%RUNTIMECASE 给定 lambda，积分非线性响应并判断是否 flutter。
qInf = lambdaToDynamicPressure(base.cfg, lambda);
model = base.model;
model.Ka = qInf * base.KaPerPa;
model.Ca = qInf * base.CaPerPa;
model.Fcurv = qInf * base.FcurvPerPa;
model.Fstatic = model.Fcurv + model.Qp + model.QT;
model.cfg.aero.dynamicPressure = qInf;

qEq = staticEquilibrium(model, opts);
y0 = zeros(2 * model.ndof, 1);
y0(1:model.ndof) = qEq;
y0(model.dofs.w(1)) = y0(model.dofs.w(1)) + opts.initialW;
out = simulateResponse(model, model.cfg.time.tspan, y0);

t = out.t(:);
tEnd = t(end);
earlyMask = t >= opts.earlyWindow(1) * tEnd & t <= opts.earlyWindow(2) * tEnd;
lateMask = t >= opts.lateWindow(1) * tEnd & t <= opts.lateWindow(2) * tEnd;

qw = out.q(:, model.dofs.w) - qEq(model.dofs.w).';
earlyRms = modalOscillationRms(qw(earlyMask, :));
lateRms = modalOscillationRms(qw(lateMask, :));
growthRate = modalEnvelopeGrowthRate(t, qw);
growthRatio = lateRms / max(earlyRms, 1.0e-14);

resp.lambda = lambda;
resp.dynamicPressure = qInf;
resp.earlyRms = earlyRms;
resp.lateRms = lateRms;
resp.growthRatio = growthRatio;
if isfield(opts, "referenceGrowthRatio")
    relativeGrowthRatio = growthRatio / max(opts.referenceGrowthRatio, 1.0e-8);
else
    relativeGrowthRatio = growthRatio;
end
if isfield(opts, "referenceGrowthRate")
    relativeGrowthRate = growthRate - opts.referenceGrowthRate;
else
    relativeGrowthRate = growthRate;
end

resp.relativeGrowthRatio = relativeGrowthRatio;
resp.relativeGrowthRate = relativeGrowthRate;
resp.isFlutter = lateRms >= opts.minLateRms ...
    && relativeGrowthRatio >= 1.02 ...
    && relativeGrowthRate >= opts.growthRateThreshold;
resp.growthRatio = relativeGrowthRatio;
resp.growthRate = relativeGrowthRate;
end

function qEq = staticEquilibrium(model, opts)
%STATICEQUILIBRIUM 求解预颤振非线性静平衡构型。
n = model.ndof;
K0 = model.Ks + model.Ka;
rhs = model.Fstatic;
try
    qEq = K0 \ rhs;
catch
    qEq = zeros(n, 1);
end
if any(~isfinite(qEq))
    qEq = zeros(n, 1);
end

for iter = 1:opts.staticMaxIter
    r = staticResidual(model, qEq);
    rNorm = norm(r) / max(1.0, norm(rhs));
    if rNorm < opts.staticTol
        return;
    end

    J = finiteDifferenceJacobian(@(q) staticResidual(model, q), qEq, r, model.cfg.material.h);
    dq = -J \ r;
    if any(~isfinite(dq))
        return;
    end

    alpha = 1.0;
    bestQ = qEq;
    bestNorm = norm(r);
    for ls = 1:6
        trialQ = qEq + alpha * dq;
        trialNorm = norm(staticResidual(model, trialQ));
        if trialNorm < bestNorm
            bestQ = trialQ;
            break;
        end
        alpha = 0.5 * alpha;
    end
    qEq = bestQ;
end
end

function r = staticResidual(model, q)
%STATICRESIDUAL 静态方程残差 f_int(q)+Ka*q-Fstatic。
r = internalForce(model, q) + model.Ka * q - model.Fstatic;
end

function J = finiteDifferenceJacobian(fun, q, f0, thickness)
%FINITEDIFFERENCEJACOBIAN 前向差分 Jacobian，用于小规模静平衡 Newton。
n = numel(q);
J = zeros(n, n);
for j = 1:n
    h = 1.0e-5 * max([abs(q(j)), thickness, 1.0e-6]);
    qp = q;
    qp(j) = qp(j) + h;
    fp = fun(qp);
    J(:, j) = (fp - f0) / h;
end
end

function value = modalOscillationRms(qw)
%MODALOSCILLATIONRMS 对所有横向 Ritz 模态去漂移后计算整体振动 RMS。
if size(qw, 1) < 4
    value = 0.0;
    return;
end
qw = detrend(qw, "linear");
value = sqrt(mean(sum(qw.^2, 2)));
end

function rate = modalEnvelopeGrowthRate(t, qw)
%MODALENVELOPEGROWTHRATE 用后半段多个窗口拟合振动包络增长率。
t = t(:);
if numel(t) < 12 || size(qw, 1) ~= numel(t)
    rate = 0.0;
    return;
end

t0 = t(1);
t1 = t(end);
edges = linspace(t0 + 0.45 * (t1 - t0), t1, 6);
centers = 0.5 * (edges(1:end-1) + edges(2:end));
amps = zeros(numel(centers), 1);
for i = 1:numel(centers)
    mask = t >= edges(i) & t <= edges(i + 1);
    amps(i) = modalOscillationRms(qw(mask, :));
end

valid = amps > 0 & isfinite(amps);
if nnz(valid) < 3
    rate = 0.0;
    return;
end
p = polyfit(centers(valid), log(amps(valid)), 1);
rate = p(1);
end

function qInf = lambdaToDynamicPressure(cfg, lambda)
%LAMBDATODYNAMICPRESSURE Dowell lambda -> 物理动压。
% lambda = 2*q*a^3/(D*sqrt(M^2-1))，这里 M 取 cfg.aero.Mach。
abd = makeABD(cfg.material);
Dref = abd.D(1, 1);
beta = sqrt(cfg.aero.Mach^2 - 1.0);
qInf = lambda * Dref * beta / (2.0 * cfg.domain.a^3);
end
