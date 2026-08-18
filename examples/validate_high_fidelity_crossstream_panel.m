%% 根据高保真曲板验证两个曲板模型FSI
% 直接兼容的情况是Liu等。 （2026），第二节。 4.2:
% 各向同性，方形，SSSS，a/h=100，H/h=1.25，Ma=2。  其图4采用的是
% de Dominicis 和 Riso (2024) 的基准。  后者还发表
% 使用 H/h=0、0.125、1.25、2 和 3 时的收敛颤振点
% 这里暴露曲率趋势。
%
% Pinho运行使用u=v=w=sin(m*pi*x/a)sin(n*pi*y/b)，保留面内
% 惯性和浅抛物线展向圆柱体。  那些选择
% 重现参考试验空间和边界解释。
%
% 安等人。 (2017) 未作为数字目标输入：其曲板
% 案例是与 Euler 解算器耦合的五层正交各向异性CCCC曲板。
% 将它们与各向同性的ABD矩阵匹配将会改变问题。

clear; close all; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

outputDir = fullfile(projectRoot, "results", ...
    "high_fidelity_crossstream_validation");
if ~isfolder(outputDir)
    mkdir(outputDir);
end

HOverH = [0.0; 0.125; 1.25; 2.0; 3.0];
mMax = [6; 7; 7; 7; 7];
nMax = [1; 1; 3; 3; 5];

% de Dominicis 和 Riso (2024)，公共预印本中的表 6
lambdaReference = [514.090; 514.724; 520.596; 545.240; 721.945];
% 卡布拉尔等人。同表中引用的值
lambdaCabral = [NaN; 517.700; 524.200; 548.200; 720.900];

search.lambdaMin = 0.0;
search.lambdaMax = 900.0;
search.scanStep = 10.0;
search.tolerance = 0.025;
search.maxBisections = 12;
search.stabilityTolerance = 1.0e-8;
search.staticTolerance = 1.0e-9;
search.inplaneInertia = "retain";

lambdaPinho = nan(size(HOverH));
lambdaDowell = nan(size(HOverH));
frequencyPinhoHz = nan(size(HOverH));
frequencyDowellHz = nan(size(HOverH));
massConditionPinho = nan(size(HOverH));
dominantPinhoM = nan(size(HOverH));
dominantPinhoN = nan(size(HOverH));
dominantDowellM = nan(size(HOverH));
dominantDowellN = nan(size(HOverH));

carrier = referenceCarrier();
abd = makeABD(carrier.material);
dowellTimeScale = sqrt(carrier.material.rho*carrier.material.h ...
    * carrier.domain.a^4/abd.D(1, 1));

for i = 1:numel(HOverH)
    H = HOverH(i);
    fprintf("\nH/h = %.4g，参考截断%dx%d\n", ...
        H, mMax(i), nMax(i));

    cfg = makePinhoCase(carrier, H, mMax(i), nMax(i));
    pinhoModel = buildCurvedPanelModel(cfg);
    pinhoCritical = findPinhoFlutterCriticalLambda( ...
        pinhoModel, search);

    lambdaPinho(i) = pinhoCritical.lambda;
    frequencyPinhoHz(i) = abs(imag( ...
        pinhoCritical.stability.leadingEigenvalue))/(2*pi);
    massConditionPinho(i) = cond(pinhoModel.M);
    dominantPinhoM(i) = pinhoCritical.dominantWM;
    dominantPinhoN(i) = pinhoCritical.dominantWN;

    dowellCfg = defaultPinhoDowellConfig();
    dowellCfg.nu = carrier.material.nu;
    dowellCfg.streamwiseModes = mMax(i);
    dowellCfg.spanwiseModes = 1:nMax(i);
    dowellCfg.aspectAB = carrier.domain.a/carrier.domain.b;
    dowellCfg.gammaX = 0.0;
    dowellCfg.gammaY = 8.0*H;
    dowellCfg.muOverM = 0.01;
    dowellCfg.inplaneCondition = "restrained";
    dowellCfg.acceptanceArithmetic = "critical";
    dowellModel = buildPinhoDowellRitzModel(dowellCfg);
    dowellSearch = rmfield(search, "inplaneInertia");
    dowellCritical = findPinhoDowellCriticalLambda( ...
        dowellModel, dowellSearch);

    lambdaDowell(i) = dowellCritical.lambda;
    frequencyDowellHz(i) = abs(imag( ...
        dowellCritical.stability.leadingEigenvalue)) ...
        /(2*pi*dowellTimeScale);
    dominantDowellM(i) = dowellCritical.dominantM;
    dominantDowellN(i) = dowellCritical.dominantQ;

    fprintf("Pinho: lambda_cr=%10.6f, 误差=%+8.4f%%, f=%8.3f Hz\n", ...
        lambdaPinho(i), ...
        100*(lambdaPinho(i)/lambdaReference(i)-1), ...
        frequencyPinhoHz(i));
    fprintf("Dowell: lambda_cr=%10.6f, 误差=%+8.4f%%, f=%8.3f Hz\n", ...
        lambdaDowell(i), ...
        100*(lambdaDowell(i)/lambdaReference(i)-1), ...
        frequencyDowellHz(i));
end

errorPinhoPercent = 100*(lambdaPinho./lambdaReference-1);
errorDowellPercent = 100*(lambdaDowell./lambdaReference-1);
comparison = table(HOverH, mMax, nMax, lambdaReference, lambdaCabral, ...
    lambdaPinho, errorPinhoPercent, lambdaDowell, errorDowellPercent, ...
    frequencyPinhoHz, frequencyDowellHz, dominantPinhoM, ...
    dominantPinhoN, dominantDowellM, dominantDowellN, ...
    massConditionPinho);
writetable(comparison, fullfile(outputDir, ...
    "critical_flutter_comparison.csv"));

% 对 Liu 等（2026）唯一给出曲线的算例进行频率审计。
targetId = find(abs(HOverH-1.25) < eps, 1);
fsiA = 0.305;
fsiH = fsiA/100;
fsiRho = 2700.0;
frequencyScale = (fsiH/fsiA^2)/ ...
    (carrier.material.h/carrier.domain.a^2) ...
    * sqrt(carrier.material.rho/fsiRho);
frequencyIfFsiDimensionsHz = frequencyPinhoHz(targetId)*frequencyScale;
frequencyAudit = table( ...
    ["Pinho，采用 de Dominicis 参数载体 a=1 m"; ...
     "de Dominicis 表 8 的筛选值"; ...
     "Liu（2026）图 4(b)，在 lambda=520 附近数字化"; ...
     "Pinho，按 Liu 声明的 a=0.305 m 重新换算"], ...
    [frequencyPinhoHz(targetId); 132.941; 132.0; ...
     frequencyIfFsiDimensionsHz], ...
    'VariableNames', {'source','frequencyHz'});
writetable(frequencyAudit, fullfile(outputDir, ...
    "frequency_definition_audit.csv"));

scope = table( ...
    ["Liu2026_Sec4_2"; "Liu2026_Table1"; "Liu2026_multibay"; ...
     "An2017_curved"; "An2017_flat2D"], ...
    ["各向同性 SSSS 单舱展向曲板"; ...
     "两层/三层正交各向异性 SSSS 板自由振动"; ...
     "含热载荷的各向同性/复合材料双舱曲板"; ...
     "五层正交各向异性 CCCC 曲板与 Euler 流场"; ...
     "各向同性二维平板与 Euler 流场"], ...
    ["可直接比较 lambda_cr；另有非线性 LCO 数据"; ...
     "需要扩展层合板 ABD 与 Reddy 三阶剪切变形理论"; ...
     "需要双舱拓扑与热载荷合力"; ...
     "需要层合板 ABD、CCCC 边界及完整/局部 Euler 气动力"; ...
     "仅能部分检验气动力模型与时间积分器"], ...
    [true; false; false; false; false], ...
    'VariableNames', {'caseId','paperProblem','useInCurrentModels', ...
    'strictNumericalValidation'});
writetable(scope, fullfile(outputDir, "validation_scope.csv"));

fig = figure("Color", "w", "Visible", "off");
plot(HOverH, lambdaReference, "ko-", ...
    "LineWidth", 1.4, "MarkerFaceColor", "k"); hold on;
plot(HOverH, lambdaPinho, "bs--", ...
    "LineWidth", 1.4, "MarkerFaceColor", "b");
plot(HOverH, lambdaDowell, "rd-.", ...
    "LineWidth", 1.4, "MarkerFaceColor", "r");
plot(HOverH, lambdaCabral, "^", ...
    "Color", [0.2 0.6 0.2], "LineWidth", 1.2, ...
    "MarkerFaceColor", [0.2 0.6 0.2]);
grid on; box on;
xlabel("H/h");
ylabel("\lambda_{cr}");
legend("Dominicis 和 Riso", "Pinho 正弦基", ...
    "修正的 Dowell–Airy", "Cabral 引用值", ...
    "Location", "northwest");
title("展向弯曲的各向同性 SSSS 曲板");
exportgraphics(fig, fullfile(outputDir, ...
    "critical_flutter_comparison.png"), "Resolution", 220);
close(fig);

% LCO 振幅由 Liu 等图 4(a) 数字化得到，读图不确定度约为
% +/-0.02（以 w/h 为单位）。
lambdaLco = [525; 550; 575; 600; 625; 650; 675; 700];
amplitudeFsi = [0.15; 0.34; 0.46; 0.56; 0.64; 0.72; 0.77; 0.83];
amplitudePinho = runPinhoLcoSweep( ...
    carrier, 1.25, 7, 3, lambdaLco);
lcoDifference = amplitudePinho-amplitudeFsi;
lcoDifferencePercent = 100*lcoDifference./amplitudeFsi;
lcoComparison = table(lambdaLco, amplitudeFsi, amplitudePinho, ...
    lcoDifference, lcoDifferencePercent);
writetable(lcoComparison, fullfile(outputDir, ...
    "lco_amplitude_comparison.csv"));

fig = figure("Color", "w", "Visible", "off");
plot(lambdaLco, amplitudeFsi, "rs-", ...
    "LineWidth", 1.4, "MarkerFaceColor", "r"); hold on;
plot(lambdaLco, amplitudePinho, "bo--", ...
    "LineWidth", 1.4, "MarkerFaceColor", "b");
grid on; box on;
xlabel("\lambda");
ylabel("LCO 振幅 w/h");
legend("Liu2026高保真FSI（数字化）", ...
    "Pinho + 一阶活塞", "Location", "northwest");
title("H/h=1.25 展向曲板");
exportgraphics(fig, fullfile(outputDir, ...
    "lco_amplitude_comparison.png"), "Resolution", 220);
close(fig);

disp(comparison(:, {'HOverH','lambdaReference','lambdaPinho', ...
    'errorPinhoPercent','lambdaDowell','errorDowellPercent'}));
disp(frequencyAudit);
disp(lcoComparison);
fprintf("\n结果已写入：%s\n", outputDir);

function carrier = referenceCarrier()
% deDominicis和Riso展向各向同性carrier（表2）。
carrier.domain.a = 1.0;
carrier.domain.b = 1.0;
carrier.material.h = 0.01;
carrier.material.E = 69.0e9;
carrier.material.nu = 0.25;
carrier.material.rho = 2500.0;
carrier.material.ABD = [];
end

function cfg = makePinhoCase(carrier, HOverH, mMax, nMax)
cfg = pinhoFlutterPanelConfig( ...
    "SSSS", HOverH, 100.0, mMax, nMax);
cfg.domain = carrier.domain;
cfg.material = carrier.material;

% 浅常数展向曲率。  附加垂直基准
% 是无关紧要的；负 Hy 遵循已使用的符号约定
% pinhoFlutterPanelConfig.
cfg.surface.kind = "parabolic";
cfg.surface.Hx = 0.0;
cfg.surface.Hy = -HOverH*cfg.material.h;
cfg.surface.Hxy = 0.0;

% 相同的试用空间和不动SSSS解释作为参考。
cfg.ritz.basis = "sine";
cfg.quad.nx = max(16, 2*mMax+4);
cfg.quad.ny = max(16, 2*nMax+4);
cfg.nonlinear.precomputeTensors = false;
cfg.nonlinear.kinematics = "marguerreVonKarman";

cfg.aero.Mach = 2.0;
cfg.aero.nondimDampingParameter = 0.01;
beta = sqrt(cfg.aero.Mach^2-1);
abd = makeABD(cfg.material);
cfg.aero.dynamicPressure = 100.0*abd.D(1, 1)*beta ...
    /(2*cfg.domain.a^3);
end

function amplitude = runPinhoLcoSweep( ...
        carrier, HOverH, mMax, nMax, lambdaValues)
%RUNPINHOLCOSWEEP 继续从高 lambda 到低 lambda 的稳定LCO 分支。
cfg = makePinhoCase(carrier, HOverH, mMax, nMax);
referenceModel = buildCurvedPanelModel(cfg);
baseModel = scalePinhoAerodynamics(referenceModel, 100.0);
qEquilibrium = zeros(baseModel.ndof, 1);
reducedBase = buildModalReducedModel( ...
    baseModel, qEquilibrium, 12, struct("modeFamily", "transverse"));

qPerturbation = zeros(baseModel.ndof, 1);
seedId = find(baseModel.basis.m == 2 ...
    & baseModel.basis.n == 1, 1);
qPerturbation(baseModel.dofs.w(seedId)) = ...
    0.01*carrier.material.h;
x = reducedBase.Phi.'*baseModel.M*qPerturbation;
xd = zeros(reducedBase.ndof, 1);

probe = evalSineBasis(baseModel.basis, ...
    0.75*carrier.domain.a, 0.5*carrier.domain.b);
descending = sort(lambdaValues(:), "descend");
amplitudeDescending = nan(size(descending));
for i = 1:numel(descending)
    lambda = descending(i);
    model = scalePinhoAerodynamics(referenceModel, lambda);
    reduced = reducedBase;
    reduced.source = model;
    reduced.K = reduced.Phi.' ...
        *(internalTangent(model, qEquilibrium)+model.Ka) ...
        * reduced.Phi;
    reduced.C = reduced.Phi.'*(model.Cs+model.Ca)*reduced.Phi;
    reduced.r0 = reduced.Phi.' ...
        *(internalForce(model, qEquilibrium)-model.Fstatic);

    response = simulateModalResponse( ...
        reduced, [0.0, 0.5], [x; xd], 2.0e-5);
    wProbe = response.q(:, model.dofs.w)*probe.w.phi(:);
    tail = response.t >= 0.35;
    amplitudeDescending(i) = 0.5 ...
        *(max(wProbe(tail))-min(wProbe(tail))) ...
        /carrier.material.h;
    x = response.x(end, :).';
    xd = response.xd(end, :).';
    fprintf("LCO lambda=%g: Pinho 振幅 w/h=%.6f\n", ...
        lambda, amplitudeDescending(i));
end

[~, location] = ismember(lambdaValues(:), descending);
amplitude = amplitudeDescending(location);
end
