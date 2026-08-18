%% 按固定证据顺序验证Dowell-Airy和Pinho模型
% 1.Anderson(1962)方形CCCC流向-曲板。
% 2.普通平SSSS数学极限。
% 3. NASA TN D-1600曲板4（横流曲率，高H/h）。
% 4. 边界层和完整气缸测试的明确能力审核。
%
% 没有使用实验值来调整模型参数。  数量
% 从图中读取的数据被标记为数字化/近似值。  该脚本使用
% 仅横向惯性与 von Kármán/Dowell 比较
% 方程。  设置runAllWindows=true来替换首次出现的搜索
% 通过从 lambda=0 到 2000 的完整采样窗口扫描。

clear; close all; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

runAllWindows = false;
outputDir = fullfile(projectRoot, "results", ...
    "real_experiment_validation");
if ~isfolder(outputDir)
    mkdir(outputDir);
end

search.lambdaMin = 0.0;
search.lambdaMax = 2000.0;
search.scanStep = 20.0;
search.tolerance = 1.0;
search.boundaryTolerance = 1.0;
search.maxBisections = 10;
search.stabilityTolerance = 1.0e-7;
search.staticTolerance = 1.0e-8;
search.inplaneInertia = "neglect";

flat = validateFlatSsss(search, runAllWindows);
anderson = validateAnderson(search, runAllWindows);
[nasa, nasaSensitivity] = validateNasaD1600(search, runAllWindows);
capability = capabilityAudit();

writetable(flat, fullfile(outputDir, "flat_ssss_limit.csv"));
writetable(anderson, fullfile(outputDir, "anderson1962_cccc.csv"));
writetable(nasa, fullfile(outputDir, "nasa_d1600_panel4.csv"));
writetable(nasaSensitivity, ...
    fullfile(outputDir, "nasa_d1600_pressure_sensitivity.csv"));
writetable(capability, fullfile(outputDir, "capability_audit.csv"));

disp(flat);
disp(anderson);
disp(nasa);
disp(nasaSensitivity);
disp(capability);
fprintf("结果已写入：%s\n", outputDir);

function result = validateFlatSsss(search, runAllWindows)
% 共同理想SSSS平板基准，不是直接实验。
lambdaReference = 515.0;

dowellCfg = defaultPinhoDowellConfig();
dowellCfg.streamwiseModes = 8;
dowellCfg.spanwiseModes = 1:3;
dowellCfg.gammaX = 0.0;
dowellCfg.gammaY = 0.0;
dowellCfg.lambda = 100.0;
dowellCfg.muOverM = 0.01;
dowellCfg.staticPressure = 0.0;
dowellCfg.acceptanceArithmetic = "critical";
dowellModel = buildPinhoDowellRitzModel(dowellCfg);
if runAllWindows
    scan = scanPinhoDowellFlutterWindows(dowellModel, search);
    dowellLambda = firstWindowStart(scan);
else
    critical = findPinhoDowellCriticalLambda(dowellModel, search);
    dowellLambda = critical.lambda;
end

pinhoCfg = pinhoFlutterPanelConfig("SSSS", 0.0, 100.0, 6, 4);
pinhoCfg.aero.nondimDampingParameter = 0.01;
pinhoModel = buildCurvedPanelModel(pinhoCfg);
if runAllWindows
    scan = scanPinhoFlutterWindows(pinhoModel, search);
    pinhoLambda = firstWindowStart(scan);
else
    critical = findPinhoFlutterCriticalLambda(pinhoModel, search);
    pinhoLambda = critical.lambda;
end

model = ["Dowell-Airy"; "Pinho-enriched"];
boundary = repmat("SSSS", 2, 1);
comparisonClass = repmat("数学平坦极限", 2, 1);
lambdaRef = repmat(lambdaReference, 2, 1);
lambdaModel = [dowellLambda; pinhoLambda];
errorPercent = 100.0*(lambdaModel-lambdaRef)./lambdaRef;
status = repmat("comparable", 2, 1);
result = table(model, boundary, comparisonClass, lambdaRef, ...
    lambdaModel, errorPercent, status);
end

function result = validateAnderson(search, runAllWindows)
% Anderson的四个方形焊接CCCC弹簧黄铜曲板。
HOverH = [0.0; 7.9; 14.6; 22.5];
massRatio = [0.40; 0.13; 0.13; 0.11];
thicknessIn = [0.0082; 0.0076; 0.0082; 0.0077];
lambdaExperiment = [1600; 675; 550; 550];
frequencyExperimentHz = [84; 109; 82; 105];
Mach = 2.81;

nCase = numel(HOverH);
lambdaModel = nan(nCase, 1);
frequencyModelHz = nan(nCase, 1);
dominantM = nan(nCase, 1);
dominantN = nan(nCase, 1);
windowCount = nan(nCase, 1);

for k = 1:nCase
    cfg = andersonConfig(HOverH(k), massRatio(k), ...
        thicknessIn(k), Mach);
    model = buildCurvedPanelModel(cfg);
    if runAllWindows
        scan = scanPinhoFlutterWindows(model, search);
        lambdaModel(k) = firstWindowStart(scan);
        windowCount(k) = height(scan.windows);
        if isfinite(lambdaModel(k))
            critical = stabilityAtFirstWindow(model, scan, search);
        else
            continue;
        end
    else
        critical = findPinhoFlutterCriticalLambda(model, search);
        lambdaModel(k) = critical.lambda;
    end
    frequencyModelHz(k) = abs(imag( ...
        critical.stability.leadingEigenvalue))/(2.0*pi);
    dominantM(k) = critical.dominantWM;
    dominantN(k) = critical.dominantWN;
end

lambdaErrorPercent = ...
    100.0*(lambdaModel-lambdaExperiment)./lambdaExperiment;
frequencyErrorPercent = 100.0*( ...
    frequencyModelHz-frequencyExperimentHz)./frequencyExperimentHz;
model = repmat("Pinho-enriched", nCase, 1);
boundary = repmat("CCCC", nCase, 1);
comparisonClass = repmat("直接几何/理想CCCC", nCase, 1);
sourceQuality = repmat( ...
    "从Amirzadegan-Dowell数字化的lambda 图9", nCase, 1);
order = repmat("10x3（两个对称和一个反对称展向函数）", ...
    nCase, 1);
result = table(model, boundary, comparisonClass, HOverH, massRatio, ...
    thicknessIn, lambdaExperiment, lambdaModel, lambdaErrorPercent, ...
    frequencyExperimentHz, frequencyModelHz, frequencyErrorPercent, ...
    dominantM, dominantN, windowCount, order, sourceQuality);
end

function cfg = andersonConfig(HOverH, massRatio, thicknessIn, Mach)
inch = 0.0254;
cfg = pinhoFlutterPanelConfig("CCCC", HOverH, 100.0, 10, 3);
cfg.domain.a = 9.0*inch;
cfg.domain.b = cfg.domain.a;
cfg.material.h = thicknessIn*inch;
% 采用标称半硬弹壳黄铜/弹簧黄铜材料参数。无量纲动压 lambda 不依赖
% E 和 rho，但有量纲频率会随二者变化。
cfg.material.E = 103.4e9;
cfg.material.nu = 0.33;
cfg.material.rho = 8530.0;
cfg.material.ABD = [];
if HOverH == 0.0
    cfg.surface.kind = "flat";
else
    cfg.surface.kind = "parabolic";
    cfg.surface.Hx = -HOverH*cfg.material.h;
    cfg.surface.Hy = 0.0;
    cfg.surface.Hxy = 0.0;
end
cfg.aero.Mach = Mach;
beta = sqrt(Mach^2-1.0);
pistonFactor = (Mach^2-2.0)/(Mach^2-1.0);
cfg.aero.nondimDampingParameter = ...
    massRatio/beta*pistonFactor^2;
abd = makeABD(cfg.material);
cfg.aero.dynamicPressure = 100.0*abd.D(1, 1)*beta ...
    /(2.0*cfg.domain.a^3);
cfg.loads.pressure = 0.0;
cfg.structural.zeta = 0.0;
end

function [result, sensitivity] = ...
    validateNasaD1600(search, runAllWindows)
% NASA TN D-1600 曲板 4. 实验采用铆接钢角边
% 框架，所以理想的CCCC和SSSS分别报告，不
% 视为同一边界。
inch = 0.0254;
psf = 47.88025898;
a = 7.875*inch;
b = 22.125*inch;
h = 0.020*inch;
radius = 48.0*inch;
young = 16.0e6*6894.757293168;
nu = 0.30;
density = 4430.0;
Mach = 1.72;
qExperiment = 1599.0*psf;
pressureDifference = 66.0*psf;

beta = sqrt(Mach^2-1.0);
D = young*h^3/(12.0*(1.0-nu^2));
lambdaExperiment = 2.0*qExperiment*a^3/(D*beta);
rise = radius-sqrt(radius^2-(b/2.0)^2);
HOverH = rise/h;

% 目前该报告并未列出隧道静态温度。
% T=220 K 仅用于活塞阻尼；对lambda_cr的影响是
% 与压力和边界条件的影响相比较小。
staticPressure = qExperiment/(0.7*Mach^2);
airDensity = staticPressure/(287.05*220.0);
massRatio = airDensity*a/(density*h);
pistonFactor = (Mach^2-2.0)/(Mach^2-1.0);
Ca = massRatio/beta*pistonFactor^2;

[pinhoPressurized, pinhoZero] = nasaPinhoCases( ...
    a, b, h, radius, young, nu, density, Mach, Ca, ...
    pressureDifference, search, runAllWindows);
dowell = nasaDowellCase(a, b, h, radius, young, nu, density, ...
    Mach, Ca, pressureDifference, search, runAllWindows);

model = ["Pinho-enriched"; "Dowell-Airy"];
boundary = ["理想的 CCCC 铆接框架的近似值"; ...
    "SSSS 边界代理"];
comparisonClass = ["直接几何，理想化边界"; ...
    "不是直接的边界匹配"];
lambdaModel = [pinhoPressurized.lambda; dowell.lambda];
qModelPsf = [pinhoPressurized.q/psf; dowell.q/psf];
frequencyModelHz = [pinhoPressurized.frequencyHz; ...
    dowell.frequencyHz];
lambdaErrorPercent = ...
    100.0*(lambdaModel-lambdaExperiment)./lambdaExperiment;
qErrorPercent = 100.0*(qModelPsf-1599.0)/1599.0;
frequencyExperimentHz = repmat(160.0, 2, 1);
frequencyErrorPercent = 100.0*( ...
    frequencyModelHz-frequencyExperimentHz)./frequencyExperimentHz;
pressureDifferencePsf = repmat(66.0, 2, 1);
HOverHColumn = repmat(HOverH, 2, 1);
lambdaExperimentColumn = repmat(lambdaExperiment, 2, 1);
qExperimentPsf = repmat(1599.0, 2, 1);
order = ["6x5"; "8x4"];
status = ["具有边界/材料警告的定量"; ...
    "仅作定性比较：横向边界条件不匹配"];
result = table(model, boundary, comparisonClass, HOverHColumn, ...
    pressureDifferencePsf, lambdaExperimentColumn, lambdaModel, ...
    lambdaErrorPercent, qExperimentPsf, qModelPsf, qErrorPercent, ...
    frequencyExperimentHz, frequencyModelHz, ...
    frequencyErrorPercent, order, status);

caseName = ["向外 +66 psf"; "零压力"; ...
    "相反符号 -66 psf"];
lambdaModel = [pinhoPressurized.lambda; pinhoZero.lambda; ...
    pinhoPressurized.oppositeLambda];
qModelPsf = [pinhoPressurized.q; pinhoZero.q; ...
    pinhoPressurized.oppositeQ]/psf;
frequencyModelHz = [pinhoPressurized.frequencyHz; ...
    pinhoZero.frequencyHz; pinhoPressurized.oppositeFrequencyHz];
sensitivity = table(caseName, lambdaModel, qModelPsf, ...
    frequencyModelHz);
end

function [pressurized, zeroPressure] = nasaPinhoCases( ...
    a, b, h, radius, young, nu, density, Mach, Ca, pressure, ...
    search, runAllWindows)
loads = [pressure, 0.0, -pressure];
one = repmat(struct(), 3, 1);
for k = 1:3
    cfg = pinhoFlutterPanelConfig("CCCC", 0.0, 100.0, 6, 5);
    cfg.domain.a = a;
    cfg.domain.b = b;
    cfg.material.h = h;
    cfg.material.E = young;
    cfg.material.nu = nu;
    cfg.material.rho = density;
    cfg.material.ABD = [];
    cfg.surface.kind = "cylindrical";
    cfg.surface.axis = "xi2";
    cfg.surface.radius = -radius;
    cfg.aero.Mach = Mach;
    cfg.aero.nondimDampingParameter = Ca;
    beta = sqrt(Mach^2-1.0);
    abd = makeABD(cfg.material);
    cfg.aero.dynamicPressure = 100.0*abd.D(1, 1)*beta ...
        /(2.0*a^3);
    cfg.loads.pressure = loads(k);
    model = buildCurvedPanelModel(cfg);
    critical = firstCritical(model, search, runAllWindows);
    one(k).lambda = critical.lambda;
    one(k).q = critical.lambda*abd.D(1, 1)*beta/(2.0*a^3);
    one(k).frequencyHz = abs(imag( ...
        critical.stability.leadingEigenvalue))/(2.0*pi);
end
pressurized = one(1);
pressurized.oppositeLambda = one(3).lambda;
pressurized.oppositeQ = one(3).q;
pressurized.oppositeFrequencyHz = one(3).frequencyHz;
zeroPressure = one(2);
end

function out = nasaDowellCase(a, b, h, radius, young, nu, density, ...
    Mach, Ca, pressure, search, runAllWindows)
beta = sqrt(Mach^2-1.0);
D = young*h^3/(12.0*(1.0-nu^2));
cfg = defaultPinhoDowellConfig();
cfg.nu = nu;
cfg.streamwiseModes = 8;
cfg.spanwiseModes = 1:4;
cfg.aspectAB = a/b;
cfg.gammaX = 0.0;
cfg.gammaY = a^2/(radius*h);
cfg.lambda = 100.0;
cfg.muOverM = Ca;
cfg.inplaneCondition = "restrained";
cfg.staticPressure = pressure*a^4/(D*h);
cfg.structuralDamping = 0.0;
cfg.acceptanceArithmetic = "critical";
model = buildPinhoDowellRitzModel(cfg);
if runAllWindows
    scan = scanPinhoDowellFlutterWindows(model, search);
    lambda = firstWindowStart(scan);
    critical = findPinhoDowellCriticalLambda(model, search);
else
    critical = findPinhoDowellCriticalLambda(model, search);
    lambda = critical.lambda;
end
timeScale = a^2*sqrt(density*h/D);
out.lambda = lambda;
out.q = lambda*D*beta/(2.0*a^3);
out.frequencyHz = abs(imag( ...
    critical.stability.leadingEigenvalue))/(2.0*pi*timeScale);
end

function critical = firstCritical(model, search, runAllWindows)
if runAllWindows
    scan = scanPinhoFlutterWindows(model, search);
    critical = stabilityAtFirstWindow(model, scan, search);
else
    critical = findPinhoFlutterCriticalLambda(model, search);
end
end

function critical = stabilityAtFirstWindow(model, scan, search)
lambda = firstWindowStart(scan);
if ~isfinite(lambda)
    error("validate_real_experimental_panels:noWindow", ...
        "在要求的区间内没有找到颤振区间。");
end
localSearch = search;
localSearch.lambdaMin = max(0.0, lambda-search.scanStep);
localSearch.lambdaMax = min(search.lambdaMax, lambda+search.scanStep);
critical = findPinhoFlutterCriticalLambda(model, localSearch);
end

function lambda = firstWindowStart(scan)
if isempty(scan.windows)
    lambda = NaN;
else
    lambda = scan.windows.lambdaStart(1);
end
end

function result = capabilityAudit()
testFamily = [ ...
    "松崎小林完整圆柱体"; ...
    "具有测量的湍流边界层的平板/曲板"];
requiredFeature = [ ...
    "周期性周向基函数和闭壳膜模态"; ...
    "边界层感知非定常空气动力算子"];
dowellStatus = [ ...
    "不受矩形简支正弦基支持"; ...
    "不受一阶活塞理论支持"];
pinhoStatus = [ ...
    "不受开放曲板 C/S/F/R 富集基函数的支持"; ...
    "不受一阶活塞理论支持"];
validationDecision = repmat( ...
    "在能力实现之前不要进行数字比较", 2, 1);
result = table(testFamily, requiredFeature, dowellStatus, ...
    pinhoStatus, validationDecision);
end
