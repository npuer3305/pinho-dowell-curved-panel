%% 针对Dominicis--Riso和Liu进行干固有频率验证
% 这里仅比较结构自由振动数据。  LCO 占主导地位
% Liu等中的频率图 4 中的带通滤波器频率
% de Dominicis--Riso 表8为气动弹性响应频率，非干态
% 一致频率，并被故意排除。

clear; close all; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));
outputDir = fullfile(projectRoot, "results", ...
    "liu_dedominicis_natural_frequencies");
if ~isfolder(outputDir)
    mkdir(outputDir);
end

%% 1. de Dominicis和Riso (2024)，表5：各向同性SSSS平板
isoSSSS = baseFlatConfig("SSSS", "navier", 3);
isoSSSS.domain.a = 2.438;
isoSSSS.domain.b = 2.438;
isoSSSS.material.h = isoSSSS.domain.a/100;
isoSSSS.material.E = 69.0e9;
isoSSSS.material.nu = 0.25;
isoSSSS.material.rho = 2500.0;
isoSSSS.material.ABD = [];
isoSSSS.quad.nx = 16;
isoSSSS.quad.ny = 16;

isoSsssModes = ["f11"; "f12"; "f21"; "f22"; "f31"; "f13"];
isoSsssReference = [20.183; 50.458; 50.458; 80.733; 100.917; 100.917];
isoSsssPaperRR = [20.183; 50.458; 50.458; 80.733; 100.917; 100.917];
isoSsssPinho = drySpectrumHz(isoSSSS, "retain", 6);
deDominicisIsoSsss = comparisonTable( ...
    repmat("de Dominicis--Riso 表5", 6, 1), ...
    repmat("各向同性 SSSS 平板", 6, 1), isoSsssModes, ...
    isoSsssReference, isoSsssPaperRR, isoSsssPinho);

%% 2. de Dominicis和Riso (2024)，表5：各向同性CCCC平板
isoCCCC = baseFlatConfig("CCCC", "enrichedCosine", 6);
isoCCCC.domain.a = 0.500;
isoCCCC.domain.b = 0.500;
isoCCCC.material.h = isoCCCC.domain.a/250;
isoCCCC.material.E = 73.0e9;
isoCCCC.material.nu = 0.30;
isoCCCC.material.rho = 2700.0;
isoCCCC.material.ABD = [];

isoCcccModes = ["f11"; "f12"; "f21"; "f22"; "f31"; "f13"];
isoCcccReference = [72.750; 148.160; 148.160; 216.860; 265.580; 266.940];
isoCcccPaperRR = [72.336; 147.767; 147.767; 218.353; 266.635; 267.712];
isoCcccPinho = drySpectrumHz(isoCCCC, "retain", 6);
deDominicisIsoCccc = comparisonTable( ...
    repmat("de Dominicis--Riso 表5 FEM", 6, 1), ...
    repmat("各向同性 CCCC 平板", 6, 1), isoCcccModes, ...
    isoCcccReference, isoCcccPaperRR, isoCcccPinho);

%% 3. de Dominicis和Riso (2024)，表5：复合材料SSSS平板
compSSSS = baseFlatConfig("SSSS", "navier", 4);
compSSSS.domain.a = 0.305;
compSSSS.domain.b = 0.305;
compSSSS.material.h = compSSSS.domain.a/100;
compSSSS.material.rho = 2765.6;
compSSSS.material.ABD = laminateABD(206.85e9, 206.85e9/40, ...
    206.85e9/80, 0.25, compSSSS.material.h, [0, 90, 0]);

compSsssModes = ["f11"; "f12"; "f13"; "f21"; "f22"; "f14"];
compSsssReference = [134.273; 188.972; 325.127; 510.125; 534.190; 537.413];
compSsssPaperRR = [134.273; 190.610; 327.666; 510.735; 537.091; 540.297];
compSsssPinho = drySpectrumHz(compSSSS, "retain", 6);
deDominicisCompSsss = comparisonTable( ...
    repmat("de Dominicis--Riso 表5分析", 6, 1), ...
    repmat("复合材料 SSSS 平 [0/90/0]", 6, 1), compSsssModes, ...
    compSsssReference, compSsssPaperRR, compSsssPinho);

%% 4. de Dominicis和Riso (2024)，表5：复合材料CCCC平板
compCCCC = baseFlatConfig("CCCC", "enrichedCosine", 10);
compCCCC.domain.a = 0.250;
compCCCC.domain.b = 0.250;
compCCCC.material.h = compCCCC.domain.a/118;
compCCCC.material.rho = 1446.2;
compCCCC.material.ABD = laminateABD(132.0e9, 5.35e9, 2.79e9, ...
    0.29, compCCCC.material.h, [0, 90, 45, 90, 90, 45, 90, 0]);

compCcccModes = ["f11"; "f12"; "f21"; "f22"];
compCcccReference = [342.520; 634.360; 766.520; 961.620];
compCcccPaperRR = [344.330; 640.193; 775.206; 973.548];
compCcccPinhoAll = drySpectrumHz(compCCCC, "retain", 6);
compCcccPinho = compCcccPinhoAll(1:4);
deDominicisCompCccc = comparisonTable( ...
    repmat("de Dominicis--Riso 表5 FEM", 4, 1), ...
    repmat("八层复合材料 CCCC 平板", 4, 1), compCcccModes, ...
    compCcccReference, compCcccPaperRR, compCcccPinho);

deDominicis = [deDominicisIsoSsss; deDominicisIsoCccc; ...
    deDominicisCompSsss; deDominicisCompCccc];
writetable(deDominicis, fullfile(outputDir, ...
    "dedominicis_table5_pinho_comparison.csv"));

%% 5. Liu等。 (2026)，表 1：弯曲层压圆柱板
% Liu定义omegaBar=omega*a^2*sqrt(rho/E2)/h。  选取a=1，h=0.01，
% rho=E2=1 使得维度载体特别简单，同时保留
% 正是论文中的 a/h=100 和刚度比。
radiusOverA = [1000; 10; 5; 4];
HOverH = [0; 1.2508; 2.5063; 3.1373];
liuReference2Ply = [9.687; 11.831; 16.668; 19.509];
liuReference3Ply = [15.183; 16.625; 20.332; 22.709];
liuPresent2Ply = [9.6852; 11.8416; 16.7170; 19.5917];
liuPresent3Ply = [15.1613; 16.6087; 20.3409; 22.7405];
orders = [4, 6, 8];
liuRows = table();

for plyCase = 1:2
    if plyCase == 1
        stacking = [0, 90];
        layupLabel = "[0/90]";
        reference = liuReference2Ply;
        paperPresent = liuPresent2Ply;
    else
        stacking = [0, 90, 0];
        layupLabel = "[0/90/0]";
        reference = liuReference3Ply;
        paperPresent = liuPresent3Ply;
    end

    for curvatureId = 1:numel(radiusOverA)
        for orderId = 1:numel(orders)
            order = orders(orderId);
            % Reddy 的精确简支壳解使用
            % 场相容Navier奇偶校验
            % u=cos(m*pi*x/a)sin(n*pi*y/b),
            % v=sin(m*pi*x/a)cos(n*pi*y/b),
            % w=sin(m*pi*x/a)sin(n*pi*y/b)。
            % 在边界项中，xi2 边缘上的 u 为零，v 为零
            % 在 xi1 边缘上。  这与不动的正常情况不同
            % SSSS Dowell/Azzouz 颤振载体使用的约定。
            cfg = baseFlatConfig("SSSS", "enrichedCosine", order);
            cfg.ritz.boundary = reddySimplySupportedBoundary( ...
                cfg.ritz.boundary);
            cfg.domain.a = 1.0;
            cfg.domain.b = 1.0;
            cfg.material.h = 0.01;
            cfg.material.rho = 1.0;
            cfg.material.ABD = laminateABD(25.0, 1.0, 0.5, 0.25, ...
                cfg.material.h, stacking);
            cfg.quad.nx = max(20, 2*order+6);
            cfg.quad.ny = max(20, 2*order+6);
            if radiusOverA(curvatureId) >= 1000
                % Liu 将 R/a=1000 标记为近似平坦。  保留
                % 指定有限半径，而不是默默地将其替换为
                % 一块完全平坦的盘子。
                cfg.surface.kind = "cylindrical";
            else
                cfg.surface.kind = "cylindrical";
            end
            cfg.surface.axis = "xi1";
            cfg.surface.radius = radiusOverA(curvatureId)*cfg.domain.a;

            omega = drySpectrumRad(cfg, "retain", 1);
            omegaBar = omega(1)*cfg.domain.a^2 ...
                *sqrt(cfg.material.rho/1.0)/cfg.material.h;
            errorVsReddyPercent = 100*(omegaBar/reference(curvatureId)-1);
            errorVsLiuPercent = 100*(omegaBar/paperPresent(curvatureId)-1);
            one = table(layupLabel, radiusOverA(curvatureId), ...
                HOverH(curvatureId), order, reference(curvatureId), ...
                paperPresent(curvatureId), omegaBar, ...
                errorVsReddyPercent, errorVsLiuPercent, ...
                'VariableNames', {'layup','radiusOverA','HOverH', ...
                'ritzOrder','ReddyOmegaBar','LiuPresentOmegaBar', ...
                'PinhoOmegaBar','errorVsReddyPercent', ...
                'errorVsLiuPercent'});
            liuRows = [liuRows; one]; %#ok<AGROW>
        end
    end
end

writetable(liuRows, fullfile(outputDir, ...
    "liu_table1_pinho_convergence.csv"));
liuFinal = liuRows(liuRows.ritzOrder == max(orders), :);
writetable(liuFinal, fullfile(outputDir, ...
    "liu_table1_pinho_comparison.csv"));

%% 控制台摘要和验收诊断
fprintf("\nde Dominicis--Riso (2024)，表5：\n");
disp(deDominicis);
fprintf("各算例的最大绝对误差:\n");
groups = groupsummary(deDominicis, "case", "max", "absoluteErrorPercent");
disp(groups(:, {'case','max_absoluteErrorPercent'}));

fprintf("\n刘等人(2026)，表1，收敛的 %d×%d Ritz 基函数:\n", ...
    max(orders), max(orders));
disp(liuFinal);
fprintf("Liu最大绝对误差：%.4f %%\n", ...
    max(abs(liuFinal.errorVsLiuPercent)));
fprintf("结果已写入：%s\n", outputDir);

function cfg = baseFlatConfig(boundary, basisKind, order)
cfg = pinhoFlutterPanelConfig(boundary, 0.0, 0.0, order, order);
cfg.surface.kind = "flat";
cfg.ritz.basis = basisKind;
cfg.aero.enabled = false;
cfg.structural.zeta = 0.0;
cfg.loads.pressure = 0.0;
cfg.loads.thermalResultants = [0.0; 0.0; 0.0];
cfg.nonlinear.precomputeTensors = false;
cfg.nonlinear.kinematics = "marguerreVonKarman";
cfg.quad.nx = max(16, 2*order+4);
cfg.quad.ny = max(16, 2*order+4);
end

function frequencyHz = drySpectrumHz(cfg, inplaneInertia, count)
omega = drySpectrumRad(cfg, inplaneInertia, count);
frequencyHz = omega/(2*pi);
end

function omega = drySpectrumRad(cfg, inplaneInertia, count)
model = buildCurvedPanelModel(cfg);
options.inplaneInertia = inplaneInertia;
[~, ~, ~, reduction] = linearStateMatrixAt( ...
    model, zeros(model.ndof, 1), options);
values = eig(reduction.K, reduction.M, "vector");
tolerance = 1.0e-8*max(1.0, max(abs(real(values)), [], "omitnan"));
valid = isfinite(values) & real(values) > 0.0 ...
    & abs(imag(values)) <= tolerance;
omega = sqrt(sort(real(values(valid))));
if numel(omega) < count
    error("validateNaturalFrequencies:modeCount", ...
        "仅发现%d正实模； %d 已请求。", ...
        numel(omega), count);
end
omega = omega(1:count);
end

function result = comparisonTable(source, caseName, mode, externalReferenceHz, ...
        paperRRHz, pinhoHz)
errorVsExternalHz = pinhoHz-externalReferenceHz;
errorVsExternalPercent = 100*errorVsExternalHz./externalReferenceHz;
errorVsPaperRRHz = pinhoHz-paperRRHz;
errorVsPaperRRPercent = 100*errorVsPaperRRHz./paperRRHz;
absoluteErrorPercent = abs(errorVsPaperRRPercent);
result = table(source, caseName, mode, externalReferenceHz, paperRRHz, ...
    pinhoHz, errorVsExternalHz, errorVsExternalPercent, ...
    errorVsPaperRRHz, errorVsPaperRRPercent, absoluteErrorPercent, ...
    'VariableNames', {'source','case','mode','externalReferenceHz', ...
    'paperRRHz','PinhoHz','errorVsExternalHz','errorVsExternalPercent', ...
    'errorVsPaperRRHz','errorVsPaperRRPercent','absoluteErrorPercent'});
end

function boundary = reddySimplySupportedBoundary(boundary)
%REDDYSIMPLYSUPPORTEDBOUNDARY Reddy 壳解采用的 Navier 奇偶性约束。
boundary.u.xi1 = ["F", "F"];
boundary.u.xi2 = ["S", "S"];
boundary.v.xi1 = ["S", "S"];
boundary.v.xi2 = ["F", "F"];
boundary.w.xi1 = ["S", "S"];
boundary.w.xi2 = ["S", "S"];
end

function ABD = laminateABD(E1, E2, G12, nu12, h, anglesDeg)
%LAMINATEABD 工程剪切 Voigt 形式的经典层压ABD。
nu21 = nu12*E2/E1;
denom = 1-nu12*nu21;
Q11 = E1/denom;
Q22 = E2/denom;
Q12 = nu12*E2/denom;
Q66 = G12;

nPly = numel(anglesDeg);
z = linspace(-h/2, h/2, nPly+1);
A = zeros(3, 3);
B = zeros(3, 3);
D = zeros(3, 3);
for ply = 1:nPly
    theta = deg2rad(anglesDeg(ply));
    m = cos(theta);
    n = sin(theta);
    Qbar11 = Q11*m^4 + 2*(Q12+2*Q66)*m^2*n^2 + Q22*n^4;
    Qbar22 = Q11*n^4 + 2*(Q12+2*Q66)*m^2*n^2 + Q22*m^4;
    Qbar12 = (Q11+Q22-4*Q66)*m^2*n^2 + Q12*(m^4+n^4);
    Qbar16 = (Q11-Q12-2*Q66)*m^3*n ...
        -(Q22-Q12-2*Q66)*m*n^3;
    Qbar26 = (Q11-Q12-2*Q66)*m*n^3 ...
        -(Q22-Q12-2*Q66)*m^3*n;
    Qbar66 = (Q11+Q22-2*Q12-2*Q66)*m^2*n^2 ...
        + Q66*(m^4+n^4);
    Qbar = [Qbar11, Qbar12, Qbar16; ...
            Qbar12, Qbar22, Qbar26; ...
            Qbar16, Qbar26, Qbar66];
    z0 = z(ply);
    z1 = z(ply+1);
    A = A + Qbar*(z1-z0);
    B = B + 0.5*Qbar*(z1^2-z0^2);
    D = D + (1/3)*Qbar*(z1^3-z0^3);
end
ABD = [A, B; B, D];
end
