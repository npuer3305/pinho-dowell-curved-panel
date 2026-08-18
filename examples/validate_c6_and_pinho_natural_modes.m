%% Modewise C.6 身份和Pinho自然模态干频审计
% 该脚本分离了两个不同的问题：
% 1. 修正后的Dowell实现是否重现Azzouz 式 (C.6)？
% 2. 将最终Pinho坐标更改为干态固有模态是否会改善
% 与Anderson测量的干态频率一致吗？
%
% 第二个问题的答案必须仔细解释。  一个
% 完整的自然模态转换保留了父项Ritz
% 准确地表示特征值。  另外，Anderson发表了节点模态
% 草图而不是数值振型坐标，所以实验
% 下面的比较是频率升序比较，而不是MAC
% 匹配模态比较。

clear; close all; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));
outputDir = fullfile(projectRoot, "results", ...
    "two_model_dry_frequencies");
if ~isfolder(outputDir)
    mkdir(outputDir);
end

%% 1. 更正了Dowell代码与Azzouz附录方程。 （C.6）
inch = 0.0254;
carrier.a = 12.0*inch;
carrier.b = carrier.a;
carrier.h = 0.04*inch;
carrier.E = 71.0e9;
carrier.nu = 0.30;
carrier.rho = 2700.0;

cfg = defaultPinhoDowellConfig();
cfg.nu = carrier.nu;
cfg.streamwiseModes = 4;
cfg.spanwiseModes = 1:3;
cfg.aspectAB = carrier.a/carrier.b;
cfg.gammaX = 8.0;
cfg.gammaY = 0.0;
cfg.lambda = 0.0;
cfg.muOverM = 0.0;
cfg.inplaneCondition = "free";
cfg.staticPressure = 0.0;
cfg.structuralDamping = 0.0;
cfg.acceptanceArithmetic = "critical";

model = buildPinhoDowellRitzModel(cfg);
J = pinhoDowellRitzJacobian( ...
    model, zeros(model.modeCount, 1), 0.0);
m = model.modeM;
n = model.modeQ;
aspect = cfg.aspectAB;
denominator = m.^2 + (aspect*n).^2;
curvatureMix = m.^2*cfg.gammaY ...
    + n.^2*cfg.gammaX*aspect^2;
c6OmegaSquared = pi^4*denominator.^2 ...
    + 12.0*(1.0-cfg.nu^2) ...
    .*curvatureMix.^2./denominator.^2;
codeOmegaSquared = -diag(J);
c6Omega = sqrt(c6OmegaSquared);
codeOmega = sqrt(codeOmegaSquared);
timeScale = carrier.a^2*sqrt( ...
    carrier.rho*carrier.h/dryBendingStiffness(carrier));
c6Hz = c6Omega/(2.0*pi*timeScale);
codeHz = codeOmega/(2.0*pi*timeScale);
absoluteErrorOmegaSquared = codeOmegaSquared-c6OmegaSquared;
relativeErrorOmegaSquared = absoluteErrorOmegaSquared ...
    ./c6OmegaSquared;
absoluteErrorHz = codeHz-c6Hz;
relativeErrorHz = absoluteErrorHz./c6Hz;

c6Comparison = table(m, n, c6OmegaSquared, codeOmegaSquared, ...
    absoluteErrorOmegaSquared, relativeErrorOmegaSquared, ...
    c6Omega, codeOmega, c6Hz, codeHz, absoluteErrorHz, ...
    relativeErrorHz, 'VariableNames', {'m','n', ...
    'C6OmegaSquared','codeOmegaSquared', ...
    'absoluteErrorOmegaSquared','relativeErrorOmegaSquared', ...
    'C6Omega','codeOmega','C6Hz','codeHz', ...
    'absoluteErrorHz','relativeErrorHz'});
c6Comparison = sortrows(c6Comparison, {'m','n'});
writetable(c6Comparison, fullfile(outputDir, ...
    "dowell_azzouz_C6_modewise_comparison.csv"));

c6MaximumRelativeError = max(abs(relativeErrorOmegaSquared));
c6OffDiagonalError = norm(J-diag(diag(J)), inf) ...
    /max(norm(diag(diag(J)), inf), realmin);
assert(c6MaximumRelativeError < 1.0e-13);
assert(c6OffDiagonalError < 1.0e-13);

%% 2. 完整Pinho干态固有模态与Anderson（1963）
HOverH = [0.0; 7.9; 14.6; 22.5];
thicknessIn = [0.0082; 0.0076; 0.0082; 0.0077];
radiusIn = [Inf; 160.75; 86.60; 56.34];
measured = { ...
    [37.0, 45.3, 59.2, 88.6], ...
    [49.2, 76.8, 86.2, 88.4, 116, 121, 127, 130, 155], ...
    [85, 96, 136, 148, 152, 157, 196, 202, 210], ...
    [113, 115, 172, 182, 208, 209, 232, 240, 257]};

fullParentMMax = 10;
fullParentNMax = 5;
andersonComparison = table();
andersonSummary = table();
for caseId = 1:numel(HOverH)
    cfg = andersonDryConfig(HOverH(caseId), thicknessIn(caseId), ...
        radiusIn(caseId), fullParentMMax, fullParentNMax);
    model = buildCurvedPanelModel(cfg);
    measuredHz = measured{caseId}(:);
    modeCount = numel(measuredHz);
    modalBasis = buildPinhoVibrationModeBasis( ...
        model, modeCount, struct());
    pinhoHz = modalBasis.frequencyHz(:);
    parentRitzHz = positiveDryFrequencies( ...
        modalBasis.dryReduction.K, modalBasis.dryReduction.M);
    parentRitzHz = parentRitzHz(1:modeCount);
    modalCoordinateDifferenceHz = pinhoHz-parentRitzHz;
    errorPercent = 100.0*(pinhoHz-measuredHz)./measuredHz;
    geometry = repmat("实验圆弧几何", modeCount, 1);
    HColumn = repmat(HOverH(caseId), modeCount, 1);
    modeOrder = (1:modeCount).';
    parentMMax = repmat(fullParentMMax, modeCount, 1);
    parentNMax = repmat(fullParentNMax, modeCount, 1);
    matchingCaveat = repmat( ...
        "频率上升；没有可用的实验MAC", ...
        modeCount, 1);
    one = table(geometry, HColumn, modeOrder, measuredHz, ...
        parentRitzHz, pinhoHz, modalCoordinateDifferenceHz, ...
        errorPercent, parentMMax, parentNMax, matchingCaveat, ...
        'VariableNames', {'geometry','H_over_h','modeOrder', ...
        'AndersonHz','PinhoParentRitzHz','PinhoNaturalModeHz', ...
        'modalCoordinateDifferenceHz','errorPercent', ...
        'parentMMax','parentNMax','matchingCaveat'});
    andersonComparison = [andersonComparison; one]; %#ok<AGROW>

    meanAbsoluteErrorPercent = mean(abs(errorPercent));
    firstModeErrorPercent = errorPercent(1);
    maximumAbsoluteErrorPercent = max(abs(errorPercent));
    maximumModalCoordinateDifferenceHz = max( ...
        abs(modalCoordinateDifferenceHz));
    oneSummary = table(HOverH(caseId), modeCount, ...
        measuredHz(1), pinhoHz(1), firstModeErrorPercent, ...
        meanAbsoluteErrorPercent, maximumAbsoluteErrorPercent, ...
        maximumModalCoordinateDifferenceHz, ...
        modalBasis.massOrthogonalityError, ...
        modalBasis.stiffnessOffDiagonalError, ...
        'VariableNames', {'H_over_h','comparedFrequencyCount', ...
        'AndersonFirstHz','PinhoFirstHz','firstModeErrorPercent', ...
        'MAPEPercent','maximumAbsoluteErrorPercent', ...
        'maximumModalCoordinateDifferenceHz', ...
        'massOrthogonalityError','stiffnessOffDiagonalError'});
    andersonSummary = [andersonSummary; oneSummary]; %#ok<AGROW>
end
writetable(andersonComparison, fullfile(outputDir, ...
    "anderson_pinho_full_natural_mode_comparison.csv"));
writetable(andersonSummary, fullfile(outputDir, ...
    "anderson_pinho_full_natural_mode_summary.csv"));

%% 3 实际对称振型颤振子空间的干谱
% 早期的颤振计算使用 10x3 父载波并保留
% 仅限奇数 n。  该表记录了该频谱，但故意没有记录
% 将其一对一分配到Anderson的完整测量列表中。
symmetricParentMMax = 10;
symmetricParentNMax = 3;
symmetricDrySpectrum = table();
symmetricFirstModeSummary = table();
for caseId = 1:numel(HOverH)
    cfg = andersonDryConfig(HOverH(caseId), thicknessIn(caseId), ...
        radiusIn(caseId), symmetricParentMMax, symmetricParentNMax);
    model = buildCurvedPanelModel(cfg);
    basisOptions.parentTransverseModeMask = ...
        mod(model.basis.n, 2) == 1;
    symmetricCount = sum(basisOptions.parentTransverseModeMask);
    modalBasis = buildPinhoVibrationModeBasis( ...
        model, symmetricCount, basisOptions);
    modeOrder = (1:symmetricCount).';
    HColumn = repmat(HOverH(caseId), symmetricCount, 1);
    parentMMax = repmat(symmetricParentMMax, symmetricCount, 1);
    parentNMax = repmat(symmetricParentNMax, symmetricCount, 1);
    parentSymmetricCoordinateCount = repmat( ...
        symmetricCount, symmetricCount, 1);
    PinhoSymmetricNaturalModeHz = modalBasis.frequencyHz(:);
    comparisonStatus = repmat( ...
        "不直接配对：Anderson 对称标签不可用", ...
        symmetricCount, 1);
    one = table(HColumn, modeOrder, PinhoSymmetricNaturalModeHz, ...
        parentMMax, parentNMax, parentSymmetricCoordinateCount, ...
        comparisonStatus, 'VariableNames', {'H_over_h','modeOrder', ...
        'PinhoSymmetricNaturalModeHz','parentMMax','parentNMax', ...
        'parentSymmetricCoordinateCount','comparisonStatus'});
    symmetricDrySpectrum = [symmetricDrySpectrum; one]; %#ok<AGROW>

    AndersonFirstHz = measured{caseId}(1);
    PinhoSymmetricFirstHz = modalBasis.frequencyHz(1);
    firstAscendingErrorPercent = 100.0 ...
        *(PinhoSymmetricFirstHz-AndersonFirstHz)/AndersonFirstHz;
    comparisonQualification = ...
        "仅第一个上升频率；振型不匹配";
    oneSummary = table(HOverH(caseId), AndersonFirstHz, ...
        PinhoSymmetricFirstHz, firstAscendingErrorPercent, ...
        comparisonQualification, 'VariableNames', {'H_over_h', ...
        'AndersonFirstHz','PinhoSymmetricFirstHz', ...
        'firstAscendingErrorPercent','comparisonQualification'});
    symmetricFirstModeSummary = [ ...
        symmetricFirstModeSummary; oneSummary]; %#ok<AGROW>
end
writetable(symmetricDrySpectrum, fullfile(outputDir, ...
    "anderson_pinho_symmetric_flutter_basis_dry_spectrum.csv"));
writetable(symmetricFirstModeSummary, fullfile(outputDir, ...
    "anderson_pinho_symmetric_flutter_basis_first_mode_summary.csv"));

%% 控制台摘要
fprintf("\nDowell 与 Azzouz 式 (C.6):\n");
fprintf("最大相对对角线误差 = %.3e\n", ...
    c6MaximumRelativeError);
fprintf("标准化非对角误差 = %.3e\n", ...
    c6OffDiagonalError);
disp(c6Comparison);
fprintf("Pinho 完整固有模态与 Anderson 对比:\n");
disp(andersonSummary);
fprintf("早期对称振动模态子空间（仅比较第一阶频率）：\n");
disp(symmetricFirstModeSummary);
fprintf("结果已写入：%s\n", outputDir);

function cfg = andersonDryConfig( ...
        HOverH, thicknessIn, radiusIn, mMax, nMax)
inch = 0.0254;
cfg = pinhoFlutterPanelConfig("CCCC", HOverH, 100.0, mMax, nMax);
cfg.domain.a = 9.0*inch;
cfg.domain.b = cfg.domain.a;
cfg.material.h = thicknessIn*inch;
cfg.material.E = 103.4e9;
cfg.material.nu = 0.33;
cfg.material.rho = 8530.0;
cfg.material.ABD = [];
cfg.ritz.basis = "enrichedCosine";
cfg.surface.kind = "flat";
if HOverH ~= 0.0
    cfg.surface.kind = "cylindrical";
    cfg.surface.axis = "xi1";
    cfg.surface.radius = -radiusIn*inch;
end
cfg.aero.Mach = 2.81;
abd = makeABD(cfg.material);
beta = sqrt(cfg.aero.Mach^2-1.0);
cfg.aero.dynamicPressure = 100.0*abd.D(1, 1)*beta ...
    /(2.0*cfg.domain.a^3);
cfg.loads.pressure = 0.0;
cfg.structural.zeta = 0.0;
end

function D = dryBendingStiffness(carrier)
D = carrier.E*carrier.h^3 ...
    /(12.0*(1.0-carrier.nu^2));
end

function frequencyHz = positiveDryFrequencies(K, M)
values = eig(K, M, "vector");
valid = isfinite(values) & real(values) > 0.0 ...
    & abs(imag(values)) <= 1.0e-8*max(1.0, abs(real(values)));
frequencyHz = sqrt(sort(real(values(valid))))/(2.0*pi);
end
