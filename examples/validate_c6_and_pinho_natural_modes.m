%% Modewise C.6 identity and Pinho natural-mode dry-frequency audit
% This script separates two different questions:
%   1. Does the corrected Dowell implementation reproduce Azzouz Eq. (C.6)?
%   2. Does changing the final Pinho coordinates to dry natural modes improve
%      agreement with Anderson's measured dry frequencies?
%
% The answer to the second question must be interpreted carefully.  A
% complete natural-mode transformation preserves the parent Ritz
% eigenvalues exactly.  In addition, Anderson published nodal-pattern
% sketches but not numerical mode-shape ordinates, so the experimental
% comparison below is an ascending-frequency comparison rather than a MAC
% matched modal comparison.

clear; close all; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));
outputDir = fullfile(projectRoot, "results", ...
    "two_model_dry_frequencies");
if ~isfolder(outputDir)
    mkdir(outputDir);
end

%% 1. Corrected Dowell code versus Azzouz Appendix Eq. (C.6)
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

%% 2. Full Pinho dry natural modes versus Anderson (1963)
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
    geometry = repmat("experiment-circular", modeCount, 1);
    HColumn = repmat(HOverH(caseId), modeCount, 1);
    modeOrder = (1:modeCount).';
    parentMMax = repmat(fullParentMMax, modeCount, 1);
    parentNMax = repmat(fullParentNMax, modeCount, 1);
    matchingCaveat = repmat( ...
        "ascending frequency; no experimental MAC available", ...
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

%% 3. Dry spectrum of the actual symmetric vibration-mode flutter subspace
% Earlier flutter calculations used a 10x3 parent carrier and retained
% odd n only.  The table records that spectrum but deliberately does not
% assign it one-to-one to Anderson's complete measured list.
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
        "not directly paired: Anderson symmetry labels unavailable", ...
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
        "first ascending frequency only; not mode-shape matched";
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

%% Console summary
fprintf("\nDowell versus Azzouz Eq. (C.6):\n");
fprintf("  maximum relative diagonal error = %.3e\n", ...
    c6MaximumRelativeError);
fprintf("  normalized off-diagonal error   = %.3e\n", ...
    c6OffDiagonalError);
disp(c6Comparison);
fprintf("Pinho full natural-mode carrier versus Anderson:\n");
disp(andersonSummary);
fprintf("Earlier symmetric vibration-mode subspace, first frequency only:\n");
disp(symmetricFirstModeSummary);
fprintf("Results written to %s\n", outputDir);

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
