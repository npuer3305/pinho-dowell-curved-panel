%TEST_PINHO_VIBRATION_MODE_BASIS 验证干式施工/投影。
clear; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

cfg = pinhoFlutterPanelConfig("CCCC", 2.0, 300.0, 5, 3);
model = buildCurvedPanelModel(cfg);
parentMask = mod(model.basis.n, 2) == 1;
modeCount = sum(parentMask);

basisOptions.parentTransverseModeMask = parentMask;
modalBasis = buildPinhoVibrationModeBasis( ...
    model, modeCount, basisOptions);
assert(modalBasis.massOrthogonalityError < 1.0e-10);
assert(modalBasis.stiffnessOffDiagonalError < 1.0e-9);
assert(all(diff(modalBasis.frequencyHz) >= 0.0));
assert(all(all(abs(modalBasis.PhiW(~parentMask, :)) < 1.0e-12)));

% 所选父子空间中的完整振型基函数仅用于
% 坐标变化，因此其状态特征值必须等于直接掩蔽。
q0 = zeros(model.ndof, 1);
directOptions.inplaneInertia = "neglect";
directOptions.transverseModeMask = parentMask;
direct = pinhoFlutterLinearStability(model, q0, directOptions);

modalOptions.inplaneInertia = "neglect";
modalOptions.transverseBasis = modalBasis.PhiW;
modal = pinhoFlutterLinearStability(model, q0, modalOptions);

directEigenvalues = sortComplex(direct.eigenvalues);
modalEigenvalues = sortComplex(modal.eigenvalues);
assert(numel(directEigenvalues) == numel(modalEigenvalues));
relativeSpectrumError = norm(directEigenvalues-modalEigenvalues) ...
    / max(norm(directEigenvalues), realmin);
assert(relativeSpectrumError < 1.0e-9, ...
    "完整的振动模态投影改变了频谱：%.3e", ...
    relativeSpectrumError);

% 真正的截断必须保留请求的模态计数，并且仍然
% 重建完整的三场位移特征向量。
truncatedBasis = buildPinhoVibrationModeBasis(model, 6, basisOptions);
truncatedOptions.inplaneInertia = "neglect";
truncatedOptions.transverseBasis = truncatedBasis.PhiW;
truncated = pinhoFlutterLinearStability(model, q0, truncatedOptions);
assert(size(truncated.reduction.unconditioned.M, 1) == 6);
assert(numel(truncated.leadingFullDisplacement) == model.ndof);
assert(ismember(truncated.dominantVibrationMode, 1:6));
assert(numel(truncated.leadingVibrationModeCoordinates) == 6);

fprintf([ ...
    'test_pinho_vibration_mode_basis 已通过。 ' ...
    '全谱误差 = %.3e\n'], relativeSpectrumError);

function values = sortComplex(values)
values = values(isfinite(values));
keys = [real(values(:)), imag(values(:))];
[~, order] = sortrows(keys, [1, 2]);
values = values(order);
end
