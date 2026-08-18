function modalBasis = buildPinhoVibrationModeBasis( ...
        referenceModel, modeCount, options)
%BUILDPINHOVIBRATIONMODEBASIS 构造用于 Pinho 投影的干态横向振型。
%
% 按照所参考弹性边界研究的方法，将位移展开为自由振动模态，并用同一组
% 函数作为 Galerkin 权函数。对三位移场 Pinho 壳，在 u、v 准静态凝聚后
% 求解横向特征值问题：
%
% Kc*phi_j = omega_j^2*Mc*phi_j。
%
% 这些振型在零气动载荷和零位移状态下计算，并进行质量归一化。
% PhiW 将模态坐标映射到父横向 Ritz 坐标。因此，富集 Ritz 集合仅作为
% 计算物理振型的高阶父空间，而不是最终采用的颤振基函数。

if nargin < 2 || isempty(modeCount)
    modeCount = min(8, referenceModel.nMode);
end
if nargin < 3
    options = struct();
end
if isfield(referenceModel.dofs, "thetaX")
    error("buildPinhoVibrationModeBasis:FSDT", ...
        "本函数目前仅支持三位移场 Pinho 曲板。");
end
validateattributes(modeCount, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'integer', 'positive'});

referenceState = readOption(options, ...
    "referenceState", zeros(referenceModel.ndof, 1));
referenceState = referenceState(:);
if numel(referenceState) ~= referenceModel.ndof
    error("buildPinhoVibrationModeBasis:referenceState", ...
        "referenceState 必须包含 referenceModel.ndof 个条目。");
end

parentMask = readOption(options, ...
    "parentTransverseModeMask", true(referenceModel.nMode, 1));
parentMask = logical(parentMask(:));
if numel(parentMask) ~= referenceModel.nMode || ~any(parentMask)
    error("buildPinhoVibrationModeBasis:parentMask", ...
        ["parentTransverseModeMask 必须从 referenceModel.nMode 个坐标中" ...
         "至少选择一项。"]);
end

dryModel = scalePinhoAerodynamics(referenceModel, 0.0);
dryReduction = condensePinhoInplaneDynamics(dryModel, referenceState);

selector = eye(referenceModel.nMode);
selector = selector(:, parentMask);
Mparent = selector.' * dryReduction.M * selector;
Kparent = selector.' * dryReduction.K * selector;

settings = massConditioningSettings(referenceModel, options);
conditioned = conditionDynamicSystem( ...
    Mparent, Kparent, zeros(size(Mparent)), selector, settings);
[vectorsConditioned, eigenvalues] = eig( ...
    conditioned.K, conditioned.M, "vector");
valid = isfinite(eigenvalues) ...
    & real(eigenvalues) > 0.0 ...
    & abs(imag(eigenvalues)) ...
    <= 1.0e-8*max(1.0, abs(real(eigenvalues)));
eigenvalues = real(eigenvalues(valid));
vectorsConditioned = real(vectorsConditioned(:, valid));

[eigenvalues, order] = sort(eigenvalues, "ascend");
vectorsConditioned = vectorsConditioned(:, order);
if numel(eigenvalues) < modeCount
    error("buildPinhoVibrationModeBasis:modeCount", ...
        "仅有 %d 个正值干态横向模态可用。", ...
        numel(eigenvalues));
end
eigenvalues = eigenvalues(1:modeCount);
PhiW = conditioned.transform ...
    * vectorsConditioned(:, 1:modeCount);

% 当两个频率接近、相应特征向量可在模态簇内旋转时，联合归一化仍可
% 保持各振型的正交性。
massGram = 0.5*(PhiW.'*dryReduction.M*PhiW ...
    + PhiW.'*dryReduction.M.'*PhiW);
normalizer = chol(massGram);
PhiW = PhiW/normalizer;
for modeId = 1:modeCount
    [~, pivot] = max(abs(PhiW(:, modeId)));
    if PhiW(pivot, modeId) < 0.0
        PhiW(:, modeId) = -PhiW(:, modeId);
    end
end

projectedMass = PhiW.'*dryReduction.M*PhiW;
projectedStiffness = PhiW.'*dryReduction.K*PhiW;
orthogonalityError = norm( ...
    projectedMass-eye(modeCount), "fro")/sqrt(modeCount);
diagonalScale = norm(diag(diag(projectedStiffness)), "fro");
stiffnessOffDiagonalError = norm( ...
    projectedStiffness-diag(diag(projectedStiffness)), "fro") ...
    / max(diagonalScale, realmin);

modalBasis.kind = "dry-condensed-vibration-modes";
modalBasis.PhiW = PhiW;
modalBasis.PhiFullReference = dryReduction.transform*PhiW;
modalBasis.modeCount = modeCount;
modalBasis.circularFrequency = sqrt(eigenvalues);
modalBasis.frequencyHz = sqrt(eigenvalues)/(2.0*pi);
modalBasis.referenceState = referenceState;
modalBasis.parentTransverseModeMask = parentMask;
modalBasis.parentCoordinateCount = referenceModel.nMode;
modalBasis.projectedMass = projectedMass;
modalBasis.projectedStiffness = projectedStiffness;
modalBasis.massOrthogonalityError = orthogonalityError;
modalBasis.stiffnessOffDiagonalError = stiffnessOffDiagonalError;
modalBasis.dryReduction = dryReduction;
modalBasis.massConditioning = conditioned.diagnostics;
end

function value = readOption(options, name, defaultValue)
if isfield(options, name) && ~isempty(options.(name))
    value = options.(name);
else
    value = defaultValue;
end
end
