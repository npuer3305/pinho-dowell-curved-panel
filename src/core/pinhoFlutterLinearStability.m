function stability = pinhoFlutterLinearStability(model, qEquilibrium, options)
%PINHOFLUTTERLINEARSTABILITY 静态的线性化稳定性。
% 该状态包含所有 u/v/w Ritz 坐标。  接近零刚性或
% 报告了约束中性根，但将其排除在颤振之外
% 增长率决定。

if nargin < 2 || isempty(qEquilibrium)
    qEquilibrium = zeros(model.ndof, 1);
end
if nargin < 3
    options = struct();
end
neutralTolerance = readOption(options, "neutralEigenvalueTolerance", 1.0e-6);
stabilityTolerance = readOption(options, "stabilityTolerance", 1.0e-7);

[stateMatrix, tangent, damping, reduction, pencil] = ...
    linearStateMatrixAt(model, qEquilibrium, options);
if reduction.massConditioning.enabled
    % 质量矩阵白化使B完全一致，对此普通
    % 非对称特征求解器比冗余的QZ调用更准确。
    [vectors, values] = eig(stateMatrix);
else
    % 如果显式禁用调节，则保留广义状态
    % 铅笔并避免在特征求解中显式形成 M^{-1}K。
    [vectors, values] = eig(pencil.A, pencil.B);
end
eigenvalues = diag(values);
active = isfinite(eigenvalues) & abs(eigenvalues) > neutralTolerance;
if ~any(active)
    active = isfinite(eigenvalues);
end
activeIds = find(active);
[maxReal, localId] = max(real(eigenvalues(active)));
leadingId = activeIds(localId);
leadingVector = vectors(:, leadingId);

[dynamicDisplacements, quadraticResiduals] = ...
    extractQuadraticDisplacements( ...
        vectors, eigenvalues, reduction.M, reduction.C, reduction.K);
dynamicDisplacement = dynamicDisplacements(:, leadingId);
displacement = reduction.transform * dynamicDisplacement;
if reduction.transverseBasisProjectionApplied
    modalCoordinates = reduction.coordinateTransform ...
        * dynamicDisplacement;
    [~, dominantVibrationMode] = max(abs(modalCoordinates));
else
    modalCoordinates = [];
    dominantVibrationMode = NaN;
end
[~, dominantGlobal] = max(abs(displacement));
if isfield(model.dofs, "thetaX")
    fieldNames = ["u", "v", "w", "thetaX", "thetaY"];
else
    fieldNames = ["u", "v", "w"];
end
fieldId = min(ceil(dominantGlobal / model.nMode), numel(fieldNames));
localMode = dominantGlobal-(fieldId-1)*model.nMode;

wAmplitude = abs(displacement(model.dofs.w));
[~, dominantW] = max(wAmplitude);
wFraction = norm(displacement(model.dofs.w)) ...
    / max(norm(displacement), eps);

leadingEigenvalue = eigenvalues(leadingId);
relativeQuadraticResidual = quadraticResiduals(leadingId);
pencilResidual = pencil.A*leadingVector ...
    - leadingEigenvalue*pencil.B*leadingVector;
pencilScale = (norm(pencil.A, "fro") ...
    + abs(leadingEigenvalue)*norm(pencil.B, "fro")) ...
    * norm(leadingVector);
relativePencilResidual = norm(pencilResidual) ...
    / max(pencilScale, realmin);

stability.stateMatrix = stateMatrix;
stability.statePencil = pencil;
stability.tangent = tangent;
stability.damping = damping;
stability.eigenvectors = vectors;
stability.dynamicDisplacementEigenvectors = dynamicDisplacements;
stability.eigenvalues = eigenvalues;
stability.activeEigenvalueMask = active;
stability.maxReal = maxReal;
stability.leadingEigenvalue = leadingEigenvalue;
stability.leadingVector = leadingVector;
stability.leadingFullDisplacement = displacement;
stability.leadingVibrationModeCoordinates = modalCoordinates;
stability.dominantVibrationMode = dominantVibrationMode;
stability.relativeQuadraticEigenResidual = relativeQuadraticResidual;
stability.relativeStatePencilResidual = relativePencilResidual;
stability.isUnstable = maxReal > stabilityTolerance;
stability.dominantField = fieldNames(fieldId);
stability.dominantMode = localMode;
stability.dominantM = model.basis.m(localMode);
stability.dominantN = model.basis.n(localMode);
stability.dominantWMode = dominantW;
stability.dominantWM = model.basis.m(dominantW);
stability.dominantWN = model.basis.n(dominantW);
stability.transverseFraction = wFraction;
stability.reduction = reduction;
stability.massConditioning = reduction.massConditioning;
end

function [displacements, residuals] = extractQuadraticDisplacements( ...
        stateVectors, eigenvalues, M, C, K)
%EXTRACTQUADRATICDISPLACEMENTS 从 [q;s*q] 中稳健地恢复 q。
% QZ 特征向量在完整状态范数中标准化。  高时
% 因此，上 q 块的频率可以比
% 速度受阻并失去相对精度。  评估两个等价物
% 表示并保留具有较低二次残差的表示。
n = size(M, 1);
nEigen = numel(eigenvalues);
displacements = complex(zeros(n, nEigen));
residuals = inf(nEigen, 1);
massNorm = norm(M, "fro");
dampingNorm = norm(C, "fro");
stiffnessNorm = norm(K, "fro");
for k = 1:nEigen
    lambda = eigenvalues(k);
    if ~isfinite(lambda)
        continue;
    end
    candidates = stateVectors(1:n, k);
    if abs(lambda) > sqrt(eps)
        candidates(:, 2) = stateVectors(n+1:2*n, k) / lambda;
    end
    operator = lambda^2*M + lambda*C + K;
    for candidateId = 1:size(candidates, 2)
        q = candidates(:, candidateId);
        scale = ( ...
            abs(lambda)^2*massNorm ...
            + abs(lambda)*dampingNorm ...
            + stiffnessNorm) * norm(q);
        residual = norm(operator*q) / max(scale, realmin);
        if residual < residuals(k)
            residuals(k) = residual;
            displacements(:, k) = q;
        end
    end
end
end

function value = readOption(options, name, defaultValue)
if isfield(options, name) && ~isempty(options.(name))
    value = options.(name);
else
    value = defaultValue;
end
end
