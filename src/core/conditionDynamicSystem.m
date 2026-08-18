function conditioned = conditionDynamicSystem(M, K, C, physicalTransform, settings)
%CONDITIONDYNAMICSYSTEM 对动力学系统进行尺度化、秩揭示和质量白化。
%
% 输入坐标 x 与完整物理 Ritz 坐标满足 q=physicalTransform*x。
% 本函数由对角尺度化后的质量 Gram 矩阵特征系统构造 x=T*z，
% 使返回坐标满足 q=conditioned.transform*z，且在保留子空间内
% conditioned.M=I。

if nargin < 4 || isempty(physicalTransform)
    physicalTransform = eye(size(M, 1));
end
if nargin < 5
    settings = massConditioningSettings();
end

n = size(M, 1);
if size(M, 2) ~= n || ~isequal(size(K), [n, n]) ...
        || ~isequal(size(C), [n, n])
    error("conditionDynamicSystem:matrixSize", ...
        "M、K 和 C 必须是相同大小的方阵。");
end
if size(physicalTransform, 2) ~= n
    error("conditionDynamicSystem:transformSize", ...
        "physicalTransform 的尺寸必须为 nPhysical × size(M,1)。");
end

M = 0.5 * (M + M.');
massDiagonal = real(diag(M));
if any(~isfinite(massDiagonal)) || any(massDiagonal <= 0.0)
    bad = find(~isfinite(massDiagonal) | massDiagonal <= 0.0, 1);
    error("conditionDynamicSystem:nonPositiveMass", ...
        "质量对角线第 %d 项为非正数或数值上为零。", bad);
end

rawReciprocalCondition = rcond(M);
massNorm = sqrt(massDiagonal);
inverseMassNorm = 1.0 ./ massNorm;
scaledGram = (inverseMassNorm * inverseMassNorm.') .* M;
scaledGram = 0.5 * (scaledGram + scaledGram.');
scaledReciprocalCondition = rcond(scaledGram);

[U, singularValues] = eig(scaledGram, "vector");
singularValues = real(singularValues);
[singularValues, order] = sort(singularValues, "descend");
U = real(U(:, order));
largest = singularValues(1);
if ~isfinite(largest) || largest <= 0.0
    error("conditionDynamicSystem:nonPositiveMass", ...
        "缩放质量 Gram 矩阵没有正特征值。");
end

negativeTolerance = 1000.0 * eps(max(1.0, largest));
if singularValues(end) < -negativeTolerance
    error("conditionDynamicSystem:indefiniteMass", ...
        ["缩放质量 Gram 矩阵是不定的：" ...
         "lambda_min/lambda_max=%.3e."], singularValues(end) / largest);
end

threshold = settings.relativeRankTolerance * largest;
keep = isfinite(singularValues) & singularValues > threshold;
retainedRank = nnz(keep);
removedRank = n - retainedRank;
if retainedRank < settings.minimumRetainedRank
    error("conditionDynamicSystem:rank", ...
        "仅保留 %d 个质量方向；minimumRetainedRank=%d。", ...
        retainedRank, settings.minimumRetainedRank);
end
if removedRank > 0 && settings.rankPolicy == "error"
    error("conditionDynamicSystem:rankDeficient", ...
        ["质量矩阵调理检测到 %d 个近线性相关方向" ...
         "（相对阈值 %.3e）。"], ...
        removedRank, settings.relativeRankTolerance);
end

if settings.enabled
    retainedValues = singularValues(keep);
    T = inverseMassNorm .* U(:, keep);
    T = T * diag(1.0 ./ sqrt(retainedValues));
    transformedMass = 0.5 * (T.' * M * T + T.' * M.' * T);
    whiteningError = norm( ...
        transformedMass - eye(retainedRank), "fro") / sqrt(retainedRank);

    conditioned.M = eye(retainedRank);
    conditioned.K = T.' * K * T;
    conditioned.C = T.' * C * T;
    conditioned.coordinateTransform = T;
    conditioned.transform = physicalTransform * T;
else
    T = eye(n);
    whiteningError = NaN;
    conditioned.M = M;
    conditioned.K = K;
    conditioned.C = C;
    conditioned.coordinateTransform = T;
    conditioned.transform = physicalTransform;
    retainedRank = n;
    removedRank = 0;
end

diagnostics.enabled = settings.enabled;
diagnostics.originalSize = n;
diagnostics.retainedRank = retainedRank;
diagnostics.removedRank = removedRank;
diagnostics.rawReciprocalCondition = rawReciprocalCondition;
diagnostics.scaledReciprocalCondition = scaledReciprocalCondition;
diagnostics.relativeRankTolerance = settings.relativeRankTolerance;
diagnostics.absoluteThreshold = threshold;
diagnostics.largestScaledMassEigenvalue = largest;
diagnostics.smallestScaledMassEigenvalue = singularValues(end);
diagnostics.scaledEigenvalueRatio = singularValues(end) / largest;
diagnostics.scaledMassEigenvalues = singularValues;
diagnostics.whiteningError = whiteningError;
diagnostics.rankPolicy = settings.rankPolicy;
conditioned.diagnostics = diagnostics;

if settings.report
    fprintf([ ...
        '质量矩阵调理：维数=%d，保留=%d，rcond(M)=%.3e，' ...
        'rcond(DMD)=%.3e，白化误差=%.3e。\n'], ...
        n, retainedRank, rawReciprocalCondition, ...
        scaledReciprocalCondition, whiteningError);
end
end
