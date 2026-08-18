function conditioned = conditionDynamicSystem(M, K, C, physicalTransform, settings)
%CONDITIONDYNAMICSYSTEM Scale, rank-reveal, and mass-whiten a dynamic system.
%
% The incoming coordinates x are related to the full physical Ritz
% coordinates by q=physicalTransform*x.  This routine constructs x=T*z
% from the diagonally scaled mass Gram eigensystem, so that the returned
% coordinates satisfy q=conditioned.transform*z and
% conditioned.M=I on the retained numerical range.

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
        "M, K, and C must be square matrices of the same size.");
end
if size(physicalTransform, 2) ~= n
    error("conditionDynamicSystem:transformSize", ...
        "physicalTransform must have size nPhysical-by-size(M,1).");
end

M = 0.5 * (M + M.');
massDiagonal = real(diag(M));
if any(~isfinite(massDiagonal)) || any(massDiagonal <= 0.0)
    bad = find(~isfinite(massDiagonal) | massDiagonal <= 0.0, 1);
    error("conditionDynamicSystem:nonPositiveMass", ...
        "Mass diagonal entry %d is non-positive or numerically zero.", bad);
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
        "The scaled mass Gram matrix has no positive eigenvalue.");
end

negativeTolerance = 1000.0 * eps(max(1.0, largest));
if singularValues(end) < -negativeTolerance
    error("conditionDynamicSystem:indefiniteMass", ...
        ["The scaled mass Gram matrix is indefinite: " ...
         "lambda_min/lambda_max=%.3e."], singularValues(end) / largest);
end

threshold = settings.relativeRankTolerance * largest;
keep = isfinite(singularValues) & singularValues > threshold;
retainedRank = nnz(keep);
removedRank = n - retainedRank;
if retainedRank < settings.minimumRetainedRank
    error("conditionDynamicSystem:rank", ...
        "Only %d mass directions remain; minimumRetainedRank=%d.", ...
        retainedRank, settings.minimumRetainedRank);
end
if removedRank > 0 && settings.rankPolicy == "error"
    error("conditionDynamicSystem:rankDeficient", ...
        ["Mass conditioning detected %d near-dependent directions " ...
         "(relative threshold %.3e)."], ...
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
        'Mass conditioning: n=%d, retained=%d, rcond(M)=%.3e, ' ...
        'rcond(DMD)=%.3e, whitening error=%.3e.\n'], ...
        n, retainedRank, rawReciprocalCondition, ...
        scaledReciprocalCondition, whiteningError);
end
end
