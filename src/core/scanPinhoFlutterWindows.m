function result = scanPinhoFlutterWindows(referenceModel, options)
%SCANPINHOFLUTTERWINDOWS 找出 lambda 中每个采样的稳定性窗口。
% 非线性静态平衡单调地继续从
% lambdaMin至lambdaMax。  每一个标志的变化
% max(real(特征值))-stabilityTolerance通过二分细化。
%
% 如果其采样端都小于scanStep，则可能会错过比scanStep窄的窗口
% 积分稳定。  当怀疑岛屿狭窄时，减少scanStep。

if nargin < 2
    options = struct();
end
lambdaMin = readOption(options, "lambdaMin", 0.0);
lambdaMax = readOption(options, "lambdaMax", 2000.0);
scanStep = readOption(options, "scanStep", 10.0);
boundaryTolerance = readOption(options, "boundaryTolerance", 0.5);
maxBisections = readOption(options, "maxBisections", 12);
stabilityTolerance = readOption(options, "stabilityTolerance", 1.0e-7);
neutralTolerance = readOption(options, ...
    "neutralEigenvalueTolerance", 1.0e-6);
inplaneInertia = readOption(options, "inplaneInertia", "retain");
verbose = readOption(options, "verbose", false);
progressEvery = readOption(options, "progressEvery", 20);
trackModeCount = readOption(options, "trackModeCount", 0);
branchMacWeight = readOption(options, "branchMacWeight", 0.80);
branchPredictionWeight = readOption(options, ...
    "branchPredictionWeight", 0.20);
branchPredictionCap = readOption(options, "branchPredictionCap", 4.0);

validateattributes(lambdaMin, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'nonnegative'});
validateattributes(lambdaMax, {'numeric'}, ...
    {'real', 'finite', 'scalar', '>', lambdaMin});
validateattributes(scanStep, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'positive'});
validateattributes(branchMacWeight, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'nonnegative'});
validateattributes(branchPredictionWeight, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'nonnegative'});
validateattributes(branchPredictionCap, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'positive'});
if branchMacWeight+branchPredictionWeight <= 0.0
    error("scanPinhoFlutterWindows:branchWeights", ...
        "至少一个分支跟踪权重必须为正。");
end

staticOptions.maxIterations = readOption(options, ...
    "staticMaxIterations", 35);
staticOptions.tolerance = readOption(options, ...
    "staticTolerance", 1.0e-8);
staticOptions.maxLineSearch = readOption(options, ...
    "staticMaxLineSearch", 12);
stabilityOptions.stabilityTolerance = stabilityTolerance;
stabilityOptions.neutralEigenvalueTolerance = neutralTolerance;
stabilityOptions.inplaneInertia = inplaneInertia;
if isfield(options, "transverseModeMask")
    stabilityOptions.transverseModeMask = options.transverseModeMask;
end
if isfield(options, "transverseBasis")
    stabilityOptions.transverseBasis = options.transverseBasis;
end
if isfield(options, "massConditioning")
    stabilityOptions.massConditioning = options.massConditioning;
end

lambdaGrid = (lambdaMin:scanStep:lambdaMax).';
if isempty(lambdaGrid) || lambdaGrid(end) < lambdaMax
    lambdaGrid(end+1, 1) = lambdaMax;
end
nPoint = numel(lambdaGrid);
nDof = referenceModel.ndof;

qHistory = zeros(nDof, nPoint);
growth = nan(nPoint, 1);
leadingReal = nan(nPoint, 1);
leadingImaginary = nan(nPoint, 1);
staticResidual = nan(nPoint, 1);
quadraticEigenResidual = nan(nPoint, 1);
dominantField = strings(nPoint, 1);
dominantM = nan(nPoint, 1);
dominantN = nan(nPoint, 1);
dominantWM = nan(nPoint, 1);
dominantWN = nan(nPoint, 1);
branchEigenvalues = complex(nan(nPoint, trackModeCount));
branchMac = nan(nPoint, trackModeCount);
branchAssignmentCost = nan(nPoint, trackModeCount);
branchTracker = struct();

qGuess = zeros(nDof, 1);
for i = 1:nPoint
    model = scalePinhoAerodynamics(referenceModel, lambdaGrid(i));
    staticResult = solveStaticEquilibrium(model, qGuess, staticOptions);
    if ~staticResult.converged && i > 1
        continuationOptions = staticOptions;
        continuationOptions.lambdaStart = lambdaGrid(i-1);
        continuationOptions.lambdaStep = lambdaGrid(i)-lambdaGrid(i-1);
        continuationOptions.minimumLambdaStep = min( ...
            0.05, 0.01*continuationOptions.lambdaStep);
        continuationOptions.initialGuess = qGuess;
        continuation = solvePinhoStaticAtLambda( ...
            referenceModel, lambdaGrid(i), continuationOptions);
        staticResult = continuation.static;
        model = continuation.model;
    end
    if ~staticResult.converged
        error("scanPinhoFlutterWindows:static", ...
            "静态续接在 lambda=%.9g 处失败。", lambdaGrid(i));
    end

    stability = pinhoFlutterLinearStability( ...
        model, staticResult.q, stabilityOptions);

    qGuess = staticResult.q;
    qHistory(:, i) = qGuess;
    growth(i) = stability.maxReal;
    leadingReal(i) = real(stability.leadingEigenvalue);
    leadingImaginary(i) = imag(stability.leadingEigenvalue);
    staticResidual(i) = staticResult.residualNorm;
    quadraticEigenResidual(i) = ...
        stability.relativeQuadraticEigenResidual;
    dominantField(i) = stability.dominantField;
    dominantM(i) = stability.dominantM;
    dominantN(i) = stability.dominantN;
    dominantWM(i) = stability.dominantWM;
    dominantWN(i) = stability.dominantWN;
    if trackModeCount > 0
        [branchEigenvalues(i, :), branchMac(i, :), ...
            branchAssignmentCost(i, :), branchTracker] = ...
            trackAerostaticBranches( ...
                stability, branchTracker, trackModeCount, ...
                lambdaGrid(i), branchMacWeight, ...
                branchPredictionWeight, branchPredictionCap);
    end
    if verbose && (i == 1 || i == nPoint || mod(i-1, progressEvery) == 0)
        fprintf("Pinho 颤振区间扫描：lambda=%8.3f，增长率=%+.6e，不稳定=%d（%d/%d）\n", ...
            lambdaGrid(i), growth(i), growth(i) > stabilityTolerance, i, nPoint);
    end
end

isUnstable = growth > stabilityTolerance;
transitionIndex = find(isUnstable(1:end-1) ~= isUnstable(2:end));
nTransition = numel(transitionIndex);
transitionLambda = nan(nTransition, 1);
transitionType = strings(nTransition, 1);

for k = 1:nTransition
    i = transitionIndex(k);
    transitionLambda(k) = refineTransition( ...
        lambdaGrid(i), qHistory(:, i), isUnstable(i), ...
        lambdaGrid(i+1));
    if ~isUnstable(i) && isUnstable(i+1)
        transitionType(k) = "onset";
    else
        transitionType(k) = "restabilization";
    end
end

windows = buildWindowTable(lambdaGrid, growth, isUnstable, ...
    transitionLambda, transitionType, lambdaMin, lambdaMax);
scan = table(lambdaGrid, growth, isUnstable, leadingReal, ...
    leadingImaginary, staticResidual, quadraticEigenResidual, ...
    dominantField, dominantM, dominantN, dominantWM, dominantWN, ...
    'VariableNames', {'lambda','maxRealPart','isUnstable', ...
    'leadingReal','leadingImaginary','staticResidual', ...
    'quadraticEigenResidual', ...
    'dominantField','dominantM','dominantN','dominantWM','dominantWN'});
transitions = table(transitionLambda, transitionType, ...
    'VariableNames', {'lambda','type'});

result.windows = windows;
result.transitions = transitions;
result.scan = scan;
result.qHistory = qHistory;
result.lambdaMin = lambdaMin;
result.lambdaMax = lambdaMax;
result.scanStep = scanStep;
result.boundaryTolerance = boundaryTolerance;
result.stabilityTolerance = stabilityTolerance;
result.status = "complete_sampled_window_scan";
result.massConditioning = stability.massConditioning;
result.maximumQuadraticEigenResidual = max( ...
    quadraticEigenResidual, [], "omitnan");
result.branchScan = buildBranchScan( ...
    lambdaGrid, branchEigenvalues, branchMac, branchAssignmentCost, ...
    stabilityTolerance);

    function crossing = refineTransition(low, qLow, lowState, high)
        % 升序延续总是从较低的 lambda 开始
        % 平衡。
        for iteration = 1:maxBisections
            if high-low <= boundaryTolerance
                break;
            end
            mid = 0.5*(low+high);
            midModel = scalePinhoAerodynamics(referenceModel, mid);
            midStatic = solveStaticEquilibrium(midModel, qLow, staticOptions);
            if ~midStatic.converged
                error("scanPinhoFlutterWindows:transitionStatic", ...
                    "细化 lambda=%.9g 时静态求解失败。", mid);
            end
            midStability = pinhoFlutterLinearStability( ...
                midModel, midStatic.q, stabilityOptions);
            midState = midStability.maxReal > stabilityTolerance;
            if midState == lowState
                low = mid;
                qLow = midStatic.q;
            else
                high = mid;
            end
        end
        crossing = 0.5*(low+high);
    end
end

function [trackedEigenvalues, trackedMac, trackedCost, tracker] = ...
    trackAerostaticBranches(stability, tracker, branchCount, lambda, ...
        macWeight, predictionWeight, predictionCap)
%TRACKAEROSTATICBRANCHES 遵循全球正频率根。
% 仅横向的MAC对于FSDT是不明确的：高频剪切
% 根部和弯曲根部可以共享几乎相同的 w 表面，而它们的
% 旋转完全不同。  减少的动态质量度量
% 区分这些根并在 u/v 凝结后仍然有效。
% 匈牙利作业将这种动力学MAC与两点结合起来
% 复特征值预测器，避免了由
% 模态转向或合并附近的成对贪婪匹配。
eigenvalues = stability.eigenvalues;
candidateIds = find(imag(eigenvalues) > 1.0e-8 & isfinite(eigenvalues));
if numel(candidateIds) < branchCount
    error("scanPinhoFlutterWindows:trackModeCount", ...
        "请求%d分支，但仅存在%d正频率根。", ...
        branchCount, numel(candidateIds));
end

nDynamic = size(stability.tangent, 1);
nCandidate = numel(candidateIds);
candidateShapes = complex(zeros(nDynamic, nCandidate));
for j = 1:nCandidate
    if isfield(stability, "dynamicDisplacementEigenvectors")
        candidateShapes(:, j) = ...
            stability.dynamicDisplacementEigenvectors(:, candidateIds(j));
    else
        stateVector = stability.eigenvectors(:, candidateIds(j));
        candidateShapes(:, j) = stateVector(1:nDynamic);
    end
end

Mdynamic = stability.reduction.M;
for j = 1:nCandidate
    modalNorm = sqrt(abs( ...
        candidateShapes(:, j)'*Mdynamic*candidateShapes(:, j)));
    candidateShapes(:, j) = candidateShapes(:, j) / max(modalNorm, eps);
end

trackedEigenvalues = complex(nan(1, branchCount));
trackedMac = nan(1, branchCount);
trackedCost = nan(1, branchCount);
trackedShapes = complex(zeros(nDynamic, branchCount));

if ~isfield(tracker, "shapes") || isempty(tracker.shapes)
    [~, order] = sort(imag(eigenvalues(candidateIds)), "ascend");
    selected = order(1:branchCount);
    for branch = 1:branchCount
        j = selected(branch);
        trackedEigenvalues(branch) = eigenvalues(candidateIds(j));
        trackedMac(branch) = 1.0;
        trackedCost(branch) = 0.0;
        trackedShapes(:, branch) = candidateShapes(:, j);
    end
    tracker.shapes = trackedShapes;
    tracker.eigenvalues = trackedEigenvalues;
    tracker.lambda = lambda;
    tracker.previousEigenvalues = [];
    tracker.previousLambda = [];
    return;
end

mac = abs(tracker.shapes'*Mdynamic*candidateShapes).^2;
mac = min(max(real(mac), 0.0), 1.0);
predicted = tracker.eigenvalues(:);
if ~isempty(tracker.previousEigenvalues) ...
        && lambda ~= tracker.lambda ...
        && tracker.lambda ~= tracker.previousLambda
    stepRatio = (lambda-tracker.lambda) ...
        /(tracker.lambda-tracker.previousLambda);
    predicted = predicted + stepRatio ...
        *(tracker.eigenvalues(:)-tracker.previousEigenvalues(:));
end
candidateEigenvalues = eigenvalues(candidateIds).';
relativePredictionError = abs( ...
    predicted-candidateEigenvalues) ...
    ./ max(abs(predicted), 1.0);
relativePredictionError = min(relativePredictionError, predictionCap);
weightSum = macWeight+predictionWeight;
assignmentCost = ( ...
    macWeight*(1.0-mac) ...
    + predictionWeight*relativePredictionError) / weightSum;
[assignment, ~] = minimumCostModeAssignment(assignmentCost);

for branch = 1:branchCount
    candidate = assignment(branch);
    shape = candidateShapes(:, candidate);
    innerProduct = tracker.shapes(:, branch)'*Mdynamic*shape;
    if abs(innerProduct) > eps
        shape = shape * exp(-1i*angle(innerProduct));
    end
    trackedEigenvalues(branch) = eigenvalues(candidateIds(candidate));
    trackedMac(branch) = mac(branch, candidate);
    trackedCost(branch) = assignmentCost(branch, candidate);
    trackedShapes(:, branch) = shape;
end
tracker.previousEigenvalues = tracker.eigenvalues;
tracker.previousLambda = tracker.lambda;
tracker.shapes = trackedShapes;
tracker.eigenvalues = trackedEigenvalues;
tracker.lambda = lambda;
end

function branchScan = buildBranchScan( ...
    lambda, eigenvalues, mac, assignmentCost, stabilityTolerance)
if isempty(eigenvalues)
    branchScan = table();
    return;
end
nPoint = size(eigenvalues, 1);
nBranch = size(eigenvalues, 2);
lambdaLong = repelem(lambda, nBranch);
branchId = repmat((1:nBranch).', nPoint, 1);
eigenLong = reshape(eigenvalues.', [], 1);
macLong = reshape(mac.', [], 1);
assignmentCostLong = reshape(assignmentCost.', [], 1);
growthRate = real(eigenLong);
frequencyHz = abs(imag(eigenLong))/(2.0*pi);
isUnstable = growthRate > stabilityTolerance;
branchScan = table(lambdaLong, branchId, growthRate, frequencyHz, ...
    macLong, assignmentCostLong, isUnstable, ...
    'VariableNames', {'lambda','branchId','growthRate', ...
    'frequencyHz','MAC','assignmentCost','isUnstable'});
end

function windows = buildWindowTable(lambda, growth, unstable, ...
    transitionLambda, transitionType, lambdaMin, lambdaMax)
starts = zeros(0, 1);
ends = zeros(0, 1);
leftBoundary = strings(0, 1);
rightBoundary = strings(0, 1);

if unstable(1)
    starts(end+1, 1) = lambdaMin;
    leftBoundary(end+1, 1) = "open_at_lower_limit";
end
for k = 1:numel(transitionLambda)
    if transitionType(k) == "onset"
        starts(end+1, 1) = transitionLambda(k); %#ok<AGROW>
        leftBoundary(end+1, 1) = "onset"; %#ok<AGROW>
    else
        ends(end+1, 1) = transitionLambda(k); %#ok<AGROW>
        rightBoundary(end+1, 1) = "restabilization"; %#ok<AGROW>
    end
end
if unstable(end)
    ends(end+1, 1) = lambdaMax;
    rightBoundary(end+1, 1) = "open_at_upper_limit";
end

nWindow = min(numel(starts), numel(ends));
starts = starts(1:nWindow);
ends = ends(1:nWindow);
leftBoundary = leftBoundary(1:nWindow);
rightBoundary = rightBoundary(1:nWindow);
peakGrowth = nan(nWindow, 1);
lambdaAtPeak = nan(nWindow, 1);
for k = 1:nWindow
    inWindow = lambda >= starts(k) & lambda <= ends(k);
    [peakGrowth(k), local] = max(growth(inWindow));
    candidates = lambda(inWindow);
    lambdaAtPeak(k) = candidates(local);
end
windowId = (1:nWindow).';
width = ends-starts;
windows = table(windowId, starts, ends, width, peakGrowth, ...
    lambdaAtPeak, leftBoundary, rightBoundary, ...
    'VariableNames', {'windowId','lambdaStart','lambdaEnd','width', ...
    'sampledPeakGrowth','lambdaAtSampledPeak','leftBoundary','rightBoundary'});
end

function value = readOption(options, name, defaultValue)
if isfield(options, name) && ~isempty(options.(name))
    value = options.(name);
else
    value = defaultValue;
end
end
