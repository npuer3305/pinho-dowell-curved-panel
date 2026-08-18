function result = scanPinhoDowellFlutterWindows(model, options)
%SCANPINHODOWELLFLUTTERWINDOWS Find all sampled Dowell stability windows.
% The static equilibrium is continued monotonically through the complete
% lambda interval.  See scanPinhoFlutterWindows for the sampling caveat.

if nargin < 2
    options = struct();
end
lambdaMin = readOption(options, "lambdaMin", 0.0);
lambdaMax = readOption(options, "lambdaMax", 2000.0);
scanStep = readOption(options, "scanStep", 10.0);
boundaryTolerance = readOption(options, "boundaryTolerance", 0.5);
maxBisections = readOption(options, "maxBisections", 12);
stabilityTolerance = readOption(options, "stabilityTolerance", 1.0e-7);
verbose = readOption(options, "verbose", false);
progressEvery = readOption(options, "progressEvery", 20);
staticOptions.maxIterations = readOption(options, ...
    "staticMaxIterations", 35);
staticOptions.tolerance = readOption(options, ...
    "staticTolerance", 1.0e-8);

lambdaGrid = (lambdaMin:scanStep:lambdaMax).';
if isempty(lambdaGrid) || lambdaGrid(end) < lambdaMax
    lambdaGrid(end+1, 1) = lambdaMax;
end
nPoint = numel(lambdaGrid);
nMode = model.modeCount;

AHistory = zeros(nMode, nPoint);
growth = nan(nPoint, 1);
leadingReal = nan(nPoint, 1);
leadingImaginary = nan(nPoint, 1);
staticResidual = nan(nPoint, 1);
dominantM = nan(nPoint, 1);
dominantQ = nan(nPoint, 1);

guess = zeros(nMode, 1);
for i = 1:nPoint
    staticResult = solvePinhoDowellStatic( ...
        model, lambdaGrid(i), guess, staticOptions);
    if ~staticResult.converged
        error("scanPinhoDowellFlutterWindows:static", ...
            "Static continuation failed at lambda=%.9g.", lambdaGrid(i));
    end
    stability = pinhoDowellLinearStability( ...
        model, staticResult.A, lambdaGrid(i));
    guess = staticResult.A;
    AHistory(:, i) = guess;
    growth(i) = stability.maxReal;
    leadingReal(i) = real(stability.leadingEigenvalue);
    leadingImaginary(i) = imag(stability.leadingEigenvalue);
    staticResidual(i) = staticResult.residualNorm;
    dominantM(i) = stability.dominantM;
    dominantQ(i) = stability.dominantQ;
    if verbose && (i == 1 || i == nPoint || mod(i-1, progressEvery) == 0)
        fprintf("Dowell window scan: lambda=%8.3f, growth=%+.6e, unstable=%d (%d/%d)\n", ...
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
        lambdaGrid(i), AHistory(:, i), isUnstable(i), ...
        lambdaGrid(i+1), AHistory(:, i+1));
    if ~isUnstable(i) && isUnstable(i+1)
        transitionType(k) = "onset";
    else
        transitionType(k) = "restabilization";
    end
end

windows = buildWindowTable(lambdaGrid, growth, isUnstable, ...
    transitionLambda, transitionType, lambdaMin, lambdaMax);
scan = table(lambdaGrid, growth, isUnstable, leadingReal, ...
    leadingImaginary, staticResidual, dominantM, dominantQ, ...
    'VariableNames', {'lambda','maxRealPart','isUnstable', ...
    'leadingReal','leadingImaginary','staticResidual','dominantM','dominantQ'});
transitions = table(transitionLambda, transitionType, ...
    'VariableNames', {'lambda','type'});

result.windows = windows;
result.transitions = transitions;
result.scan = scan;
result.AHistory = AHistory;
result.lambdaMin = lambdaMin;
result.lambdaMax = lambdaMax;
result.scanStep = scanStep;
result.boundaryTolerance = boundaryTolerance;
result.stabilityTolerance = stabilityTolerance;
result.status = "complete_sampled_window_scan";

    function crossing = refineTransition(low, ALow, lowState, high, AHigh)
        %#ok<INUSD>
        for iteration = 1:maxBisections
            if high-low <= boundaryTolerance
                break;
            end
            mid = 0.5*(low+high);
            midStatic = solvePinhoDowellStatic( ...
                model, mid, ALow, staticOptions);
            if ~midStatic.converged
                error("scanPinhoDowellFlutterWindows:transitionStatic", ...
                    "Static solve failed while refining lambda=%.9g.", mid);
            end
            midStability = pinhoDowellLinearStability( ...
                model, midStatic.A, mid);
            midState = midStability.maxReal > stabilityTolerance;
            if midState == lowState
                low = mid;
                ALow = midStatic.A;
            else
                high = mid;
                AHigh = midStatic.A;
            end
        end
        crossing = 0.5*(low+high);
    end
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
        starts(end+1, 1) = transitionLambda(k);
        leftBoundary(end+1, 1) = "onset";
    else
        ends(end+1, 1) = transitionLambda(k);
        rightBoundary(end+1, 1) = "restabilization";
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
