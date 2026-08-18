%% Ritz-order audit for the Amirzadegan-Dowell/Anderson curved panels
% The 2019 paper retained six streamwise and two spanwise-symmetric
% transverse functions.  This audit keeps the same two symmetric
% spanwise Pinho functions and increases only the streamwise Ritz order.
% It is deliberately separated from the full-window validation because
% it searches only the first instability and is intended as a truncation
% diagnostic, not as a replacement for the 0 <= lambda <= 2000 scan.

clear; close all; clc;

projectRoot = fileparts(fileparts(mfilename("fullpath")));
addpath(genpath(fullfile(projectRoot, "src")));

HOverH = [0.0; 7.9; 14.6; 22.5];
massRatio = [0.40; 0.13; 0.13; 0.11];
thicknessIn = [0.0082; 0.0076; 0.0082; 0.0077];
lambdaPaperFirst = [893; 350; 670; 590];
streamwiseOrders = [4; 6; 8; 10];
Mach = 2.81;

options.lambdaMin = 0.0;
options.lambdaMax = 2000.0;
options.scanStep = 20.0;
options.tolerance = 1.0;
options.maxBisections = 10;
options.stabilityTolerance = 1.0e-7;
options.staticTolerance = 1.0e-8;
options.staticMaxIterations = 50;
options.inplaneInertia = "neglect";

audit = table();
for caseId = 1:numel(HOverH)
    previousLambda = NaN;
    previousFrequency = NaN;
    for orderId = 1:numel(streamwiseOrders)
        mMax = streamwiseOrders(orderId);
        nMax = 3;
        cfg = andersonConfig(HOverH(caseId), massRatio(caseId), ...
            thicknessIn(caseId), Mach, mMax, nMax);
        model = buildCurvedPanelModel(cfg);

        % For the C-C one-dimensional Pinho set, odd n indices are
        % symmetric about the spanwise midline.  With nMax=3 this retains
        % two functions, matching the paper's transverse subspace size.
        options.transverseModeMask = mod(model.basis.n, 2) == 1;
        critical = findPinhoFlutterCriticalLambda(model, options);

        lambdaCritical = critical.lambda;
        frequencyHz = NaN;
        dominantM = NaN;
        dominantN = NaN;
        if isfinite(lambdaCritical)
            frequencyHz = abs(imag( ...
                critical.stability.leadingEigenvalue))/(2.0*pi);
            dominantM = critical.dominantWM;
            dominantN = critical.dominantWN;
        end

        lambdaChangePercent = relativeChangePercent( ...
            lambdaCritical, previousLambda);
        frequencyChangePercent = relativeChangePercent( ...
            frequencyHz, previousFrequency);
        errorPaperPercent = percentError( ...
            lambdaCritical, lambdaPaperFirst(caseId));

        one = table(HOverH(caseId), mMax, nMax, ...
            sum(options.transverseModeMask), lambdaPaperFirst(caseId), ...
            lambdaCritical, errorPaperPercent, frequencyHz, ...
            lambdaChangePercent, frequencyChangePercent, ...
            dominantM, dominantN, ...
            'VariableNames', {'H_over_h','mMax','nMax', ...
            'retainedTransverseModes','lambdaPaperFirst', ...
            'lambdaPinhoFirst','lambdaErrorPaperPercent', ...
            'frequencyPinhoHz','lambdaChangePercent', ...
            'frequencyChangePercent','dominantWM','dominantWN'});
        audit = [audit; one]; %#ok<AGROW>

        fprintf(['H/h=%4.1f, order=%2dx%d (symmetric w): ', ...
            'lambda=%9.3f, f=%8.3f Hz, mode=(%g,%g)\n'], ...
            HOverH(caseId), mMax, nMax, lambdaCritical, frequencyHz, ...
            dominantM, dominantN);
        previousLambda = lambdaCritical;
        previousFrequency = frequencyHz;
    end
end

outputDir = fullfile(projectRoot, "results", ...
    "amirzadegan2019_pinho_validation");
if ~isfolder(outputDir)
    mkdir(outputDir);
end
writetable(audit, fullfile(outputDir, ...
    "streamwise_order_convergence.csv"));
disp(audit);

function cfg = andersonConfig( ...
        HOverH, massRatio, thicknessIn, Mach, mMax, nMax)
inch = 0.0254;
cfg = pinhoFlutterPanelConfig("CCCC", HOverH, 100.0, mMax, nMax);
cfg.domain.a = 9.0*inch;
cfg.domain.b = cfg.domain.a;
cfg.material.h = thicknessIn*inch;
cfg.material.E = 103.4e9;
cfg.material.nu = 0.33;
cfg.material.rho = 8530.0;
cfg.material.ABD = [];
if HOverH == 0.0
    cfg.surface.kind = "flat";
else
    cfg.surface.kind = "parabolic";
    cfg.surface.Hx = -HOverH*cfg.material.h;
    cfg.surface.Hy = 0.0;
    cfg.surface.Hxy = 0.0;
end
cfg.aero.Mach = Mach;
beta = sqrt(Mach^2-1.0);
pistonFactor = (Mach^2-2.0)/(Mach^2-1.0);
cfg.aero.nondimDampingParameter = ...
    massRatio/beta*pistonFactor^2;
abd = makeABD(cfg.material);
cfg.aero.dynamicPressure = 100.0*abd.D(1, 1)*beta ...
    /(2.0*cfg.domain.a^3);
cfg.loads.pressure = 0.0;
cfg.structural.zeta = 0.0;
cfg.nonlinear.kinematics = "fullGreenLagrange";
end

function value = percentError(modelValue, referenceValue)
if isfinite(modelValue) && isfinite(referenceValue) ...
        && referenceValue ~= 0.0
    value = 100.0*(modelValue-referenceValue)/referenceValue;
else
    value = NaN;
end
end

function value = relativeChangePercent(current, previous)
if isfinite(current) && isfinite(previous) && previous ~= 0.0
    value = 100.0*(current-previous)/abs(previous);
else
    value = NaN;
end
end
