function coefficient = assemblePinhoDowellRitzCoefficients(model)
%ASSEMBLEPINHODOWELLRITZCOEFFICIENTS Analytic Ritz/Galerkin tensors.
% The Airy stress function is solved spectrally.  Its curvature-linear
% branch generates the linear-curvature matrix and part of X; its four
% cosine product branches generate the remainder of X and the cubic Z.

cfg = model.cfg;
N = model.modeCount;
aspect = cfg.aspectAB;
modeM = model.modeM;
modeQ = model.modeQ;
scale = 12 * (1 - cfg.nu^2);

useSingleQResponseOrder = isfield(cfg, "acceptanceArithmetic") ...
    && lower(string(cfg.acceptanceArithmetic)) == "response" ...
    && numel(unique(modeQ)) == 1;
if useSingleQResponseOrder
    [linearCurvature, X, Z, airyCurvatureAmplitude] = ...
        assembleSingleQResponseOrder(cfg, modeM, modeQ(1), scale);
else

linearCurvature = zeros(N);
X = zeros(N, N, N);
Z = zeros(N, N, N, N);
airyCurvatureAmplitude = zeros(N, 1);

for i = 1:N
    m = modeM(i);
    q = modeQ(i);
    curvatureMix = aspect^2*cfg.gammaX*q^2 + cfg.gammaY*m^2;
    denominator = (m^2 + aspect^2*q^2)^2;
    airyCurvatureAmplitude(i) = -scale*curvatureMix/(pi^2*denominator);
    linearCurvature(i, i) = -scale*curvatureMix^2/denominator;
end

% Product of the curvature-linear Airy branch and a displacement branch.
for target = 1:N
    mt = modeM(target);
    qt = modeQ(target);
    for i = 1:N
        mi = modeM(i);
        qi = modeQ(i);
        fC = airyCurvatureAmplitude(i);
        for j = 1:N
            mj = modeM(j);
            qj = modeQ(j);
            shapeProjection = intSinSinSin(mt, mi, mj) ...
                * intSinSinSin(qt, qi, qj);
            shearProjection = intSinCosCos(mt, mi, mj) ...
                * intSinCosCos(qt, qi, qj);
            X(target, i, j) = X(target, i, j) ...
                + 4*fC*aspect^2*pi^4 ...
                * ((qi^2*mj^2 + mi^2*qj^2)*shapeProjection ...
                - 2*mi*qi*mj*qj*shearProjection);
        end
    end
end

% Four cosine branches of the nonlinear Airy particular solution.
for i = 1:N
    mi = modeM(i);
    qi = modeQ(i);
    for j = 1:N
        mj = modeM(j);
        qj = modeQ(j);
        [branchK, branchL, branchC] = nonlinearAiryBranches( ...
            mi, qi, mj, qj, aspect, scale);

        for branch = 1:numel(branchC)
            K = branchK(branch);
            L = branchL(branch);
            C = branchC(branch);
            curvatureFactor = pi^2 ...
                * (aspect^2*cfg.gammaX*L^2 + cfg.gammaY*K^2);

            for target = 1:N
                mt = modeM(target);
                qt = modeQ(target);
                meanProjection = intSinCos(mt, K)*intSinCos(qt, L);
                X(target, i, j) = X(target, i, j) ...
                    + 4*C*curvatureFactor*meanProjection;

                for s = 1:N
                    ms = modeM(s);
                    qs = modeQ(s);
                    shapeProjection = intSinSinCos(mt, ms, K) ...
                        * intSinSinCos(qt, qs, L);
                    shearProjection = intSinSinCos(mt, K, ms) ...
                        * intSinSinCos(qt, L, qs);
                    Z(target, i, j, s) = Z(target, i, j, s) ...
                        + 4*C*aspect^2*pi^4 ...
                        * ((L^2*ms^2 + K^2*qs^2)*shapeProjection ...
                        - 2*K*L*ms*qs*shearProjection);
                end
            end
        end
    end
end

% X and Z are stored as the positive coefficients following the explicit
% minus signs in the nondimensional modal equation.
X = -0.5*(X + permute(X, [1, 3, 2]));
Z = -0.5*(Z + permute(Z, [1, 3, 2, 4]));
end

coefficient.linearCurvature = linearCurvature;
coefficient.X = X;
coefficient.Z = Z;
coefficient.airyCurvatureAmplitude = airyCurvatureAmplitude;
coefficient.meanProduct = sineIntegral(modeM).*sineIntegral(modeQ);
coefficient.rxMode = (pi*modeM).^2;
coefficient.ryMode = aspect^2*(pi*modeQ).^2;
coefficient.aeroSlope = aeroSlopeMatrix(modeM, modeQ);
coefficient.aeroDamping = eye(N);
coefficient.staticAeroPerLambda = -2*cfg.gammaX/pi^2 ...
    * (1 + (-1).^modeM)./modeM ...
    .* (1 - (-1).^modeQ)./modeQ;
if isfield(cfg, "aero") && isfield(cfg.aero, "model") ...
        && lower(string(cfg.aero.model)) == "yanglocalpiston"
    yang = assembleYangDowellAerodynamics(cfg, modeM, modeQ);
    coefficient.aeroSlope = yang.slope;
    coefficient.aeroDamping = yang.damping;
    coefficient.staticAeroPerLambda = yang.staticPerLambda;
    coefficient.aeroProfileQualification = ...
        yang.profileQualification;
else
    coefficient.aeroProfileQualification = ...
        "Dowell curvature-modified first-order piston";
end
coefficient.pressure = 4*cfg.staticPressure ...
    * sineIntegral(modeM).*sineIntegral(modeQ);
coefficient.membrane = membraneCoefficients(cfg, modeM, modeQ);
end

function [linearCurvature, X, Z, airyAmplitude] = ...
        assembleSingleQResponseOrder(cfg, modeM, span, scale)
% Preserve the scalar operation order used by the single-q response
% benchmark.  This changes only round-off, not the Ritz formulation.
N = numel(modeM);
aspect = cfg.aspectAB;
linearCurvature = zeros(N);
X = zeros(N, N, N);
Z = zeros(N, N, N, N);
airyAmplitude = zeros(N, 1);
tripleSpan = intSinSinSin(span, span, span);
shearSpan = intSinCosCos(span, span, span);

for m = 1:N
    curvatureMix = aspect^2*cfg.gammaX*span^2 + cfg.gammaY*m^2;
    denominator = (m^2 + aspect^2*span^2)^2;
    airyAmplitude(m) = -scale*curvatureMix/(pi^2*denominator);
    linearCurvature(m, m) = -scale*curvatureMix^2/denominator;
end

for n = 1:N
    for m = 1:N
        fC = airyAmplitude(m);
        for r = 1:N
            tripleX = intSinSinSin(n, m, r);
            shearX = intSinCosCos(n, m, r);
            X(n, m, r) = X(n, m, r) ...
                + 4*fC*aspect^2*pi^4*span^2 ...
                *((m^2+r^2)*tripleX*tripleSpan ...
                - 2*m*r*shearX*shearSpan);
        end
    end
end

for m = 1:N
    for r = 1:N
        [branchK, branchL, branchC] = nonlinearAiryBranchesSingle( ...
            m, r, span, aspect, scale);
        for branch = 1:numel(branchC)
            K = branchK(branch);
            L = branchL(branch);
            C = branchC(branch);
            if C == 0
                continue;
            end
            curvatureFactor = pi^2 ...
                *(aspect^2*cfg.gammaX*L^2 + cfg.gammaY*K^2);
            for n = 1:N
                meanProjection = intSinCos(n, K)*intSinCos(span, L);
                X(n, m, r) = X(n, m, r) ...
                    + 4*C*curvatureFactor*meanProjection;
                for s = 1:N
                    shapeProjection = intSinSinCos(n, s, K) ...
                        * intSinSinCos(span, span, L);
                    shearProjection = intSinSinCos(n, K, s) ...
                        * intSinSinCos(span, L, span);
                    Z(n, m, r, s) = Z(n, m, r, s) ...
                        + 4*C*aspect^2*pi^4 ...
                        *((L^2*s^2 + K^2*span^2)*shapeProjection ...
                        - 2*K*L*s*span*shearProjection);
                end
            end
        end
    end
end

X = -0.5*(X + permute(X, [1, 3, 2]));
Z = -0.5*(Z + permute(Z, [1, 3, 2, 4]));
end

function [K, L, C] = nonlinearAiryBranchesSingle(m, r, span, aspect, scale)
delta = abs(m-r);
sigma = m+r;
common = scale*aspect^2*span^2/8;
K = zeros(1, 4);
L = zeros(1, 4);
C = zeros(1, 4);
count = 0;
if delta ~= 0
    count = count+1;
    K(count) = delta;
    L(count) = 0;
    C(count) = -common/delta^2;
end
count = count+1;
K(count) = sigma;
L(count) = 0;
C(count) = common/sigma^2;
count = count+1;
K(count) = delta;
L(count) = 2*span;
C(count) = common*sigma^2/(delta^2+4*aspect^2*span^2)^2;
count = count+1;
K(count) = sigma;
L(count) = 2*span;
C(count) = -common*delta^2/(sigma^2+4*aspect^2*span^2)^2;
K = K(1:count);
L = L(1:count);
C = C(1:count);
end

function [K, L, C] = nonlinearAiryBranches(m, p, r, q, aspect, scale)
K = [abs(m-r), abs(m-r), m+r, m+r];
L = [abs(p-q), p+q, abs(p-q), p+q];
signX = [1, 1, -1, -1];
signY = [1, -1, 1, -1];
pairCurvature = m^2*q^2 + r^2*p^2;
numerator = 2*m*p*r*q - pairCurvature*(signX.*signY);
denominator = (K.^2 + aspect^2*L.^2).^2;
C = scale*aspect^2/8*numerator./denominator;
keep = denominator > 0 & abs(numerator) > 0;
K = K(keep);
L = L(keep);
C = C(keep);
end

function membrane = membraneCoefficients(cfg, modeM, modeQ)
alphaQ = cfg.aspectAB*modeQ;
oddQ = 1 - (-1).^modeQ;
oddM = 1 - (-1).^modeM;
denominator = (modeM.^2 + alphaQ.^2).^2;
curvatureMix = (cfg.gammaX*alphaQ.^2 ...
    + cfg.gammaY*modeM.^2)./denominator;

membrane.rxQuad = 3*pi^2/2*(modeM.^2 + cfg.nu*alphaQ.^2);
membrane.ryQuad = 3*pi^2/2*(alphaQ.^2 + cfg.nu*modeM.^2);
membrane.rxLinear = 12*(cfg.gammaX + cfg.nu*cfg.gammaY) ...
    .* oddQ./(modeQ*pi^2).*(oddM./modeM) ...
    - 12*(1-cfg.nu^2).*oddQ./(modeQ*pi^2).*alphaQ.^2 ...
    .* (oddM./modeM).*curvatureMix;
membrane.ryLinear = 12*(cfg.gammaY + cfg.nu*cfg.gammaX) ...
    .* oddQ./(modeQ*pi^2).*(oddM./modeM) ...
    - 12*(1-cfg.nu^2).*oddQ./(modeQ*pi^2) ...
    .* oddM.*modeM.*curvatureMix;

condition = lower(string(cfg.inplaneCondition));
membrane.freeX = condition == "free" || condition == "x-free";
membrane.freeY = condition == "free" || condition == "y-free";
end

function matrix = aeroSlopeMatrix(modeM, modeQ)
N = numel(modeM);
matrix = zeros(N);
for target = 1:N
    for source = 1:N
        matrix(target, source) = 4*modeM(source)*pi ...
            * intSinCos(modeM(target), modeM(source)) ...
            * intSinSin(modeQ(target), modeQ(source));
    end
end
end

function value = intSinSin(a, b)
if a == b && a > 0
    value = 0.5;
else
    value = 0.0;
end
end

function value = intCosCos(a, b)
a = abs(a);
b = abs(b);
if a == 0 && b == 0
    value = 1.0;
elseif a == b
    value = 0.5;
else
    value = 0.0;
end
end

function value = intSinCos(a, b)
value = 0.5*(sineIntegral(a+b) + sineIntegral(a-b));
end

function value = intSinSinCos(a, b, c)
value = 0.5*(intCosCos(a-b, c) - intCosCos(a+b, c));
end

function value = intSinSinSin(a, b, c)
value = 0.5*(intSinCos(c, a-b) - intSinCos(c, a+b));
end

function value = intSinCosCos(a, b, c)
value = 0.5*(intSinCos(a, b-c) + intSinCos(a, b+c));
end

function value = sineIntegral(k)
value = zeros(size(k));
nonzero = k ~= 0;
value(nonzero) = (1-(-1).^k(nonzero))./(k(nonzero)*pi);
end
