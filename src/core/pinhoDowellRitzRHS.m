function acceleration = pinhoDowellRitzRHS(model, A, velocity, lambda)
%PINHODOWELLRITZRHS Nondimensional modal acceleration.

if nargin < 4 || isempty(lambda)
    lambda = model.cfg.lambda;
end
A = A(:);
velocity = velocity(:);
N = model.modeCount;
if numel(A) ~= N || numel(velocity) ~= N
    error("pinhoDowellRitzRHS:size", ...
        "Displacement and velocity must each contain %d entries.", N);
end

coefficient = model.coefficient;
alphaQ = model.cfg.aspectAB*model.modeQ;
bending = -pi^4*(model.modeM.^2 + alphaQ.^2).^2.*A;

if useResponseArithmetic(model)
    pairForce = zeros(N, 1);
    cubicForce = zeros(N, 1);
    for n = 1:N
        pairSum = 0.0;
        cubicSum = 0.0;
        for m = 1:N
            for r = 1:N
                pairSum = pairSum + coefficient.X(n,m,r)*A(m)*A(r);
                for s = 1:N
                    cubicSum = cubicSum ...
                        + coefficient.Z(n,m,r,s)*A(m)*A(r)*A(s);
                end
            end
        end
        pairForce(n) = -pairSum;
        cubicForce(n) = -cubicSum;
    end
else
    pairProduct = A*A.';
    cubicProduct = reshape(A, [N, 1, 1]) ...
        .* reshape(A, [1, N, 1]).*reshape(A, [1, 1, N]);
    pairForce = -reshape(coefficient.X, N, N^2)*pairProduct(:);
    cubicForce = -reshape(coefficient.Z, N, N^3)*cubicProduct(:);
end

[Rx, Ry] = pinhoDowellMembraneResultants(model, A);
averageMembrane = -Rx*coefficient.rxMode.*A ...
    - Ry*coefficient.ryMode.*A ...
    - 4*(Rx*model.cfg.gammaX + Ry*model.cfg.gammaY) ...
    * coefficient.meanProduct;

aeroDamping = sqrt(max(lambda, 0)*max(model.cfg.muOverM, 0));
dampingMatrix = eye(N);
if isfield(coefficient, "aeroDamping")
    dampingMatrix = coefficient.aeroDamping;
end
aerodynamic = -lambda*(coefficient.aeroSlope*A) ...
    - aeroDamping*(dampingMatrix*velocity) ...
    - model.cfg.structuralDamping*velocity;
staticAero = lambda*coefficient.staticAeroPerLambda;

acceleration = bending + coefficient.linearCurvature*A ...
    + pairForce + cubicForce + averageMembrane ...
    + aerodynamic + staticAero + coefficient.pressure;
end

function yes = useResponseArithmetic(model)
yes = isfield(model.cfg, "acceptanceArithmetic") ...
    && lower(string(model.cfg.acceptanceArithmetic)) == "response";
end
