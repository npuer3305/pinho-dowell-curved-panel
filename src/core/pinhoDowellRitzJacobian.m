function J = pinhoDowellRitzJacobian(model, A, lambda)
%PINHODOWELLRITZJACOBIAN Exact displacement Jacobian of the modal RHS.

if nargin < 3 || isempty(lambda)
    lambda = model.cfg.lambda;
end
A = A(:);
N = model.modeCount;
coefficient = model.coefficient;
alphaQ = model.cfg.aspectAB*model.modeQ;

J = -diag(pi^4*(model.modeM.^2 + alphaQ.^2).^2);
J = J + coefficient.linearCurvature ...
    - lambda*coefficient.aeroSlope;

if useResponseArithmetic(model)
    for n = 1:N
        for k = 1:N
            pairDerivative = 0.0;
            cubicDerivative = 0.0;
            for r = 1:N
                pairDerivative = pairDerivative ...
                    + coefficient.X(n,k,r)*A(r) ...
                    + coefficient.X(n,r,k)*A(r);
                for s = 1:N
                    cubicDerivative = cubicDerivative ...
                        + coefficient.Z(n,k,r,s)*A(r)*A(s) ...
                        + coefficient.Z(n,r,k,s)*A(r)*A(s) ...
                        + coefficient.Z(n,r,s,k)*A(r)*A(s);
                end
            end
            J(n,k) = J(n,k)-pairDerivative-cubicDerivative;
        end
    end
else
    pairVector = reshape(A*A.', [], 1);
    for k = 1:N
        pairDerivative = (reshape(coefficient.X(:, k, :), N, N) ...
            + coefficient.X(:, :, k))*A;
        cubicDerivative = ...
            reshape(coefficient.Z(:, k, :, :), N, N^2)*pairVector ...
            + reshape(coefficient.Z(:, :, k, :), N, N^2)*pairVector ...
            + reshape(coefficient.Z(:, :, :, k), N, N^2)*pairVector;
        J(:, k) = J(:, k) - pairDerivative - cubicDerivative;
    end
end

[Rx, Ry, dRx, dRy] = pinhoDowellMembraneResultants(model, A);
J = J - diag(Rx*coefficient.rxMode) ...
    - (coefficient.rxMode.*A)*dRx.';
J = J - diag(Ry*coefficient.ryMode) ...
    - (coefficient.ryMode.*A)*dRy.';
J = J - 4*coefficient.meanProduct ...
    * (model.cfg.gammaX*dRx.' + model.cfg.gammaY*dRy.');
end

function yes = useResponseArithmetic(model)
yes = isfield(model.cfg, "acceptanceArithmetic") ...
    && lower(string(model.cfg.acceptanceArithmetic)) == "response";
end
