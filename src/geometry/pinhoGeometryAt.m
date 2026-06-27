function geom = pinhoGeometryAt(surface, xi1, xi2, domain)
%PINHOGEOMETRYAT Differential geometry used by the Pinho Ritz shell framework.
%
% For the middle surface R(xi1, xi2), this returns covariant base vectors
% a_alpha, metric a_{alpha beta}, curvature b_{alpha beta}, Christoffel
% symbols Gamma^gamma_{alpha beta}, and sqrt(a).

der = finiteSurfaceDerivatives(surface, xi1, xi2, domain);

a1 = der.R1;
a2 = der.R2;
cross12 = cross(a1, a2);
sqrtA = norm(cross12);
if sqrtA <= eps
    error("pinhoGeometryAt:singular", "Singular middle-surface mapping.");
end
n = cross12 / sqrtA;

aCov = [dot(a1, a1), dot(a1, a2); dot(a2, a1), dot(a2, a2)];
aCon = inv(aCov);

bCov = [dot(n, der.R11), dot(n, der.R12); dot(n, der.R12), dot(n, der.R22)];

Raa = cell(2, 2);
Raa{1, 1} = der.R11;
Raa{1, 2} = der.R12;
Raa{2, 1} = der.R12;
Raa{2, 2} = der.R22;

Gamma = zeros(2, 2, 2);
base = [a1, a2];
for gamma = 1:2
    for alpha = 1:2
        for beta = 1:2
            value = 0.0;
            for delta = 1:2
                value = value + aCon(gamma, delta) * dot(base(:, delta), Raa{alpha, beta});
            end
            Gamma(gamma, alpha, beta) = value;
        end
    end
end

geom.R = der.R;
geom.R1 = der.R1;
geom.R2 = der.R2;
geom.R11 = der.R11;
geom.R22 = der.R22;
geom.R12 = der.R12;
geom.aCov = aCov;
geom.aCon = aCon;
geom.bCov = bCov;
geom.normal = n;
geom.sqrtA = sqrtA;
geom.Gamma = Gamma;
geom.meanCurvature = 0.5 * trace(aCon * bCov);
geom.gaussianCurvature = det(aCon * bCov);
end
