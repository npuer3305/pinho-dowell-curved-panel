function geom = pinhoGeometryAt(surface, xi1, xi2, domain)
%PINHOGEOMETRYAT Differential geometry used by the Pinho Ritz shell framework.
% Pinho 方法的关键入口：只需给定中面位置矢量，即可自动得到壳几何量。
%
% For the middle surface R(xi1, xi2), this returns covariant base vectors
% a_alpha, metric a_{alpha beta}, curvature b_{alpha beta}, Christoffel
% symbols Gamma^gamma_{alpha beta}, and sqrt(a).

der = finiteSurfaceDerivatives(surface, xi1, xi2, domain);

% 协变基向量 a1、a2 及单位法向 n。
a1 = der.R1;
a2 = der.R2;
cross12 = cross(a1, a2);
sqrtA = norm(cross12);
if sqrtA <= eps
    error("pinhoGeometryAt:singular", "Singular middle-surface mapping.");
end
n = cross12 / sqrtA;

% 第一基本形式 a_{alpha beta} 及其逆 a^{alpha beta}。
aCov = [dot(a1, a1), dot(a1, a2); dot(a2, a1), dot(a2, a2)];
aCon = inv(aCov);

% 第二基本形式 b_{alpha beta}=n.R_,alpha beta，描述中面曲率。
bCov = [dot(n, der.R11), dot(n, der.R12); dot(n, der.R12), dot(n, der.R22)];

Raa = cell(2, 2);
Raa{1, 1} = der.R11;
Raa{1, 2} = der.R12;
Raa{2, 1} = der.R12;
Raa{2, 2} = der.R22;

Gamma = zeros(2, 2, 2);
base = [a1, a2];
% Christoffel 符号 Gamma^gamma_{alpha beta}，用于协变导数。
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
% 平均曲率和高斯曲率仅用于诊断或后处理。
geom.meanCurvature = 0.5 * trace(aCon * bCov);
geom.gaussianCurvature = det(aCon * bCov);
end
