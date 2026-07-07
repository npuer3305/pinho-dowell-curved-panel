function geom = pinhoGeometryAt(surface, xi1, xi2, domain)
%PINHOGEOMETRYAT Pinho/ShellPy 风格的中面微分几何入口。
% 给定中面 R(xi1,xi2)，返回度量、曲率、Christoffel 符号和面积雅可比。
% 本函数保留原来的 b_{alpha beta}=n.R_,alpha beta 约定，同时补充
% ShellPy 三参数 Sanders-Koiter 分支使用的三维 Christoffel C^i_{j alpha}、
% curvature_mixed=C^alpha_{3 beta}、扩展逆度量和 C 的一阶导数。

geom = geometryCore(surface, xi1, xi2, domain);

% ShellPy 的二阶协变导数需要 (C^i_{j alpha})_,beta。这里用中心差分，
% 与 finiteSurfaceDerivatives 的几何差分阶次保持一致。
rel = getFieldOr(surface, "fdStep", 1.0e-5);
h1 = max(rel * domain.a, 1.0e-8);
h2 = max(rel * domain.b, 1.0e-8);

gp = geometryCore(surface, xi1 + h1, xi2, domain);
gm = geometryCore(surface, xi1 - h1, xi2, domain);
geom.dCext(:, :, :, 1) = (gp.Cext - gm.Cext) / (2.0 * h1);

gp = geometryCore(surface, xi1, xi2 + h2, domain);
gm = geometryCore(surface, xi1, xi2 - h2, domain);
geom.dCext(:, :, :, 2) = (gp.Cext - gm.Cext) / (2.0 * h2);
end

function geom = geometryCore(surface, xi1, xi2, domain)
%GEOMETRYCORE 单点几何核心；不递归计算 Christoffel 导数。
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

% ShellPy 记号 C^i_{j alpha}=A^i . A_{j,alpha}，i,j=1..3。
% A_1,A_2 为中面协变基，A_3=n；A^1,A^2 为倒基，A^3=n。
Cext = zeros(3, 3, 2);
for alpha = 1:2
    for beta = 1:2
        Cext(1:2, alpha, beta) = Gamma(:, alpha, beta);
        Cext(3, alpha, beta) = bCov(alpha, beta);
    end
end

% C^alpha_{3 beta}=a^alpha.n_,beta=-a^{alpha delta} b_{beta delta}。
curvatureMixed = zeros(2, 2);
for alpha = 1:2
    for beta = 1:2
        curvatureMixed(alpha, beta) = -sum(aCon(alpha, :) .* bCov(beta, :));
        Cext(alpha, 3, beta) = curvatureMixed(alpha, beta);
    end
end

gConExt = zeros(3, 3);
gConExt(1:2, 1:2) = aCon;
gConExt(3, 3) = 1.0;

geom.R = der.R;
geom.R1 = der.R1;
geom.R2 = der.R2;
geom.R11 = der.R11;
geom.R22 = der.R22;
geom.R12 = der.R12;
geom.aCov = aCov;
geom.aCon = aCon;
geom.gConExt = gConExt;
geom.bCov = bCov;
geom.normal = n;
geom.sqrtA = sqrtA;
geom.Gamma = Gamma;
geom.Cext = Cext;
geom.curvatureMixed = curvatureMixed;

% 常规曲率用于诊断；ShellPy shifter 使用 curvatureMixed 的迹和行列式。
geom.meanCurvature = 0.5 * trace(aCon * bCov);
geom.gaussianCurvature = det(aCon * bCov);
geom.shellpyTraceCurvature = trace(curvatureMixed);
geom.shellpyGaussianCurvature = det(curvatureMixed);
end

function value = getFieldOr(s, name, defaultValue)
%GETFIELDOR 读取可选字段。
if isfield(s, name) && ~isempty(s.(name))
    value = s.(name);
else
    value = defaultValue;
end
end
