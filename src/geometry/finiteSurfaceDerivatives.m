function der = finiteSurfaceDerivatives(surface, xi1, xi2, domain)
%FINITESURFACEDERIVATIVES Central differences of R and its first/second derivatives.
% 用中心差分计算中面位置矢量的一阶、二阶偏导。

% fdStep 为相对步长；这里按参数域尺寸换算成实际差分步长。
rel = getFieldOr(surface, "fdStep", 1.0e-5);
h1 = max(rel * domain.a, 1.0e-8);
h2 = max(rel * domain.b, 1.0e-8);

% 九点模板足够得到 R_,1、R_,2、R_,11、R_,22、R_,12。
R00 = surfacePoint(surface, xi1, xi2, domain);
Rp1 = surfacePoint(surface, xi1 + h1, xi2, domain);
Rm1 = surfacePoint(surface, xi1 - h1, xi2, domain);
Rp2 = surfacePoint(surface, xi1, xi2 + h2, domain);
Rm2 = surfacePoint(surface, xi1, xi2 - h2, domain);
Rpp = surfacePoint(surface, xi1 + h1, xi2 + h2, domain);
Rpm = surfacePoint(surface, xi1 + h1, xi2 - h2, domain);
Rmp = surfacePoint(surface, xi1 - h1, xi2 + h2, domain);
Rmm = surfacePoint(surface, xi1 - h1, xi2 - h2, domain);

% 一阶导数和二阶导数，供 Pinho 几何量计算使用。
der.R = R00;
der.R1 = (Rp1 - Rm1) / (2.0 * h1);
der.R2 = (Rp2 - Rm2) / (2.0 * h2);
der.R11 = (Rp1 - 2.0 * R00 + Rm1) / h1^2;
der.R22 = (Rp2 - 2.0 * R00 + Rm2) / h2^2;
der.R12 = (Rpp - Rpm - Rmp + Rmm) / (4.0 * h1 * h2);
end

function value = getFieldOr(s, name, defaultValue)
%GETFIELDOR 读取可选字段，不存在时使用默认值。
if isfield(s, name) && ~isempty(s.(name))
    value = s.(name);
else
    value = defaultValue;
end
end
