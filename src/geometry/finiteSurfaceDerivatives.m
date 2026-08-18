function der = finiteSurfaceDerivatives(surface, xi1, xi2, domain)
%FINITESURFACEDERIVATIVES Surface position and first/second derivatives.
% Built-in flat, parabolic and cylindrical surfaces use exact derivatives.
% Only a user-supplied custom surface falls back to central differences.

kind = lower(string(surface.kind));
if ismember(kind, ["flat", "parabolic", "cylindrical", ...
        "cylindricalcrossflow"])
    der = analyticSurfaceDerivatives(surface, xi1, xi2, domain, kind);
    return;
end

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

function der = analyticSurfaceDerivatives(surface, xi1, xi2, domain, kind)
x0 = xi1 - 0.5 * domain.a;
y0 = xi2 - 0.5 * domain.b;

switch kind
    case "flat"
        z = 0.0;
        z1 = 0.0;
        z2 = 0.0;
        z11 = 0.0;
        z22 = 0.0;
        z12 = 0.0;

    case "parabolic"
        kx = getFieldOr(surface, "kx", ...
            8.0 * getFieldOr(surface, "Hx", 0.0) / domain.a^2);
        ky = getFieldOr(surface, "ky", ...
            8.0 * getFieldOr(surface, "Hy", 0.0) / domain.b^2);
        kxy = getFieldOr(surface, "kxy", ...
            4.0 * getFieldOr(surface, "Hxy", 0.0) / (domain.a*domain.b));
        z = 0.5*kx*x0^2 + 0.5*ky*y0^2 + kxy*x0*y0;
        z1 = kx*x0 + kxy*y0;
        z2 = ky*y0 + kxy*x0;
        z11 = kx;
        z22 = ky;
        z12 = kxy;

    case {"cylindrical", "cylindricalcrossflow"}
        radius = getFieldOr(surface, "radius", inf);
        axisName = lower(string(getFieldOr(surface, "axis", "xi1")));
        if kind == "cylindricalcrossflow"
            axisName = "xi2";
        end
        if ~ismember(axisName, ["xi1", "xi2"])
            error("finiteSurfaceDerivatives:cylinderAxis", ...
                "surface.axis must be 'xi1' or 'xi2'.");
        end
        if axisName == "xi1"
            coordinate = x0;
        else
            coordinate = y0;
        end
        if isinf(radius)
            z = 0.0;
            slope = 0.0;
            curvature = 0.0;
        else
            radicand = radius^2-coordinate^2;
            if radicand <= 0.0
                error("finiteSurfaceDerivatives:cylinderDomain", ...
                    "Cylindrical radius must exceed half the panel chord.");
            end
            root = sqrt(radicand);
            s = sign(radius);
            z = radius-s*root;
            slope = s*coordinate/root;
            curvature = s*radius^2/root^3;
        end
        if axisName == "xi1"
            z1 = slope;
            z2 = 0.0;
            z11 = curvature;
            z22 = 0.0;
        else
            z1 = 0.0;
            z2 = slope;
            z11 = 0.0;
            z22 = curvature;
        end
        z12 = 0.0;
end

der.R = [xi1; xi2; z];
der.R1 = [1.0; 0.0; z1];
der.R2 = [0.0; 1.0; z2];
der.R11 = [0.0; 0.0; z11];
der.R22 = [0.0; 0.0; z22];
der.R12 = [0.0; 0.0; z12];
end

function value = getFieldOr(s, name, defaultValue)
%GETFIELDOR 读取可选字段，不存在时使用默认值。
if isfield(s, name) && ~isempty(s.(name))
    value = s.(name);
else
    value = defaultValue;
end
end
