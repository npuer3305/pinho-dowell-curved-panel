function R = surfacePoint(surface, xi1, xi2, domain)
%SURFACEPOINT Middle-surface position vector R(xi1, xi2).
% 根据曲面类型返回中面位置矢量 R=[x;y;z]。

kind = lower(string(surface.kind));

switch kind
    case "flat"
        % 平板退化情形：z=0，所有曲率为零。
        z = 0.0;

    case "parabolic"
        % 抛物曲面：Hx、Hy、Hxy 用矢高换算为近似曲率系数。
        x0 = xi1 - 0.5 * domain.a;
        y0 = xi2 - 0.5 * domain.b;
        kx = getFieldOr(surface, "kx", 8.0 * getFieldOr(surface, "Hx", 0.0) / domain.a^2);
        ky = getFieldOr(surface, "ky", 8.0 * getFieldOr(surface, "Hy", 0.0) / domain.b^2);
        kxy = getFieldOr(surface, "kxy", 4.0 * getFieldOr(surface, "Hxy", 0.0) / (domain.a * domain.b));
        z = 0.5 * kx * x0^2 + 0.5 * ky * y0^2 + kxy * x0 * y0;

    case {"cylindrical", "cylindricalcrossflow"}
        % 圆柱曲面：默认沿 xi1 方向弯曲，radius 的符号控制凸凹方向。
        axisName = lower(string(getFieldOr(surface, "axis", "xi1")));
        if kind == "cylindricalcrossflow"
            axisName = "xi2";
        end
        if axisName == "xi1"
            coordinate = xi1 - 0.5 * domain.a;
        elseif axisName == "xi2"
            coordinate = xi2 - 0.5 * domain.b;
        else
            error("surfacePoint:cylinderAxis", ...
                "surface.axis must be 'xi1' or 'xi2'.");
        end
        radius = getFieldOr(surface, "radius", inf);
        if isinf(radius)
            z = 0.0;
        else
            if abs(coordinate) >= abs(radius)
                error("surfacePoint:cylinderDomain", ...
                    "Cylindrical radius must exceed half the panel chord.");
            end
            z = radius - sign(radius) ...
                * sqrt(radius^2-coordinate^2);
        end

    case "custom"
        % 自定义曲面：由用户函数句柄直接给出 R(xi1,xi2)。
        if ~isfield(surface, "customR") || isempty(surface.customR)
            error("surfacePoint:custom", "surface.customR must be a function handle.");
        end
        R = surface.customR(xi1, xi2);
        R = R(:);
        if numel(R) ~= 3
            error("surfacePoint:customSize", "customR must return a 3-vector.");
        end
        return;

    otherwise
        error("surfacePoint:kind", "Unknown surface kind '%s'.", kind);
end

% 参数域坐标直接作为 x、y，z 由曲面方程给出。
R = [xi1; xi2; z];
end

function value = getFieldOr(s, name, defaultValue)
%GETFIELDOR 读取可选字段，不存在时使用默认值。
if isfield(s, name) && ~isempty(s.(name))
    value = s.(name);
else
    value = defaultValue;
end
end
