function R = surfacePoint(surface, xi1, xi2, domain)
%SURFACEPOINT Middle-surface position vector R(xi1, xi2).

kind = lower(string(surface.kind));

switch kind
    case "flat"
        z = 0.0;

    case "parabolic"
        x0 = xi1 - 0.5 * domain.a;
        y0 = xi2 - 0.5 * domain.b;
        kx = getFieldOr(surface, "kx", 8.0 * getFieldOr(surface, "Hx", 0.0) / domain.a^2);
        ky = getFieldOr(surface, "ky", 8.0 * getFieldOr(surface, "Hy", 0.0) / domain.b^2);
        kxy = getFieldOr(surface, "kxy", 4.0 * getFieldOr(surface, "Hxy", 0.0) / (domain.a * domain.b));
        z = 0.5 * kx * x0^2 + 0.5 * ky * y0^2 + kxy * x0 * y0;

    case "cylindrical"
        x0 = xi1 - 0.5 * domain.a;
        radius = getFieldOr(surface, "radius", inf);
        if isinf(radius)
            z = 0.0;
        else
            z = radius - sign(radius) * sqrt(max(radius^2 - x0^2, 0.0));
        end

    case "custom"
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

R = [xi1; xi2; z];
end

function value = getFieldOr(s, name, defaultValue)
if isfield(s, name) && ~isempty(s.(name))
    value = s.(name);
else
    value = defaultValue;
end
end
