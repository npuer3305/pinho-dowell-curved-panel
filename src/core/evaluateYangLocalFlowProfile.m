function local = evaluateYangLocalFlowProfile(profile, xi, eta)
%EVALUATEYANGLOCALFLOWPROFILE Interpolate normalized Yang mean-flow fields.
%
% xi and eta are normalized planform coordinates in [0,1].  A profile may
% be streamwise-only (scalar eta) or a tensor-product 2-D CFD table whose
% fields have size numel(xiGrid)-by-numel(etaGrid).

required = ["xi","slopeRatio","dampingRatio", ...
    "staticSlopeEquivalent"];
for name = required
    if ~isfield(profile, name)
        error("evaluateYangLocalFlowProfile:field", ...
            "The local-flow profile is missing field '%s'.", name);
    end
end
if nargin < 3 || isempty(eta)
    eta = 0.5;
end
xi = min(max(xi, 0.0), 1.0);
eta = min(max(eta, 0.0), 1.0);

local.slopeRatio = interpolateField( ...
    profile, "slopeRatio", xi, eta);
local.dampingRatio = interpolateField( ...
    profile, "dampingRatio", xi, eta);
local.staticSlopeEquivalent = interpolateField( ...
    profile, "staticSlopeEquivalent", xi, eta);
local.flowAngle = interpolateField( ...
    profile, "flowAngle", xi, eta, 0.0);
end

function value = interpolateField( ...
        profile, fieldName, xi, eta, defaultValue)
if nargin < 6
    defaultValue = [];
end
if ~isfield(profile, fieldName) || isempty(profile.(fieldName))
    if isempty(defaultValue)
        error("evaluateYangLocalFlowProfile:field", ...
            "The local-flow profile is missing field '%s'.", fieldName);
    end
    value = defaultValue;
    return;
end
field = profile.(fieldName);
xGrid = profile.xi(:);
hasTwoDimensions = isfield(profile, "eta") ...
    && numel(profile.eta) > 1;
if hasTwoDimensions
    yGrid = profile.eta(:);
    expected = [numel(xGrid), numel(yGrid)];
    if ~isequal(size(field), expected)
        error("evaluateYangLocalFlowProfile:size", ...
            "Field '%s' must have size %d-by-%d.", ...
            fieldName, expected(1), expected(2));
    end
    value = interp2(yGrid, xGrid, field, eta, xi, "linear");
elseif isscalar(field)
    value = field;
else
    if numel(field) ~= numel(xGrid)
        error("evaluateYangLocalFlowProfile:size", ...
            "Streamwise field '%s' must have numel(profile.xi) entries.", ...
            fieldName);
    end
    value = interp1(xGrid, field(:), xi, "linear");
end
end
