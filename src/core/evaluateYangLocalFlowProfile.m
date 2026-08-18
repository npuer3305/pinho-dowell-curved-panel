function local = evaluateYangLocalFlowProfile(profile, xi, eta)
%EVALUATEYANGLOCALFLOWPROFILE 插值归一化Yang 平均流场。
%
% xi 和 eta 是 [0,1] 中的归一化平面坐标。  个人资料可以
% 既可采用纯流向剖面（eta 为标量），也可采用张量积二维 CFD 表；其
% 字段的大小为numel(xiGrid)-by-numel(etaGrid)。

required = ["xi","slopeRatio","dampingRatio", ...
    "staticSlopeEquivalent"];
for name = required
    if ~isfield(profile, name)
        error("evaluateYangLocalFlowProfile:field", ...
            "局部流剖面缺少字段“%s”。", name);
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
            "局部流剖面缺少字段“%s”。", fieldName);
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
            "字段“%s”的尺寸必须为%d × %d。", ...
            fieldName, expected(1), expected(2));
    end
    value = interp2(yGrid, xGrid, field, eta, xi, "linear");
elseif isscalar(field)
    value = field;
else
    if numel(field) ~= numel(xGrid)
        error("evaluateYangLocalFlowProfile:size", ...
            "流向字段“%s”必须具有numel(profile.xi) 个条目。", ...
            fieldName);
    end
    value = interp1(xGrid, field(:), xi, "linear");
end
end
