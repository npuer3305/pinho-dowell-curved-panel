function model = buildPinhoDowellRitzModel(cfg)
%BUILDPINHODOWELLRITZMODEL 组装独立浅壳Ritz ROM。
% Pinho等。提供位置向量几何，三参数
% Sanders-Koiter 运动学，可分离Ritz 膨胀和固定能量
% 离散化。  对于 Dowell 接受情况，这些方程是
% 专门针对
% W = 总和 A_mq sin(m*pi*xi) sin(q*pi*eta),
% 并通过 von Kármán 兼容性方程和一阶增强
% 活塞空气动力学。  这里没有调用规范的Dowell脚本。

if nargin < 1 || isempty(cfg)
    cfg = defaultPinhoDowellConfig();
end

required = ["nu", "streamwiseModes", "spanwiseModes", "aspectAB", ...
    "gammaX", "gammaY", "lambda", "muOverM", ...
    "inplaneCondition", "staticPressure", "structuralDamping"];
for name = required
    if ~isfield(cfg, name)
        error("buildPinhoDowellRitzModel:missingField", ...
            "配置字段“%s”是必需的。", name);
    end
end

validateattributes(cfg.streamwiseModes, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'integer', 'positive'});
qModes = unique(cfg.spanwiseModes(:).', 'stable');
if isempty(qModes) || any(~isfinite(qModes)) || any(qModes < 1) ...
        || any(qModes ~= floor(qModes))
    error("buildPinhoDowellRitzModel:spanwiseModes", ...
        "spanwiseModes 必须包含正整数。");
end
validateattributes(cfg.aspectAB, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'positive'});
validateattributes(cfg.nu, {'numeric'}, ...
    {'real', 'finite', 'scalar', '>', -1, '<', 0.5});

[mGrid, qGrid] = ndgrid((1:cfg.streamwiseModes).', qModes);
model.cfg = cfg;
model.modeM = mGrid(:);
model.modeQ = qGrid(:);
model.modeCount = numel(model.modeM);
model.mass = eye(model.modeCount);
model.coefficient = assemblePinhoDowellRitzCoefficients(model);

% 初始浅曲板上升，按厚度标准化。  将军
% 维位置向量几何仍然可以通过
% buildCurvedPanelModel;这种闭式约简只需要Gamma_x/y。
model.initialRiseOverThickness = @(xi, eta) ...
    0.5*cfg.gammaX*xi.*(1-xi) ...
    + 0.5*cfg.gammaY/cfg.aspectAB^2*eta.*(1-eta);

model.initialPerturbation = makeInitialVector(cfg, model.modeM, model.modeQ);
model.initialVelocity = readInitial(cfg, "velocity", model.modeCount);
model.formulation = "Pinho-2026 Sanders-Koiter Ritz + Dowell shallow-shell extension";
end

function value = makeInitialVector(cfg, modeM, modeQ)
n = numel(modeM);
value = readInitial(cfg, "perturbation", n);
if any(value)
    return;
end
if isfield(cfg, "initial") && isfield(cfg.initial, "displacement") ...
        && ~isempty(cfg.initial.displacement)
    value = cfg.initial.displacement(:);
    if numel(value) ~= n
        error("buildPinhoDowellRitzModel:initial", ...
            "initial.displacement 必须有 %d 条目。", n);
    end
    return;
end

value = zeros(n, 1);
for q = unique(modeQ(:)).'
    ids = find(modeQ == q);
    first = ids(modeM(ids) == 1);
    second = ids(modeM(ids) == 2);
    if ~isempty(first)
        value(first(1)) = 1.0e-4 / q;
    end
    if ~isempty(second)
        value(second(1)) = 0.3e-4 / q;
    end
end
end

function value = readInitial(cfg, fieldName, n)
value = zeros(n, 1);
if isfield(cfg, "initial") && isfield(cfg.initial, fieldName) ...
        && ~isempty(cfg.initial.(fieldName))
    source = cfg.initial.(fieldName);
    value = source(:);
    if numel(value) ~= n
        error("buildPinhoDowellRitzModel:initial", ...
            "初始.%s 必须有%d 条目。", fieldName, n);
    end
end
end
