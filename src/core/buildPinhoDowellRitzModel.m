function model = buildPinhoDowellRitzModel(cfg)
%BUILDPINHODOWELLRITZMODEL Assemble an independent shallow-shell Ritz ROM.
% Pinho et al. supply the position-vector geometry, three-parameter
% Sanders-Koiter kinematics, separable Ritz expansion and stationary-energy
% discretisation.  For the Dowell acceptance case these equations are
% specialised to
%   W = sum A_mq sin(m*pi*xi) sin(q*pi*eta),
% and augmented by the von Karman compatibility equation and first-order
% piston aerodynamics.  No canonical Dowell script is called here.

if nargin < 1 || isempty(cfg)
    cfg = defaultPinhoDowellConfig();
end

required = ["nu", "streamwiseModes", "spanwiseModes", "aspectAB", ...
    "gammaX", "gammaY", "lambda", "muOverM", ...
    "inplaneCondition", "staticPressure", "structuralDamping"];
for name = required
    if ~isfield(cfg, name)
        error("buildPinhoDowellRitzModel:missingField", ...
            "Configuration field '%s' is required.", name);
    end
end

validateattributes(cfg.streamwiseModes, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'integer', 'positive'});
qModes = unique(cfg.spanwiseModes(:).', 'stable');
if isempty(qModes) || any(~isfinite(qModes)) || any(qModes < 1) ...
        || any(qModes ~= floor(qModes))
    error("buildPinhoDowellRitzModel:spanwiseModes", ...
        "spanwiseModes must contain positive integers.");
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

% Initial shallow-panel rise, normalised by thickness.  The general
% dimensional position-vector geometry remains available through
% buildCurvedPanelModel; this closed-form reduction needs only Gamma_x/y.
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
            "initial.displacement must have %d entries.", n);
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
            "initial.%s must have %d entries.", fieldName, n);
    end
end
end
