function benchmark = literatureFlutterBenchmarkConfig(spec, orders)
%LITERATUREFLUTTERBENCHMARKCONFIG Map one literature case to both models.
% Required spec fields:
%   boundaryModel, aOverB, aOverH, HOverH, Mach, dampingParameter
% Optional fields:
%   nu, E, rho, dowellInplaneCondition, lambdaReference
%
% boundaryModel is one of:
%   SSSS, CCSS, SSCC, CCCC,
%   HASHIMOTO_SSSS (Nx=0,v=0 on x edges; Ny=0,u=0 on y edges),
%   GANAPATHI_SSSS (u=v=w=0 on all edges).

if nargin < 2
    orders = struct();
end
mMax = readOption(orders, "mMax", 6);
nMax = readOption(orders, "nMax", 4);
dowellMMax = readOption(orders, "dowellMMax", mMax);
dowellQMax = readOption(orders, "dowellQMax", 1);

aOverB = readRequired(spec, "aOverB");
aOverH = readRequired(spec, "aOverH");
riseOverThickness = readRequired(spec, "HOverH");
mach = readRequired(spec, "Mach");
dampingParameter = readRequired(spec, "dampingParameter");
boundaryModel = upper(string(readRequired(spec, "boundaryModel")));
nu = readOption(spec, "nu", 0.30);
young = readOption(spec, "E", 210.0e9);
density = readOption(spec, "rho", 7800.0);
lambdaReference = readOption(spec, "lambdaReference", 100.0);

% A one-metre streamwise carrier keeps the equations dimensional while
% preserving all nondimensional literature parameters.
a = 1.0;
b = a/aOverB;
h = a/aOverH;
rise = riseOverThickness*h;

[pinhoBoundary, pinhoBoundaryName] = pinhoBoundaryDefinition(boundaryModel);
pinho = pinhoFlutterPanelConfig( ...
    pinhoBoundary, riseOverThickness, lambdaReference, mMax, nMax);
pinho.domain.a = a;
pinho.domain.b = b;
pinho.material.h = h;
pinho.material.E = young;
pinho.material.nu = nu;
pinho.material.rho = density;
pinho.material.ABD = [];
pinho.surface = crossflowCylinder(rise, b);
pinho.ritz.basis = "enrichedCosine";
pinho.quad.nx = max(16, 2*mMax+4);
pinho.quad.ny = max(16, 2*nMax+4);
pinho.nonlinear.precomputeTensors = false;
pinho.nonlinear.kinematics = "fullGreenLagrange";
pinho.aero.enabled = true;
pinho.aero.Mach = mach;
pinho.aero.flowAngle = 0.0;
pinho.aero.pressureSign = -1.0;
pinho.aero.includeDamping = dampingParameter > 0.0;
pinho.aero.nondimDampingParameter = dampingParameter;
abd = makeABD(pinho.material);
beta = sqrt(mach^2-1.0);
pinho.aero.dynamicPressure = lambdaReference*abd.D(1, 1)*beta ...
    /(2.0*a^3);
pinho.structural.zeta = 0.0;
pinho.loads.pressure = 0.0;
pinho.loads.thermalResultants = [0.0; 0.0; 0.0];
pinho.reference.name = "Literature-matched Pinho enriched model";
pinho.reference.boundaryPreset = pinhoBoundaryName;
pinho.reference.HOverH = riseOverThickness;
pinho.reference.lambda = lambdaReference;
pinho.reference.Ca = dampingParameter;

dowell = defaultPinhoDowellConfig();
dowell.nu = nu;
dowell.streamwiseModes = dowellMMax;
dowell.spanwiseModes = 1:dowellQMax;
dowell.aspectAB = aOverB;
dowell.gammaX = 0.0;
if rise == 0.0
    radius = inf;
    dowell.gammaY = 0.0;
else
    radius = (0.25*b^2+rise^2)/(2.0*rise);
    dowell.gammaY = a^2/(radius*h);
end
dowell.lambda = lambdaReference;
dowell.muOverM = dampingParameter;
dowell.structuralDamping = 0.0;
dowell.staticPressure = 0.0;
dowell.inplaneCondition = readOption( ...
    spec, "dowellInplaneCondition", "restrained");
dowell.acceptanceArithmetic = "critical";

dowellTransverseSupported = ismember(boundaryModel, ...
    ["SSSS", "HASHIMOTO_SSSS", "GANAPATHI_SSSS"]);

benchmark.spec = spec;
benchmark.pinho = pinho;
benchmark.dowell = dowell;
benchmark.geometry.a = a;
benchmark.geometry.b = b;
benchmark.geometry.h = h;
benchmark.geometry.rise = rise;
benchmark.geometry.radius = radius;
benchmark.geometry.gammaY = dowell.gammaY;
benchmark.geometry.aOverB = aOverB;
benchmark.geometry.aOverH = aOverH;
benchmark.geometry.HOverH = riseOverThickness;
benchmark.pinhoBoundaryName = pinhoBoundaryName;
benchmark.dowellTransverseSupported = dowellTransverseSupported;
end

function surface = crossflowCylinder(rise, chord)
if rise == 0.0
    surface.kind = "flat";
    return;
end
radiusMagnitude = (0.25*chord^2+rise^2)/(2.0*abs(rise));
surface.kind = "cylindrical";
surface.axis = "xi2";
% Negative radius places the panel centre above its two spanwise edges.
surface.radius = -sign(rise)*radiusMagnitude;
end

function [boundary, name] = pinhoBoundaryDefinition(boundaryModel)
if boundaryModel == "HASHIMOTO_SSSS"
    boundary = baseBoundary();
    % Hashimoto et al. Eqs. (14)-(15): v=0 and Nx=0 on x edges;
    % u=0 and Ny=0 on y edges.  Force conditions are natural.
    boundary.u.xi1 = ["F", "F"];
    boundary.u.xi2 = ["S", "S"];
    boundary.v.xi1 = ["S", "S"];
    boundary.v.xi2 = ["F", "F"];
    name = "HASHIMOTO_SSSS";
elseif boundaryModel == "GANAPATHI_SSSS"
    boundary = baseBoundary();
    boundary.u.xi1 = ["S", "S"];
    boundary.u.xi2 = ["S", "S"];
    boundary.v.xi1 = ["S", "S"];
    boundary.v.xi2 = ["S", "S"];
    % Ganapathi & Varadan (1995), Eq. (12): in addition to
    % u=v=w=0, theta_y=0 on x=+-a and theta_x=0 on y=+-b.
    % These rotation constraints do not affect the three-field KL branch,
    % but they are essential when the five-field FSDT branch is selected.
    boundary.thetaY.xi1 = ["S", "S"];
    boundary.thetaX.xi2 = ["S", "S"];
    name = "GANAPATHI_SSSS";
elseif ismember(boundaryModel, ["SSSS", "CCSS", "SSCC", "CCCC"])
    boundary = char(boundaryModel);
    name = boundaryModel;
else
    error("literatureFlutterBenchmarkConfig:boundary", ...
        "Unsupported literature boundary '%s'.", boundaryModel);
end
end

function boundary = baseBoundary()
boundary.u.xi1 = ["F", "F"];
boundary.u.xi2 = ["F", "F"];
boundary.v.xi1 = ["F", "F"];
boundary.v.xi2 = ["F", "F"];
boundary.w.xi1 = ["S", "S"];
boundary.w.xi2 = ["S", "S"];
boundary.thetaX.xi1 = ["F", "F"];
boundary.thetaX.xi2 = ["F", "F"];
boundary.thetaY.xi1 = ["F", "F"];
boundary.thetaY.xi2 = ["F", "F"];
end

function value = readRequired(s, name)
if ~isfield(s, name) || isempty(s.(name))
    error("literatureFlutterBenchmarkConfig:missing", ...
        "spec.%s is required.", name);
end
value = s.(name);
end

function value = readOption(s, name, defaultValue)
if isfield(s, name) && ~isempty(s.(name))
    value = s.(name);
else
    value = defaultValue;
end
end
