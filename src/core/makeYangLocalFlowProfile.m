function profile = makeYangLocalFlowProfile(cfg, options)
%MAKEYANGLOCALFLOWPROFILE Local mean-flow data for Yang-Zhou-Gu piston theory.
%
% Yang, Zhou and Gu (JSV 333, 2014) obtain the steady curved-surface
% pressure and the local q, Mach and velocity from CFD, then apply piston
% theory to the small unsteady motion about that mean flow.  This helper
% creates the same data interface.  Two self-contained sources are
% provided:
%
%   "uniform"       exact flat/uniform-flow verification limit;
%   "tangentWedge" engineering shock-expansion estimate for a 2-D
%                  streamwise surface.
%
% A strict Yang reproduction should replace the engineering profile by
% CFD-exported fields having the same normalized fields documented below.

if nargin < 2
    options = struct();
end
source = lower(string(readOption(options, "source", "tangentWedge")));
sampleCount = readOption(options, "sampleCount", 401);
gamma = readOption(options, "gamma", 1.4);
compressionSlopeSign = readOption( ...
    options, "compressionSlopeSign", 1.0);

validateattributes(sampleCount, {'numeric'}, ...
    {'real','finite','scalar','integer','>=',5});
validateattributes(gamma, {'numeric'}, ...
    {'real','finite','scalar','>',1});
validateattributes(compressionSlopeSign, {'numeric'}, ...
    {'real','finite','scalar','nonzero'});
if ~isfield(cfg, "aero") || ~cfg.aero.enabled
    error("makeYangLocalFlowProfile:aero", ...
        "cfg.aero must describe an enabled supersonic flow.");
end
if cfg.aero.Mach <= 1.0
    error("makeYangLocalFlowProfile:mach", ...
        "Yang local piston theory requires a supersonic local mean flow.");
end

aero = normalizeReferenceFlow(cfg.aero, gamma);
xi = linspace(0.0, 1.0, sampleCount).';
etaMid = 0.5;
slope = zeros(sampleCount, 1);
for i = 1:sampleCount
    x = xi(i)*cfg.domain.a;
    y = etaMid*cfg.domain.b;
    geom = pinhoGeometryAt(cfg.surface, x, y, cfg.domain);
    slope(i) = cos(aero.flowAngle)*geom.R1(3) ...
        + sin(aero.flowAngle)*geom.R2(3);
end
surfaceAngle = atan(slope);
mu = cos(surfaceAngle);

machRatio = ones(sampleCount, 1);
pressureRatio = ones(sampleCount, 1);
densityRatio = ones(sampleCount, 1);
temperatureRatio = ones(sampleCount, 1);
velocityRatio = ones(sampleCount, 1);
waveKind = strings(sampleCount, 1);

switch source
    case "uniform"
        waveKind(:) = "uniform";
    case "tangentwedge"
        for i = 1:sampleCount
            turn = compressionSlopeSign*surfaceAngle(i);
            state = tangentWedgeState(aero.Mach, turn, gamma);
            machRatio(i) = state.Mach/aero.Mach;
            pressureRatio(i) = state.pressureRatio;
            densityRatio(i) = state.densityRatio;
            temperatureRatio(i) = state.temperatureRatio;
            velocityRatio(i) = state.velocityRatio;
            waveKind(i) = state.waveKind;
        end
    otherwise
        error("makeYangLocalFlowProfile:source", ...
            "Unsupported local mean-flow source '%s'.", source);
end

localMach = aero.Mach*machRatio;
if any(localMach <= 1.0)
    error("makeYangLocalFlowProfile:localMach", ...
        ["The engineering mean-flow profile contains local Mach <= 1. " ...
         "Use an Euler/URANS aerodynamic model instead of local piston theory."]);
end
betaInf = sqrt(aero.Mach^2-1.0);
betaLocal = sqrt(localMach.^2-1.0);
dynamicPressureRatio = pressureRatio.*(localMach/aero.Mach).^2;

% Ratios multiply the uniform first-order piston slope coefficient and
% the uniform Yang damping coefficient, respectively.
slopeRatio = dynamicPressureRatio.*(betaInf./betaLocal).*mu;
dampingRatio = slopeRatio./velocityRatio;

% Delta-p_s divided by 2*q_inf/beta_inf.  The aerodynamic pressure sign is
% applied only when the profile is assembled into a structural model.
staticSlopeEquivalent = ...
    (pressureRatio-1.0)*betaInf/(gamma*aero.Mach^2);

profile.kind = "yang-local-piston-mean-flow";
profile.source = source;
profile.xi = xi;
profile.eta = etaMid;
profile.slopeRatio = slopeRatio;
profile.dampingRatio = dampingRatio;
profile.staticSlopeEquivalent = staticSlopeEquivalent;
profile.flowAngle = repmat(aero.flowAngle, sampleCount, 1);
profile.mu = mu;
profile.surfaceSlope = slope;
profile.surfaceAngle = surfaceAngle;
profile.localMach = localMach;
profile.localDynamicPressure = aero.dynamicPressure ...
    *dynamicPressureRatio;
profile.localVelocity = aero.UInf*velocityRatio;
profile.localPressure = aero.staticPressure*pressureRatio;
profile.localDensity = aero.rhoInf*densityRatio;
profile.localSoundSpeed = aero.soundSpeed*sqrt(temperatureRatio);
profile.waveKind = waveKind;
profile.referenceMach = aero.Mach;
profile.referenceDynamicPressure = aero.dynamicPressure;
profile.referenceVelocity = aero.UInf;
profile.referenceStaticPressure = aero.staticPressure;
profile.referenceHOverA = cfg.material.h/cfg.domain.a;
profile.gamma = gamma;
profile.compressionSlopeSign = compressionSlopeSign;
profile.isCfdMeanFlow = false;
if source == "uniform"
    profile.qualification = ...
        "verification-only uniform mean flow";
else
    profile.qualification = [ ...
        "engineering tangent-wedge mean flow; replace by CFD-exported " ...
        "fields for a strict Yang-Zhou-Gu prediction"];
end
end

function aero = normalizeReferenceFlow(aero, gamma)
if ~isfield(aero, "flowAngle") || isempty(aero.flowAngle)
    aero.flowAngle = 0.0;
end
if ~isfield(aero, "soundSpeed") || isempty(aero.soundSpeed)
    if isfield(aero, "UInf") && ~isempty(aero.UInf)
        aero.soundSpeed = aero.UInf/aero.Mach;
    else
        error("makeYangLocalFlowProfile:soundSpeed", ...
            "cfg.aero.soundSpeed or UInf is required.");
    end
end
aero.UInf = aero.Mach*aero.soundSpeed;
if ~isfield(aero, "rhoInf") || isempty(aero.rhoInf)
    if isfield(aero, "dynamicPressure") ...
            && ~isempty(aero.dynamicPressure)
        aero.rhoInf = 2.0*aero.dynamicPressure/aero.UInf^2;
    else
        error("makeYangLocalFlowProfile:density", ...
            "cfg.aero.rhoInf or dynamicPressure is required.");
    end
end
if ~isfield(aero, "dynamicPressure") ...
        || isempty(aero.dynamicPressure)
    aero.dynamicPressure = 0.5*aero.rhoInf*aero.UInf^2;
end
aero.staticPressure = 2.0*aero.dynamicPressure ...
    /(gamma*aero.Mach^2);
end

function state = tangentWedgeState(MachInf, turn, gamma)
tolerance = 1.0e-12;
if abs(turn) <= tolerance
    state.Mach = MachInf;
    state.pressureRatio = 1.0;
    state.densityRatio = 1.0;
    state.temperatureRatio = 1.0;
    state.velocityRatio = 1.0;
    state.waveKind = "uniform";
elseif turn > 0.0
    state = weakObliqueShock(MachInf, turn, gamma);
else
    state = prandtlMeyerExpansion(MachInf, -turn, gamma);
end
end

function state = weakObliqueShock(MachInf, theta, gamma)
machAngle = asin(1.0/MachInf);
betaGrid = linspace(machAngle+1.0e-9, pi/2.0-1.0e-9, 2001);
residual = thetaFromShockBeta(MachInf, betaGrid, gamma)-theta;
crossing = find(residual(1:end-1).*residual(2:end) <= 0.0, 1, "first");
if isempty(crossing)
    error("makeYangLocalFlowProfile:detachedShock", ...
        ["Surface turn %.4f deg exceeds the attached weak-shock limit " ...
         "at Mach %.4f."], theta*180.0/pi, MachInf);
end
beta = fzero(@(value) ...
    thetaFromShockBeta(MachInf, value, gamma)-theta, ...
    betaGrid(crossing:crossing+1));

Mn1 = MachInf*sin(beta);
pressureRatio = 1.0 + 2.0*gamma/(gamma+1.0)*(Mn1^2-1.0);
densityRatio = (gamma+1.0)*Mn1^2 ...
    /((gamma-1.0)*Mn1^2+2.0);
temperatureRatio = pressureRatio/densityRatio;
Mn2Squared = (1.0+0.5*(gamma-1.0)*Mn1^2) ...
    /(gamma*Mn1^2-0.5*(gamma-1.0));
Mach = sqrt(Mn2Squared)/sin(beta-theta);

state.Mach = Mach;
state.pressureRatio = pressureRatio;
state.densityRatio = densityRatio;
state.temperatureRatio = temperatureRatio;
state.velocityRatio = Mach/MachInf*sqrt(temperatureRatio);
state.waveKind = "compression";
end

function theta = thetaFromShockBeta(Mach, beta, gamma)
numerator = 2.0*cot(beta).*(Mach^2*sin(beta).^2-1.0);
denominator = Mach^2*(gamma+cos(2.0*beta))+2.0;
theta = atan(numerator./denominator);
end

function state = prandtlMeyerExpansion(MachInf, theta, gamma)
targetNu = prandtlMeyerNu(MachInf, gamma)+theta;
upperMach = max(2.0*MachInf, MachInf+1.0);
while prandtlMeyerNu(upperMach, gamma) < targetNu
    upperMach = 2.0*upperMach;
    if upperMach > 1.0e4
        error("makeYangLocalFlowProfile:expansion", ...
            "Unable to bracket the Prandtl-Meyer expansion Mach number.");
    end
end
Mach = fzero(@(value) ...
    prandtlMeyerNu(value, gamma)-targetNu, [MachInf, upperMach]);
temperatureRatio = ...
    (1.0+0.5*(gamma-1.0)*MachInf^2) ...
    /(1.0+0.5*(gamma-1.0)*Mach^2);
pressureRatio = temperatureRatio^(gamma/(gamma-1.0));
densityRatio = temperatureRatio^(1.0/(gamma-1.0));

state.Mach = Mach;
state.pressureRatio = pressureRatio;
state.densityRatio = densityRatio;
state.temperatureRatio = temperatureRatio;
state.velocityRatio = Mach/MachInf*sqrt(temperatureRatio);
state.waveKind = "expansion";
end

function nu = prandtlMeyerNu(Mach, gamma)
root = sqrt(Mach.^2-1.0);
factor = sqrt((gamma+1.0)/(gamma-1.0));
nu = factor*atan(sqrt((gamma-1.0)/(gamma+1.0))*root) ...
    - atan(root);
end

function value = readOption(options, name, defaultValue)
if isfield(options, name) && ~isempty(options.(name))
    value = options.(name);
else
    value = defaultValue;
end
end
