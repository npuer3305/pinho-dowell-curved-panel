function cfg = pinhoFlutterPanelConfig(boundaryPreset, HOverH, lambda, mMax, nMax)
%PINHOFLUTTERPANELCONFIG Pinho enriched-Ritz nonlinear flutter configuration.
% boundaryPreset uses the edge order [xi1=0, xi1=a, xi2=0, xi2=b].
% Each character is C (clamped), S (simply supported), F (free), or
% R (transverse displacement free, rotation restrained).  Examples:
% "SSSS", "CCCC", and "CFFF".
%
% A struct may be supplied instead of a four-character preset to set
% cfg.ritz.boundary directly.  This is the escape hatch for independent
% u/v/w edge conditions.

if nargin < 1 || isempty(boundaryPreset)
    boundaryPreset = "SSSS";
end
if nargin < 2 || isempty(HOverH)
    HOverH = 1.0;
end
if nargin < 3 || isempty(lambda)
    lambda = 100.0;
end
if nargin < 4 || isempty(mMax)
    mMax = 6;
end
if nargin < 5 || isempty(nMax)
    nMax = 5;
end

validateattributes(HOverH, {'numeric'}, ...
    {'real', 'finite', 'scalar'});
validateattributes(lambda, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'nonnegative'});
validateattributes(mMax, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'integer', 'positive'});
validateattributes(nMax, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'integer', 'positive'});

cfg = defaultPanelConfig();

% Same dimensional carrier used by the Dowell/Azzouz acceptance case.
% The equations remain dimensional; lambda is converted to physical
% pressure only at the aerodynamic assembly boundary.
cfg.domain.a = 12.0 * 0.0254;
cfg.domain.b = 12.0 * 0.0254;
cfg.material.h = 0.04 * 0.0254;
cfg.material.E = 71.0e9;
cfg.material.nu = 0.30;
cfg.material.rho = 2700.0;
cfg.material.ABD = [];

% Azzouz Eq. (4.1): w0=-0.5*(x-a/2)^2/Rx.  With the centre chosen as
% zero, the edges lie at -H; hence the signed parabolic Hx is negative
% for the positive height-rise H/h used in Fig. 4.33.
cfg.surface.kind = "parabolic";
cfg.surface.Hx = -HOverH * cfg.material.h;
cfg.surface.Hy = 0.0;
cfg.surface.Hxy = 0.0;
cfg.surface.fdStep = 2.0e-5;

cfg.ritz.basis = "enrichedCosine";
cfg.ritz.mMax = mMax;
cfg.ritz.nMax = nMax;
if isstruct(boundaryPreset)
    cfg.ritz.boundary = boundaryPreset;
    presetName = "CUSTOM";
else
    [cfg.ritz.boundary, presetName] = boundaryFromPreset(boundaryPreset);
end

cfg.quad.nx = max(16, 2 * mMax + 4);
cfg.quad.ny = max(16, 2 * nMax + 4);

% Full tensors grow as (3*mMax*nMax)^4.  Nonlinear time integration uses
% direct quadrature projection to a small modal basis instead.
cfg.nonlinear.precomputeTensors = false;
cfg.nonlinear.kinematics = "fullGreenLagrange";

cfg.aero.enabled = true;
cfg.aero.Mach = 5.0;
cfg.aero.flowAngle = 0.0;
cfg.aero.pressureSign = -1.0;
cfg.aero.includeDamping = true;
cfg.aero.nondimDampingParameter = 0.01;
beta = sqrt(cfg.aero.Mach^2 - 1.0);
abd = makeABD(cfg.material);
cfg.aero.dynamicPressure = lambda * abd.D(1, 1) * beta / ...
    (2.0 * cfg.domain.a^3);

cfg.structural.zeta = 0.0;
cfg.loads.pressure = 0.0;
cfg.loads.thermalResultants = [0.0; 0.0; 0.0];

cfg.reference.name = "Pinho enriched-Ritz nonlinear curved-panel flutter";
cfg.reference.boundaryPreset = presetName;
cfg.reference.edgeOrder = ["xi1=0", "xi1=a", "xi2=0", "xi2=b"];
cfg.reference.HOverH = HOverH;
cfg.reference.lambda = lambda;
cfg.reference.Ca = cfg.aero.nondimDampingParameter;
end

function [boundary, preset] = boundaryFromPreset(boundaryPreset)
%BOUNDARYFROMPRESET Convert physical edge labels into field constraints.
preset = upper(char(string(boundaryPreset)));
if numel(preset) ~= 4 || any(~ismember(preset, 'CSFR'))
    error("pinhoFlutterPanelConfig:boundaryPreset", ...
        "Boundary preset must contain four C/S/F/R characters.");
end

% C0 codes: S constrains that displacement component; F leaves it free.
uCodes = repmat('F', 1, 4);
vCodes = repmat('F', 1, 4);
thetaXCodes = repmat('F', 1, 4);
thetaYCodes = repmat('F', 1, 4);
wCodes = strings(1, 4);
for edge = 1:4
    code = preset(edge);
    switch code
        case 'C'
            uCodes(edge) = 'S';
            vCodes(edge) = 'S';
            thetaXCodes(edge) = 'S';
            thetaYCodes(edge) = 'S';
            wCodes(edge) = "C";
        case 'S'
            % A simply supported edge restrains its in-plane normal
            % displacement, but permits tangential sliding.
            if edge <= 2
                uCodes(edge) = 'S';
                % w=0 along an xi1 edge makes its tangential xi2 slope
                % zero; thetaY is the corresponding FSDT rotation.
                thetaYCodes(edge) = 'S';
            else
                vCodes(edge) = 'S';
                thetaXCodes(edge) = 'S';
            end
            wCodes(edge) = "S";
        case 'F'
            wCodes(edge) = "F";
        case 'R'
            wCodes(edge) = "FC";
    end
end

boundary.u.xi1 = reshape(string(uCodes(1:2).'), 1, 2);
boundary.u.xi2 = reshape(string(uCodes(3:4).'), 1, 2);
boundary.v.xi1 = reshape(string(vCodes(1:2).'), 1, 2);
boundary.v.xi2 = reshape(string(vCodes(3:4).'), 1, 2);
boundary.w.xi1 = wCodes(1:2);
boundary.w.xi2 = wCodes(3:4);
boundary.thetaX.xi1 = reshape(string(thetaXCodes(1:2).'), 1, 2);
boundary.thetaX.xi2 = reshape(string(thetaXCodes(3:4).'), 1, 2);
boundary.thetaY.xi1 = reshape(string(thetaYCodes(1:2).'), 1, 2);
boundary.thetaY.xi2 = reshape(string(thetaYCodes(3:4).'), 1, 2);
end
