function profile = makeYangLocalFlowProfileFromCfdTable( ...
        source, aero, referenceHOverA)
%MAKEYANGLOCALFLOWPROFILEFROMCFDTABLE Import a 2-D CFD surface cut.
%
% Required columns:
%   xi, localMach, localDynamicPressure, localVelocity, deltaPressure
%
% xi is x/a.  deltaPressure is the unsigned fluid pressure difference
% p_l-p_inf; pressureSign is applied later by the structural assembly.
% Optional columns are flowAngle and mu.  This importer represents the
% streamwise local-flow cut used by Yang, Zhou and Gu (2014).

if istable(source)
    data = source;
else
    data = readtable(source, 'TextType', 'string');
end
required = ["xi","localMach","localDynamicPressure", ...
    "localVelocity","deltaPressure"];
for name = required
    if ~ismember(name, string(data.Properties.VariableNames))
        error("makeYangLocalFlowProfileFromCfdTable:column", ...
            "The CFD table is missing column '%s'.", name);
    end
end
validateattributes(referenceHOverA, {'numeric'}, ...
    {'real','finite','scalar','positive'});
if aero.Mach <= 1.0
    error("makeYangLocalFlowProfileFromCfdTable:mach", ...
        "The reference flow must be supersonic.");
end
if ~isfield(aero, "dynamicPressure") || isempty(aero.dynamicPressure)
    aero.dynamicPressure = 0.5*aero.rhoInf*aero.UInf^2;
end
if ~isfield(aero, "UInf") || isempty(aero.UInf)
    aero.UInf = aero.Mach*aero.soundSpeed;
end

data = sortrows(data, "xi");
xi = data.xi(:);
if any(diff(xi) <= 0.0) || xi(1) > 0.0 || xi(end) < 1.0
    error("makeYangLocalFlowProfileFromCfdTable:xi", ...
        "xi must be strictly increasing and cover [0,1].");
end
localMach = data.localMach(:);
if any(localMach <= 1.0)
    error("makeYangLocalFlowProfileFromCfdTable:localMach", ...
        "Every local CFD Mach number must exceed one.");
end
qLocal = data.localDynamicPressure(:);
velocityLocal = data.localVelocity(:);
if any(qLocal <= 0.0) || any(velocityLocal <= 0.0)
    error("makeYangLocalFlowProfileFromCfdTable:flow", ...
        "Local dynamic pressure and velocity must be positive.");
end
flowAngle = optionalColumn(data, "flowAngle", 0.0);
mu = optionalColumn(data, "mu", 1.0);

betaInf = sqrt(aero.Mach^2-1.0);
betaLocal = sqrt(localMach.^2-1.0);
slopeRatio = qLocal./aero.dynamicPressure ...
    .*betaInf./betaLocal.*mu;
dampingRatio = slopeRatio.*aero.UInf./velocityLocal;
staticSlopeEquivalent = data.deltaPressure(:) ...
    /(2.0*aero.dynamicPressure/betaInf);

profile.kind = "yang-local-piston-mean-flow";
profile.source = "CFD-table";
profile.xi = xi;
profile.eta = 0.5;
profile.slopeRatio = slopeRatio;
profile.dampingRatio = dampingRatio;
profile.staticSlopeEquivalent = staticSlopeEquivalent;
profile.flowAngle = flowAngle;
profile.mu = mu;
profile.localMach = localMach;
profile.localDynamicPressure = qLocal;
profile.localVelocity = velocityLocal;
profile.deltaPressure = data.deltaPressure(:);
profile.referenceMach = aero.Mach;
profile.referenceDynamicPressure = aero.dynamicPressure;
profile.referenceVelocity = aero.UInf;
profile.referenceHOverA = referenceHOverA;
profile.isCfdMeanFlow = true;
profile.qualification = ...
    "CFD mean-flow table for Yang-Zhou-Gu local piston theory";
end

function value = optionalColumn(data, name, defaultValue)
if ismember(name, string(data.Properties.VariableNames))
    value = data.(name)(:);
else
    value = repmat(defaultValue, height(data), 1);
end
end
