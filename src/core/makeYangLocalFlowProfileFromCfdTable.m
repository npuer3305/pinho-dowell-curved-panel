function profile = makeYangLocalFlowProfileFromCfdTable( ...
        source, aero, referenceHOverA)
%MAKEYANGLOCALFLOWPROFILEFROMCFDTABLE 导入二维 CFD 曲面截线数据。
%
% 必需列：
% xi、localMach、localDynamicPressure、localVelocity、deltaPressure
%
% xi 表示 x/a；deltaPressure 表示有符号流体压差。
% p_l-p_inf; pressureSign稍后由结构装配应用。
% 可选列是flowAngle和mu。  该进口商代表
% Yang、Zhou和Gu（2014）使用的流向局部流切割。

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
            "CFD 表缺少列“%s”。", name);
    end
end
validateattributes(referenceHOverA, {'numeric'}, ...
    {'real','finite','scalar','positive'});
if aero.Mach <= 1.0
    error("makeYangLocalFlowProfileFromCfdTable:mach", ...
        "参考流必须是超音速的。");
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
        "xi 必须严格递增并覆盖 [0,1]。");
end
localMach = data.localMach(:);
if any(localMach <= 1.0)
    error("makeYangLocalFlowProfileFromCfdTable:localMach", ...
        "所有局部 CFD 马赫数均必须大于 1。");
end
qLocal = data.localDynamicPressure(:);
velocityLocal = data.localVelocity(:);
if any(qLocal <= 0.0) || any(velocityLocal <= 0.0)
    error("makeYangLocalFlowProfileFromCfdTable:flow", ...
        "局部动压和速度必须为正。");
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
    "CFD Yang-Zhou-Gu 局部活塞理论的平均流表";
end

function value = optionalColumn(data, name, defaultValue)
if ismember(name, string(data.Properties.VariableNames))
    value = data.(name)(:);
else
    value = repmat(defaultValue, height(data), 1);
end
end
