function scaled = scalePinhoAerodynamics(referenceModel, lambda)
%SCALEPINHOAERODYNAMICS 将Pinho 曲板模型重新缩放为新的 lambda。
% 活塞理论斜率刚度和初始曲率载荷尺度
% lambda。  给定的无量纲气动阻尼
% g_a=sqrt(lambda*Ca) 与sqrt(lambda) 成比例。

validateattributes(lambda, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'nonnegative'});

if ~isfield(referenceModel, "cfg") ...
        || ~isfield(referenceModel.cfg, "aero") ...
        || ~isfield(referenceModel.cfg.aero, "nondimDynamicPressure")
    error("scalePinhoAerodynamics:model", ...
        "模型必须采用无量纲气动振动进行组装。");
end
lambdaReference = referenceModel.cfg.aero.nondimDynamicPressure;
if lambdaReference <= 0.0
    error("scalePinhoAerodynamics:reference", ...
        "参考模型必须以正 lambda 进行组装。");
end

linearScale = lambda / lambdaReference;
dampingScale = sqrt(linearScale);

scaled = referenceModel;
scaled.Ka = linearScale * referenceModel.Ka;
scaled.Ca = dampingScale * referenceModel.Ca;
scaled.Fcurv = linearScale * referenceModel.Fcurv;
scaled.Fstatic = scaled.Fcurv + scaled.Qp + scaled.QT;
scaled.cfg.aero.nondimDynamicPressure = lambda;
scaled.cfg.aero.dynamicPressure = linearScale ...
    * referenceModel.cfg.aero.dynamicPressure;
if isfield(scaled.cfg, "reference")
    scaled.cfg.reference.lambda = lambda;
end
end
