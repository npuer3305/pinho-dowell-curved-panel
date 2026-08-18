function scaled = scalePinhoAerodynamics(referenceModel, lambda)
%SCALEPINHOAERODYNAMICS Rescale a Pinho panel model to a new lambda.
% Piston-theory slope stiffness and initial-curvature load scale with
% lambda.  The prescribed nondimensional aerodynamic damping
% g_a=sqrt(lambda*Ca) scales with sqrt(lambda).

validateattributes(lambda, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'nonnegative'});

if ~isfield(referenceModel, "cfg") ...
        || ~isfield(referenceModel.cfg, "aero") ...
        || ~isfield(referenceModel.cfg.aero, "nondimDynamicPressure")
    error("scalePinhoAerodynamics:model", ...
        "The model must be assembled with nondimensional aerodynamic damping.");
end
lambdaReference = referenceModel.cfg.aero.nondimDynamicPressure;
if lambdaReference <= 0.0
    error("scalePinhoAerodynamics:reference", ...
        "The reference model must be assembled at a positive lambda.");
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
