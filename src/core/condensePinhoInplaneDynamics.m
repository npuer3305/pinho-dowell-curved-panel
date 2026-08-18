function reduced = condensePinhoInplaneDynamics(model, qEquilibrium)
%CONDENSEPINHOINPLANEDYNAMICS Neglect u/v inertia by tangent Schur reduction.
% Azzouz (2005) retains the in-plane displacement field in the nonlinear
% static problem but neglects its inertia in the flutter equations.  About
% one static equilibrium, the incremental in-plane coordinates therefore
% satisfy
%
%   K_ii dq_i + K_iw dq_w = 0,
%
% and are eliminated from the transverse equation.  This is different
% from deleting u/v altogether: their static membrane field and tangent
% coupling remain in the Schur complement.

if nargin < 2 || isempty(qEquilibrium)
    qEquilibrium = zeros(model.ndof, 1);
end
qEquilibrium = qEquilibrium(:);
if numel(qEquilibrium) ~= model.ndof
    error("condensePinhoInplaneDynamics:qSize", ...
        "qEquilibrium must contain model.ndof entries.");
end

inplane = [model.dofs.u(:); model.dofs.v(:)];
if isfield(model.dofs, "thetaX")
    transverse = [model.dofs.w(:); model.dofs.thetaX(:); model.dofs.thetaY(:)];
else
    transverse = model.dofs.w(:);
end
Kfull = internalTangent(model, qEquilibrium) + model.Ka;
Cfull = model.Cs + model.Ca;

Kii = Kfull(inplane, inplane);
Kiw = Kfull(inplane, transverse);
Kwi = Kfull(transverse, inplane);
Kww = Kfull(transverse, transverse);

relativeRankTolerance = 1.0e-11;
singularValues = svd(Kii);
if isempty(singularValues)
    error("condensePinhoInplaneDynamics:empty", ...
        "The model does not contain in-plane coordinates.");
end
rankThreshold = relativeRankTolerance * singularValues(1);
numericalRank = sum(singularValues > rankThreshold);
if numericalRank < size(Kii, 1)
    error("condensePinhoInplaneDynamics:singularInplaneTangent", ...
        ["The in-plane tangent has rank %d of %d. Add the minimum rigid-" ...
        "body restraints or use retained in-plane inertia for this boundary set."], ...
        numericalRank, size(Kii, 1));
end

staticMap = -(Kii \ Kiw);
transform = zeros(model.ndof, numel(transverse));
transform(inplane, :) = staticMap;
transform(transverse, :) = eye(numel(transverse));

% Azzouz neglects in-plane inertia rather than merely applying a
% coordinate transformation to the full kinetic energy.  Consequently
% M_ww is retained; T'*M*T would reintroduce the omitted u/v inertia.
Mred = model.M(transverse, transverse);
Kred = Kww + Kwi * staticMap;
Cred = Cfull(transverse, transverse);

reduced.applied = true;
reduced.kind = "quasi-static-inplane-schur";
reduced.inplaneDofs = inplane;
reduced.dynamicDofs = transverse;
reduced.staticMap = staticMap;
reduced.transform = transform;
reduced.M = 0.5 * (Mred + Mred.');
reduced.K = Kred;
reduced.C = Cred;
reduced.fullTangent = Kfull;
reduced.inplaneTangentRank = numericalRank;
reduced.inplaneTangentCondition = singularValues(1) / singularValues(end);
end
