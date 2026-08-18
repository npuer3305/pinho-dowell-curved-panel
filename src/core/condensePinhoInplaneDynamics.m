function reduced = condensePinhoInplaneDynamics(model, qEquilibrium)
%CONDENSEPINHOINPLANEDYNAMICS 通过切线 Schur 归约忽略 u/v 惯量。
% Azzouz (2005) 在非线性静力问题中保留面内位移场，但在颤振方程中
% 忽略其惯性。围绕静平衡点线性化后，面内增量坐标满足
%
%   K_ii dq_i + K_iw dq_w = 0,
%
% 并可从横向方程中消去。这不同于直接删除 u/v：其静态膜力场及
% 切线耦合仍保留在 Schur 补中。

if nargin < 2 || isempty(qEquilibrium)
    qEquilibrium = zeros(model.ndof, 1);
end
qEquilibrium = qEquilibrium(:);
if numel(qEquilibrium) ~= model.ndof
    error("condensePinhoInplaneDynamics:qSize", ...
        "qEquilibrium 必须包含 model.ndof 条目。");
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
        "该模型不包含面内坐标。");
end
rankThreshold = relativeRankTolerance * singularValues(1);
numericalRank = sum(singularValues > rankThreshold);
if numericalRank < size(Kii, 1)
    error("condensePinhoInplaneDynamics:singularInplaneTangent", ...
        ["面内切线矩阵的秩为 %d/%d。请补充消除刚体模态所需的最小约束，" ...
        "或对此边界组合保留面内惯性。"], ...
        numericalRank, size(Kii, 1));
end

staticMap = -(Kii \ Kiw);
transform = zeros(model.ndof, numel(transverse));
transform(inplane, :) = staticMap;
transform(transverse, :) = eye(numel(transverse));

% Azzouz 的假设是忽略面内惯性，而不是只对完整动能作坐标变换。
% 因此保留 M_ww；若采用 T'*M*T，反而会重新引入已忽略的 u/v 惯性。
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
