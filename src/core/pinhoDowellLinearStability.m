function stability = pinhoDowellLinearStability(model, Aequilibrium, lambda)
%PINHODOWELLLINEARSTABILITY 说明一个静态平衡的特征值。

if nargin < 3 || isempty(lambda)
    lambda = model.cfg.lambda;
end
N = model.modeCount;
Jq = pinhoDowellRitzJacobian(model, Aequilibrium, lambda);
aeroDamping = sqrt(max(lambda, 0)*max(model.cfg.muOverM, 0));
dampingMatrix = eye(N);
if isfield(model.coefficient, "aeroDamping")
    dampingMatrix = model.coefficient.aeroDamping;
end
totalDamping = aeroDamping*dampingMatrix ...
    + model.cfg.structuralDamping*eye(N);
Astate = [zeros(N), eye(N); Jq, -totalDamping];
[vectors, values] = eig(Astate);
eigenvalues = diag(values);
[maxReal, leadingId] = max(real(eigenvalues));
displacementPart = vectors(1:N, leadingId);
[~, dominantMode] = max(abs(displacementPart));

stability.stateMatrix = Astate;
stability.eigenvalues = eigenvalues;
stability.maxReal = maxReal;
stability.leadingEigenvalue = eigenvalues(leadingId);
stability.dominantMode = dominantMode;
stability.dominantM = model.modeM(dominantMode);
stability.dominantQ = model.modeQ(dominantMode);
end
