function modalBasis = buildPinhoVibrationModeBasis( ...
        referenceModel, modeCount, options)
%BUILDPINHOVIBRATIONMODEBASIS Dry transverse modes for Pinho projection.
%
% The uploaded elastic-boundary study expands displacement in reference
% free-vibration modes and uses the same functions as Galerkin weights.
% For the three-field Pinho shell, the corresponding transverse
% eigenproblem is obtained after quasi-static condensation of u and v:
%
%   Kc*phi_j = omega_j^2*Mc*phi_j.
%
% The modes are computed once at zero aerodynamic loading and zero
% displacement, then mass-normalized.  PhiW maps modal coordinates to the
% parent transverse Ritz coordinates.  The enriched Ritz set is therefore
% only a high-fidelity carrier used to compute the physical mode shapes;
% it is not the final flutter basis.

if nargin < 2 || isempty(modeCount)
    modeCount = min(8, referenceModel.nMode);
end
if nargin < 3
    options = struct();
end
if isfield(referenceModel.dofs, "thetaX")
    error("buildPinhoVibrationModeBasis:FSDT", ...
        "This function currently supports the three-field Pinho panel.");
end
validateattributes(modeCount, {'numeric'}, ...
    {'real', 'finite', 'scalar', 'integer', 'positive'});

referenceState = readOption(options, ...
    "referenceState", zeros(referenceModel.ndof, 1));
referenceState = referenceState(:);
if numel(referenceState) ~= referenceModel.ndof
    error("buildPinhoVibrationModeBasis:referenceState", ...
        "referenceState must contain referenceModel.ndof entries.");
end

parentMask = readOption(options, ...
    "parentTransverseModeMask", true(referenceModel.nMode, 1));
parentMask = logical(parentMask(:));
if numel(parentMask) ~= referenceModel.nMode || ~any(parentMask)
    error("buildPinhoVibrationModeBasis:parentMask", ...
        ["parentTransverseModeMask must select at least one of " ...
         "referenceModel.nMode coordinates."]);
end

dryModel = scalePinhoAerodynamics(referenceModel, 0.0);
dryReduction = condensePinhoInplaneDynamics(dryModel, referenceState);

selector = eye(referenceModel.nMode);
selector = selector(:, parentMask);
Mparent = selector.' * dryReduction.M * selector;
Kparent = selector.' * dryReduction.K * selector;

settings = massConditioningSettings(referenceModel, options);
conditioned = conditionDynamicSystem( ...
    Mparent, Kparent, zeros(size(Mparent)), selector, settings);
[vectorsConditioned, eigenvalues] = eig( ...
    conditioned.K, conditioned.M, "vector");
valid = isfinite(eigenvalues) ...
    & real(eigenvalues) > 0.0 ...
    & abs(imag(eigenvalues)) ...
    <= 1.0e-8*max(1.0, abs(real(eigenvalues)));
eigenvalues = real(eigenvalues(valid));
vectorsConditioned = real(vectorsConditioned(:, valid));

[eigenvalues, order] = sort(eigenvalues, "ascend");
vectorsConditioned = vectorsConditioned(:, order);
if numel(eigenvalues) < modeCount
    error("buildPinhoVibrationModeBasis:modeCount", ...
        "Only %d positive dry transverse modes are available.", ...
        numel(eigenvalues));
end
eigenvalues = eigenvalues(1:modeCount);
PhiW = conditioned.transform ...
    * vectorsConditioned(:, 1:modeCount);

% Joint normalization preserves orthogonality when two frequencies are
% close and their individual eigenvectors can rotate within a cluster.
massGram = 0.5*(PhiW.'*dryReduction.M*PhiW ...
    + PhiW.'*dryReduction.M.'*PhiW);
normalizer = chol(massGram);
PhiW = PhiW/normalizer;
for modeId = 1:modeCount
    [~, pivot] = max(abs(PhiW(:, modeId)));
    if PhiW(pivot, modeId) < 0.0
        PhiW(:, modeId) = -PhiW(:, modeId);
    end
end

projectedMass = PhiW.'*dryReduction.M*PhiW;
projectedStiffness = PhiW.'*dryReduction.K*PhiW;
orthogonalityError = norm( ...
    projectedMass-eye(modeCount), "fro")/sqrt(modeCount);
diagonalScale = norm(diag(diag(projectedStiffness)), "fro");
stiffnessOffDiagonalError = norm( ...
    projectedStiffness-diag(diag(projectedStiffness)), "fro") ...
    / max(diagonalScale, realmin);

modalBasis.kind = "dry-condensed-vibration-modes";
modalBasis.PhiW = PhiW;
modalBasis.PhiFullReference = dryReduction.transform*PhiW;
modalBasis.modeCount = modeCount;
modalBasis.circularFrequency = sqrt(eigenvalues);
modalBasis.frequencyHz = sqrt(eigenvalues)/(2.0*pi);
modalBasis.referenceState = referenceState;
modalBasis.parentTransverseModeMask = parentMask;
modalBasis.parentCoordinateCount = referenceModel.nMode;
modalBasis.projectedMass = projectedMass;
modalBasis.projectedStiffness = projectedStiffness;
modalBasis.massOrthogonalityError = orthogonalityError;
modalBasis.stiffnessOffDiagonalError = stiffnessOffDiagonalError;
modalBasis.dryReduction = dryReduction;
modalBasis.massConditioning = conditioned.diagnostics;
end

function value = readOption(options, name, defaultValue)
if isfield(options, name) && ~isempty(options.(name))
    value = options.(name);
else
    value = defaultValue;
end
end
