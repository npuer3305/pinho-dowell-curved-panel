function [A, K, C, reduction, pencil] = linearStateMatrixAt(model, qEquilibrium, options)
%LINEARSTATEMATRIXAT Linearized state matrix about a static equilibrium.

if nargin < 2 || isempty(qEquilibrium)
    qEquilibrium = zeros(model.ndof, 1);
end
if nargin < 3
    options = struct();
end

inplaneInertia = lower(string(readOption(options, ...
    "inplaneInertia", "retain")));
if inplaneInertia == "neglect"
    reduction = condensePinhoInplaneDynamics(model, qEquilibrium);
    M = reduction.M;
    K = reduction.K;
    C = reduction.C;
elseif inplaneInertia == "retain"
    reduction.applied = false;
    reduction.kind = "full-three-field-dynamics";
    reduction.inplaneDofs = [model.dofs.u(:); model.dofs.v(:)];
    reduction.dynamicDofs = model.dofs.all(:);
    reduction.staticMap = [];
    reduction.transform = eye(model.ndof);
    M = model.M;
    K = internalTangent(model, qEquilibrium) + model.Ka;
    C = model.Cs + model.Ca;
else
    error("linearStateMatrixAt:inplaneInertia", ...
        "inplaneInertia must be 'retain' or 'neglect'.");
end

% Apply an optional transverse restriction after quasi-static in-plane
% condensation.  A logical mask selects parent Ritz coordinates, whereas
% transverseBasis maps final modal coordinates to the parent transverse
% Ritz space (for example, mass-normalized dry vibration modes).
transverseModeMask = readOption(options, "transverseModeMask", []);
transverseBasis = readOption(options, "transverseBasis", []);
if ~isempty(transverseModeMask) && ~isempty(transverseBasis)
    error("linearStateMatrixAt:transverseProjectionConflict", ...
        "Use either transverseModeMask or transverseBasis, not both.");
end
if ~isempty(transverseModeMask) || ~isempty(transverseBasis)
    if inplaneInertia ~= "neglect"
        error("linearStateMatrixAt:transverseProjectionInertia", ...
            "Transverse projection requires inplaneInertia='neglect'.");
    end
    if isfield(model.dofs, "thetaX")
        error("linearStateMatrixAt:transverseProjectionFSDT", ...
            "Transverse projection is supported for three-field panels only.");
    end
end
if ~isempty(transverseModeMask)
    transverseModeMask = logical(transverseModeMask(:));
    if numel(transverseModeMask) ~= model.nMode ...
            || ~any(transverseModeMask)
        error("linearStateMatrixAt:transverseModeMask", ...
            "transverseModeMask must select at least one of model.nMode modes.");
    end
    selector = eye(model.nMode);
    selector = selector(:, transverseModeMask);
    M = selector.' * M * selector;
    K = selector.' * K * selector;
    C = selector.' * C * selector;
    reduction.transform = reduction.transform * selector;
    reduction.dynamicDofs = reduction.dynamicDofs(transverseModeMask);
    reduction.transverseModeMask = transverseModeMask;
    reduction.transverseModeRestrictionApplied = true;
    reduction.transverseBasis = selector;
    reduction.transverseBasisProjectionApplied = false;
elseif ~isempty(transverseBasis)
    validateattributes(transverseBasis, {'numeric'}, ...
        {'2d', 'real', 'finite', 'nonempty'});
    if size(transverseBasis, 1) ~= model.nMode ...
            || size(transverseBasis, 2) > model.nMode
        error("linearStateMatrixAt:transverseBasisSize", ...
            ["transverseBasis must have model.nMode rows and no more " ...
             "than model.nMode columns."]);
    end
    if rank(transverseBasis) < size(transverseBasis, 2)
        error("linearStateMatrixAt:transverseBasisRank", ...
            "transverseBasis columns must be linearly independent.");
    end
    M = transverseBasis.'*M*transverseBasis;
    K = transverseBasis.'*K*transverseBasis;
    C = transverseBasis.'*C*transverseBasis;
    reduction.transform = reduction.transform*transverseBasis;
    reduction.dynamicDofs = [];
    reduction.transverseModeMask = true(model.nMode, 1);
    reduction.transverseModeRestrictionApplied = false;
    reduction.transverseBasis = transverseBasis;
    reduction.transverseBasisProjectionApplied = true;
else
    reduction.transverseModeMask = true(model.nMode, 1);
    reduction.transverseModeRestrictionApplied = false;
    reduction.transverseBasis = eye(model.nMode);
    reduction.transverseBasisProjectionApplied = false;
end

% The enriched C0/C1 coordinates contain displacement- and slope-like
% functions with different physical scales.  Condition the dynamic
% subspace in the mass inner product before forming a first-order matrix.
% reduction.transform always maps the current dynamic coordinates back to
% the original full u/v/w(/theta) Ritz coordinates.
unconditioned.M = M;
unconditioned.K = K;
unconditioned.C = C;
unconditioned.transform = reduction.transform;
settings = massConditioningSettings(model, options);
conditioned = conditionDynamicSystem( ...
    M, K, C, reduction.transform, settings);
M = conditioned.M;
K = conditioned.K;
C = conditioned.C;

reduction.unconditioned = unconditioned;
reduction.coordinateTransform = conditioned.coordinateTransform;
reduction.transform = conditioned.transform;
reduction.massConditioning = conditioned.diagnostics;
reduction.M = M;
reduction.K = K;
reduction.C = C;
n = size(M, 1);
Z = zeros(n, n);
I = eye(n);
pencil.A = [Z, I; -K, -C];
pencil.B = [I, Z; Z, M];

% Preserve the historical standard-state output for callers that only
% request A.  The stability solver requests the pencil and uses QZ
% directly, avoiding explicit M^{-1}K and M^{-1}C.
if reduction.massConditioning.enabled
    A = pencil.A;
else
    A = pencil.B \ pencil.A;
end
end

function value = readOption(options, name, defaultValue)
if isfield(options, name) && ~isempty(options.(name))
    value = options.(name);
else
    value = defaultValue;
end
end
