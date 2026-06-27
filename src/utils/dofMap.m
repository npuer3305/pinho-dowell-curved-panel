function dofs = dofMap(nMode)
%DOFMAP Return contiguous dof blocks for u1, u2, and w.

dofs.u = 1:nMode;
dofs.v = nMode + (1:nMode);
dofs.w = 2 * nMode + (1:nMode);
dofs.all = 1:(3 * nMode);
end
