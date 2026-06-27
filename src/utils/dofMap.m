function dofs = dofMap(nMode)
%DOFMAP Return contiguous dof blocks for u1, u2, and w.
% 广义坐标排列为 [u1 模态; u2 模态; w 模态]。

dofs.u = 1:nMode;
dofs.v = nMode + (1:nMode);
dofs.w = 2 * nMode + (1:nMode);
dofs.all = 1:(3 * nMode);
end
