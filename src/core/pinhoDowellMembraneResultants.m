function [Rx, Ry, dRx, dRy] = pinhoDowellMembraneResultants(model, A)
%PINHODOWELLMEMBRANERESULTANTS Average nondimensional membrane forces.

A = A(:);
mem = model.coefficient.membrane;
RxRestrained = sum(mem.rxQuad.*A.^2) + sum(mem.rxLinear.*A);
RyRestrained = sum(mem.ryQuad.*A.^2) + sum(mem.ryLinear.*A);
dRxRestrained = 2*mem.rxQuad.*A + mem.rxLinear;
dRyRestrained = 2*mem.ryQuad.*A + mem.ryLinear;

if mem.freeX && mem.freeY
    Rx = 0.0;
    Ry = 0.0;
    dRx = zeros(size(A));
    dRy = zeros(size(A));
elseif mem.freeX
    Rx = 0.0;
    Ry = -model.cfg.nu*RxRestrained + RyRestrained;
    dRx = zeros(size(A));
    dRy = -model.cfg.nu*dRxRestrained + dRyRestrained;
elseif mem.freeY
    Rx = RxRestrained - model.cfg.nu*RyRestrained;
    Ry = 0.0;
    dRx = dRxRestrained - model.cfg.nu*dRyRestrained;
    dRy = zeros(size(A));
else
    Rx = RxRestrained;
    Ry = RyRestrained;
    dRx = dRxRestrained;
    dRy = dRyRestrained;
end
end
