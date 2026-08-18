function fint = internalForceFSDT(model, q)
%INTERNALFORCEFSDT Marguerre-vK five-parameter FSDT internal force.
q = q(:);
fint = zeros(model.ndof, 1);
for iq = 1:numel(model.qp)
    point = model.qp(iq);
    slope = point.slopeModes*q;
    [enl, Gnl] = vonKarman(point.slopeModes, slope, model.ndof);
    membrane = point.Bm*q+enl;
    curvature = point.Bb*q;
    shear = point.Bs*q;
    N = model.fsd.A*membrane;
    fint = fint+point.weight*((point.Bm+Gnl).'*N ...
        + point.Bb.'*model.fsd.D*curvature ...
        + point.Bs.'*model.fsd.As*shear);
end
end

function [enl, Gnl] = vonKarman(slopeModes, slope, ndof)
wx = slope(1);
wy = slope(2);
enl = [0.5*wx^2;0.5*wy^2;wx*wy];
Gnl = zeros(3, ndof);
Gnl(1,:) = wx*slopeModes(1,:);
Gnl(2,:) = wy*slopeModes(2,:);
Gnl(3,:) = wy*slopeModes(1,:)+wx*slopeModes(2,:);
end
