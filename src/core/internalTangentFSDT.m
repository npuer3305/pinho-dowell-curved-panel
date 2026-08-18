function Kt = internalTangentFSDT(model, q)
%INTERNALTANGENTFSDT Consistent five-parameter FSDT tangent.
q = q(:);
Kt = zeros(model.ndof);
for iq = 1:numel(model.qp)
    point = model.qp(iq);
    slope = point.slopeModes*q;
    [enl, Gnl] = vonKarman(point.slopeModes, slope, model.ndof);
    B = point.Bm+Gnl;
    N = model.fsd.A*(point.Bm*q+enl);
    Nt = [N(1),N(3);N(3),N(2)];
    S1 = point.slopeModes(1,:);
    S2 = point.slopeModes(2,:);
    Kg = Nt(1,1)*(S1.'*S1)+Nt(1,2)*(S1.'*S2) ...
        +Nt(2,1)*(S2.'*S1)+Nt(2,2)*(S2.'*S2);
    Kt = Kt+point.weight*(B.'*model.fsd.A*B ...
        +point.Bb.'*model.fsd.D*point.Bb ...
        +point.Bs.'*model.fsd.As*point.Bs+Kg);
end
Kt = 0.5*(Kt+Kt.');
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
