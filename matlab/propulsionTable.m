function [T, Q, Omega] = propulsionTable(Va, dt, P)
%PROPULSIONTABLE Motor and propeller operating point from a tabulated propeller map.
%   [T, Q, Omega] = propulsionTable(Va, dt, P) has the interface of
%   uav.propulsion in UAV-6DOF-Flight-Simulator, but reads the propeller from
%   P.propMap (fields D, J, rpm, CT, CQ, as written by the Python tool to
%   matlab/maps/*.mat) instead of quadratic fits in J.
%
%   The motor/propeller torque balance
%       KQ*(i - i0) = rho*n^2*D^5*CQ(J, rpm),   i = (Vin - KV*Omega)/R,
%   is solved on a bracket with the Illinois (modified regula falsi) method:
%   no toolbox, and no risk of divergence when the blade root is stalled at
%   low advance ratio, where CT(J) and CQ(J) are far from quadratic.

Vin = P.Vmax * dt;
w0  = (Vin - P.i0*P.Rmotor) / P.KV;            % no-load speed [rad/s]
if w0 <= 1
    Omega = 1e-3;  T = 0;  Q = 0;
    return
end

lo = 0.02 * w0;   flo = balance(lo, Va, Vin, P);
hi = w0;          fhi = balance(hi, Va, Vin, P);
while fhi > 0 && hi < 4*w0                     % windmilling: the motor regenerates
    hi = 1.25 * hi;  fhi = balance(hi, Va, Vin, P);
end
side = 0;
Omega = hi;
for k = 1:50
    Omega = (lo*fhi - hi*flo) / (fhi - flo);
    f = balance(Omega, Va, Vin, P);
    if abs(f) < 1e-10 || (hi - lo) < 1e-9*w0, break; end
    if sign(f) == sign(flo)
        lo = Omega;  flo = f;
        if side == -1, fhi = 0.5*fhi; end
        side = -1;
    else
        hi = Omega;  fhi = f;
        if side == 1, flo = 0.5*flo; end
        side = 1;
    end
end

n = Omega / (2*pi);
D = P.propMap.D;
[CT, CQ] = coefficients(Omega, Va, P.propMap);
T = P.rho * n^2 * D^4 * CT;
Q = P.rho * n^2 * D^5 * CQ;
end


function r = balance(w, Va, Vin, P)
% motor torque minus propeller torque at shaft speed w [rad/s]
[~, cq] = coefficients(w, Va, P.propMap);
r = P.KQ * ((Vin - P.KV*w) / P.Rmotor - P.i0) - P.rho * (w/(2*pi))^2 * P.propMap.D^5 * cq;
end


function [ct, cq] = coefficients(w, Va, M)
% bilinear CT and CQ at the advance ratio and rpm of shaft speed w (clamped)
J   = min(max(2*pi*Va / (w*M.D), M.J(1)), M.J(end));
rpm = min(max(w*30/pi, M.rpm(1)), M.rpm(end));
i = min(find(M.rpm <= rpm, 1, 'last'), numel(M.rpm) - 1);
j = min(find(M.J <= J, 1, 'last'), numel(M.J) - 1);
s = (rpm - M.rpm(i)) / (M.rpm(i+1) - M.rpm(i));
t = (J - M.J(j)) / (M.J(j+1) - M.J(j));
w4 = [(1-s)*(1-t), (1-s)*t, s*(1-t), s*t];
ct = w4 * [M.CT(i,j); M.CT(i,j+1); M.CT(i+1,j); M.CT(i+1,j+1)];
cq = w4 * [M.CQ(i,j); M.CQ(i,j+1); M.CQ(i+1,j); M.CQ(i+1,j+1)];
end
