function R = requirementsFromSimulator(simRoot, outFile)
%REQUIREMENTSFROMSIMULATOR Propeller requirements from the 6-DOF trim of the UAV.
%   R = requirementsFromSimulator(simRoot, outFile) trims the Aerosonde-class
%   UAV of UAV-6DOF-Flight-Simulator (folder simRoot) with its stock
%   propulsion model and writes the thrust the propeller has to deliver at
%   each design condition to outFile (JSON), for scripts/design_case_study.py.
%
%   Conditions: 25 m/s level cruise, 25 m/s with a 10 deg climb, 32 m/s level
%   (the simulator's top speed), and the highest motor current the stock
%   propeller draws at full throttle anywhere from 0 to 32 m/s, which sets
%   the limit for the motor, ESC and battery.
%
%   Runs in MATLAB R2019b+ and GNU Octave 7+.

addpath(simRoot);
P   = uav.aerosondeParams();
d2r = pi/180;

[~, dC, cruise] = uav.trim(25, 0, Inf, P);
[~, dK, climb]  = uav.trim(25, 10*d2r, Inf, P);
[~, dV, vmax]   = uav.trim(32, 0, Inf, P);
assert(cruise.feasible && climb.feasible && vmax.feasible, 'stock trim not feasible');

[T0, ~, Om0] = uav.propulsion(0, 1, P);
i0 = (P.Vmax - P.KV*Om0) / P.Rmotor;
Vs = 0:0.25:32;
iFull = zeros(size(Vs));
for k = 1:numel(Vs)
    [~, ~, Om] = uav.propulsion(Vs(k), 1, P);
    iFull(k) = (P.Vmax - P.KV*Om) / P.Rmotor;
end
[iMax, kMax] = max(iFull);

R = struct();
R.source        = 'UAV-6DOF-Flight-Simulator, uav.trim with the stock propulsion model';
R.rho           = P.rho;
R.mass          = P.m;
R.V_cruise      = 25;   R.T_cruise = cruise.thrust;  R.throttle_cruise = dC(4);
R.V_climb       = 25;   R.gamma_climb_deg = 10;      R.T_climb  = climb.thrust;
R.throttle_climb = dK(4);
R.V_max         = 32;   R.T_vmax   = vmax.thrust;    R.throttle_vmax = dV(4);
R.T_static_stock = T0;  R.I_static_stock = i0;
R.I_max_stock = iMax;   R.V_at_I_max = Vs(kMax);
R.Dprop = P.Dprop; R.KV_rpm_per_V = 60/(2*pi*P.KV); R.Rmotor = P.Rmotor;
R.i0 = P.i0; R.Vbattery = P.Vmax;

fid = fopen(outFile, 'w');
fprintf(fid, '%s\n', jsonencode(R));
fclose(fid);
fprintf(['cruise T = %.3f N (throttle %.3f), climb T = %.3f N, 32 m/s T = %.3f N, ' ...
         'peak full-throttle current %.2f A at %.1f m/s\n'], R.T_cruise, R.throttle_cruise, ...
        R.T_climb, R.T_vmax, R.I_max_stock, R.V_at_I_max);
end
