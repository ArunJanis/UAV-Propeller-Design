function S = compareInSimulator(simRoot, mapFiles, outDir)
%COMPAREINSIMULATOR Trim the 6-DOF UAV with each propeller and compare the powertrain.
%   S = compareInSimulator(simRoot, mapFiles, outDir) loads the Aerosonde
%   model of UAV-6DOF-Flight-Simulator (folder simRoot), flies it with the
%   stock propulsion model and with every propeller map in mapFiles (cell
%   array of .mat files written by the Python tool), and writes to outDir:
%
%     simulator_sweep.csv    level-flight trim from 15 to 42 m/s
%     simulator_summary.json cruise power, top speed and best climb angle
%
%   The simulator's own files are not modified. Its +uav package is copied
%   to a temporary folder, where propulsion.m is replaced by a dispatcher
%   that calls propulsionTable when the parameter struct carries a propMap
%   and the original quadratic model otherwise.
%
%   Runs in MATLAB R2019b+ and GNU Octave 7+, no toolboxes.

here = fileparts(mfilename('fullpath'));
addpath(here);
pkg = shadowPackage(simRoot);
cleanup = onCleanup(@() rmpath(pkg));  %#ok<NASGU>

P0  = uav.aerosondeParams();
d2r = pi/180;
names = {'stock'};
params = {P0};
for k = 1:numel(mapFiles)
    m = load(mapFiles{k});
    P = P0;
    P.propMap = m.prop;
    P.Dprop   = m.prop.D;
    [~, stem] = fileparts(mapFiles{k});
    names{end+1}  = stem;   %#ok<AGROW>
    params{end+1} = P;      %#ok<AGROW>
end

V = 15:1:42;
fid = fopen(fullfile(outDir, 'simulator_sweep.csv'), 'w');
fprintf(fid, 'propeller,V_mps,feasible,throttle,thrust_N,alpha_deg,elevator_deg,rpm,current_A,P_elec_W\n');
S = struct();
for p = 1:numel(names)
    P = params{p};
    z = [];
    for k = 1:numel(V)
        [~, d, info] = uav.trim(V(k), 0, Inf, P, z);
        if info.converged, z = info.z; end
        [T, ~, Om] = uav.propulsion(V(k), d(4), P);
        i = (P.Vmax*d(4) - P.KV*Om) / P.Rmotor;
        fprintf(fid, '%s,%.2f,%d,%.5f,%.4f,%.4f,%.4f,%.1f,%.4f,%.3f\n', names{p}, V(k), ...
                info.feasible, d(4), T, info.alpha/d2r, d(1)/d2r, Om*30/pi, i, P.Vmax*d(4)*i);
    end

    [~, dC, cC] = uav.trim(25, 0, Inf, P);
    [~, ~, OmC] = uav.propulsion(25, dC(4), P);
    iC = (P.Vmax*dC(4) - P.KV*OmC) / P.Rmotor;
    r = struct('throttle_cruise', dC(4), 'thrust_cruise', cC.thrust, ...
               'rpm_cruise', OmC*30/pi, 'current_cruise', iC, 'P_cruise', P.Vmax*dC(4)*iC, ...
               'V_max', topSpeed(P), 'gamma_max_deg', bestClimb(P, 25)/d2r);
    S.(names{p}) = r;
    fprintf('%-28s cruise %6.1f W (throttle %.3f, %4.0f rpm)  top speed %5.2f m/s  climb %5.2f deg\n', ...
            names{p}, r.P_cruise, r.throttle_cruise, r.rpm_cruise, r.V_max, r.gamma_max_deg);
end
fclose(fid);

fid = fopen(fullfile(outDir, 'simulator_summary.json'), 'w');
fprintf(fid, '%s\n', jsonencode(S));
fclose(fid);
end


function Vmax = topSpeed(P)
% highest level-flight speed with throttle <= 1: march up from cruise with a
% warm-started trim, halving the step at the limit (resolution 0.01 m/s)
Vmax = limitSearch(@(V, z) uav.trim(V, 0, Inf, P, z), 25, 1.0, 0.01, 60, P);
end


function gamma = bestClimb(P, Va)
% steepest steady climb at airspeed Va with throttle <= 1 (resolution 0.01 deg)
d2r = pi/180;
gamma = limitSearch(@(g, z) uav.trim(Va, g, Inf, P, z), 0, 1*d2r, 0.01*d2r, 45*d2r, P);
end


function x = limitSearch(trimAt, x, step, tol, xMax, P)
% continuation on x until the trim needs throttle > 1, the wing stalls or Newton fails
[~, ~, info] = trimAt(x, []);
z = info.z;
while step >= tol && x + step <= xMax
    [~, d, info] = trimAt(x + step, z);
    if info.converged && d(4) <= 1 && info.alpha < P.alpha0
        x = x + step;
        z = info.z;
    else
        step = step / 2;
    end
end
end


function tmp = shadowPackage(simRoot)
% copy +uav to a temporary folder with a propulsion.m that can use a table
tmp = tempname;
mkdir(tmp);
copyfile(fullfile(simRoot, '+uav'), fullfile(tmp, '+uav'));
src = fileread(fullfile(tmp, '+uav', 'propulsion.m'));
src = strrep(src, 'function [T, Q, Omega] = propulsion(', 'function [T, Q, Omega] = propulsionQuadratic(');
writeText(fullfile(tmp, '+uav', 'propulsionQuadratic.m'), src);
writeText(fullfile(tmp, '+uav', 'propulsion.m'), sprintf([ ...
    'function [T, Q, Omega] = propulsion(Va, dt, P)\n' ...
    '%%PROPULSION Dispatcher written by compareInSimulator (temporary copy).\n' ...
    'if isfield(P, ''propMap'')\n' ...
    '    [T, Q, Omega] = propulsionTable(Va, dt, P);\n' ...
    'else\n' ...
    '    [T, Q, Omega] = uav.propulsionQuadratic(Va, dt, P);\n' ...
    'end\n' ...
    'end\n']));
onPath = strsplit(path, pathsep);
if any(strcmp(onPath, simRoot)), rmpath(simRoot); end
addpath(tmp);
end


function writeText(file, txt)
fid = fopen(file, 'w');
fprintf(fid, '%s', txt);
fclose(fid);
end
