%% 
%% DAY 3 - PROBLEM 4: 2D point-mass, vertical rise + kick + gravity turn (0 to 80 s)
% States: y = [h; x; V; gamma]   (gamma in radians, 90 deg = straight up)
clear; clc; close all;

P = params();
kick_deg = 2;                          % try 0.5, 2, 5

opts = odeset('RelTol',1e-9,'AbsTol',1e-9,'MaxStep',0.05);

% ---- Phase A: vertical rise (0 to tkick), gamma fixed at 90 deg ----
[tA, yA] = ode45(@(t,y) dyn(t,y,P,false), [0 P.tkick], [0; 0; 0.1; pi/2], opts);

% ---- Kick: tilt the velocity vector by kick_deg at t = tkick ----
y0 = yA(end,:)';
y0(4) = deg2rad(90 - kick_deg);

% ---- Phase B: gravity turn (tkick to tburn) ----
[tB, yB] = ode45(@(t,y) dyn(t,y,P,true), [P.tkick P.tburn], y0, opts);

t = [tA; tB];  Y = [yA; yB];
h = Y(:,1);  x = Y(:,2);  V = Y(:,3);  gm = Y(:,4);

% ---- q and max-Q ----
q = zeros(size(t));
for k = 1:numel(t)
    q(k) = 0.5 * std_atmosphere(h(k)) * V(k)^2;
end
[qmax, kq] = max(q);

fprintf('Kick = %.1f deg\n', kick_deg);
fprintf('At %.0f s : h = %.1f km, x = %.1f km, V = %.0f m/s, gamma = %.1f deg\n', ...
    P.tburn, h(end)/1e3, x(end)/1e3, V(end), rad2deg(gm(end)));
fprintf('Max-Q    : %.1f kPa at t = %.1f s\n', qmax/1e3, t(kq));

figure;
subplot(2,2,1); plot(x/1e3, h/1e3);  grid on; xlabel('x [km]');    ylabel('h [km]');
subplot(2,2,2); plot(t, rad2deg(gm)); grid on; xlabel('Time [s]');  ylabel('\gamma [deg]');
subplot(2,2,3); plot(t, V);          grid on; xlabel('Time [s]');  ylabel('V [m/s]');
subplot(2,2,4); plot(t, q/1e3);      grid on; xlabel('Time [s]');  ylabel('q [kPa]');

%% ---------------- local functions (keep at END) ----------------
function P = params()
P.g0 = 9.80665;  P.Re = 6371000;
P.m0 = 20000;  P.T = 400e3;  P.Isp = 280;  P.tburn = 80;
P.mdot  = P.T / (P.Isp * P.g0);
P.d = 1.7;  P.S = pi * P.d^2 / 4;
P.Cd = 0.3;
P.tkick = 8;                           % s, vertical rise time
end

function dy = dyn(t, y, P, turning)
h = max(y(1), 0);  V = y(3);  gm = y(4);
m   = P.m0 - P.mdot * t;               % t is absolute time
rho = std_atmosphere(h);
D   = 0.5 * rho * V * abs(V) * P.S * P.Cd;
g   = P.g0 * (P.Re / (P.Re + h))^2;

if turning
    gdot = -(g / max(V, 1)) * cos(gm); % gravity turn (thrust along velocity)
else
    gdot = 0;                          % vertical rise
end

dy = [ V * sin(gm);                    % h_dot
    V * cos(gm);                    % x_dot
    (P.T - D)/m - g * sin(gm);      % V_dot
    gdot ];                         % gamma_dot
end

function [rho, a, p, T] = std_atmosphere(h)
g0 = 9.80665;  R = 287.058;  gamma = 1.4;  r0 = 6356766;
h = max(h, 0);
H = r0 * h / (r0 + h);
Hb = [0 11000 20000 32000 47000 51000 71000 84852];
Lb = [-0.0065 0 0.001 0.0028 0 -0.0028 -0.002];
Tb = [288.15 216.65 216.65 228.65 270.65 270.65 214.65];
Pb = [101325 22632.06 5474.889 868.0187 110.9063 66.93887 3.956420];
Hc = min(H, Hb(end));
i  = find(Hc >= Hb, 1, 'last');
i  = min(i, numel(Lb));
if Lb(i) ~= 0
    T = Tb(i) + Lb(i) * (Hc - Hb(i));
    p = Pb(i) * (Tb(i) / T) ^ (g0 / (Lb(i) * R));
else
    T = Tb(i);
    p = Pb(i) * exp(-g0 * (Hc - Hb(i)) / (R * Tb(i)));
end
if H > Hb(end)
    p = p * exp(-(H - Hb(end)) / 6000);
end
rho = p / (R * T);
a   = sqrt(gamma * R * T);
end
