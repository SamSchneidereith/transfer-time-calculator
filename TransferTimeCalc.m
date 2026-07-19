%% LEO Satellite Transfer Departure Time and Duration Calculator - Wm. Schneidereith, 2026
%% Constants and Orbit Parameters
close all; clc; clear;

R_earth = 6378137; % Earth's radius [m]
mu_earth = 3.986e14; % Earth's gravitational parameter [m^3/s^2]
J2_earth = 0.0010826298; % Earth's degree-two zonal harmonic []

a_p = 350e3 + R_earth;      % Semimajor axis of parking orbit [m]
a_tgt = 550e3 + R_earth;    % Semimajor axis of target orbit [m]
e = 0.001;                  % Eccentricity []
i = deg2rad(53);            % Inclination [rad]
a_dot = 4.7 / (86.4);       % Altitude raise velocity modeled as const. along track acc. [km/day -> m/s]
delta_RAAN  = deg2rad(20);  % Difference in RAAN between target and parking orbits (>0) [rad]
delta_theta = deg2rad(20);  % Difference in along track angle between target and parking orbits (>0) [rad]

% Perturbation Rates (Calculated from above):
RAAN_dot_p    = J2_RAAN(a_p, e, i, R_earth, mu_earth, J2_earth);
RAAN_dot_tgt  = J2_RAAN(a_tgt, e, i, R_earth, mu_earth, J2_earth);
theta_dot_p   = J2_M_secular(a_p, e, i, R_earth, mu_earth, J2_earth) + J2_omega_secular(a_p, e, i, R_earth, mu_earth, J2_earth);
theta_dot_tgt = J2_M_secular(a_tgt, e, i, R_earth, mu_earth, J2_earth) + J2_omega_secular(a_tgt, e, i, R_earth, mu_earth, J2_earth);

Ts = 2*pi/(theta_dot_p - theta_dot_tgt); % Synodic period [s]

%% Transfer Duration

theta_dotdot = @(a) -(3/2) * (sqrt(mu_earth./a.^3)./a).* a_dot;
delta_t_t = (theta_dot_tgt - theta_dot_p)/theta_dotdot((a_p + a_tgt)/2);
fprintf("Transfer Time: %.2f days\n\n", delta_t_t/3600/24);

%% Transfer Time of Departure

t0 = 0; % Epoch of above state [s]

% t_d for RAAN alignment
delta_RAAN_t = delta_t_t * (RAAN_dot_p - RAAN_dot_tgt)/2;
t_d_RAAN = t0 + (delta_RAAN - delta_RAAN_t) / (RAAN_dot_p - RAAN_dot_tgt);
fprintf("Time of Departure for RAAN  alignment: Day %.2f \n", t_d_RAAN/3600/24);

% t_d for along track angle alignment
delta_theta_t = delta_t_t * (theta_dot_p - theta_dot_tgt)/2;
delta_t_d_theta = mod(wrapTo2Pi(delta_theta - delta_theta_t)/(theta_dot_p - theta_dot_tgt), Ts);
N = round((t_d_RAAN - t0 - delta_t_d_theta)/Ts);
t_d_theta = t0 + delta_t_d_theta + N*Ts;
fprintf("Time of Departure for theta alignment: Day %.2f \n\n", t_d_theta/3600/24);

% RAAN Error
eps_RAAN = abs(t_d_theta - t_d_RAAN) * (RAAN_dot_p - RAAN_dot_tgt);
eps_RAAN_max = Ts/2 * (RAAN_dot_p - RAAN_dot_tgt);
fprintf("RAAN Error: %.2f deg\n", rad2deg(eps_RAAN))
fprintf("Max possible RAAN error: %.2f deg\n\n", rad2deg(eps_RAAN_max))

delta_RAAN_dot_eps = eps_RAAN/delta_t_t;
% fprintf("Required propulsive RAAN-offset rate for correction: %.2f deg/s\n", rad2deg(delta_RAAN_dot_eps))

%% Deviations from Time-Optimal Solution
a_w = 420e3 + R_earth; % Semimajor axis of waypoint orbit
a_r = 560e3 + R_earth; % Semimajor axis of reverse-precession orbit
delta_t_d = -1 * 3600*24; % Deviation from depature time [s]; delta_t < 0 leaving before t_d ideal, delta_t > 0 leaving after

RAAN_dot_w = J2_RAAN(a_w, e, i, R_earth, mu_earth, J2_earth);
theta_dot_w = J2_M_secular(a_w, e, i, R_earth, mu_earth, J2_earth) + J2_omega_secular(a_w, e, i, R_earth, mu_earth, J2_earth);
if delta_t_d > 0
    RAAN_dot_w = J2_RAAN(a_r, e, i, R_earth, mu_earth, J2_earth);
    theta_dot_w = J2_M_secular(a_r, e, i, R_earth, mu_earth, J2_earth) + J2_omega_secular(a_r, e, i, R_earth, mu_earth, J2_earth);
end

delta_t_w_RAAN = -delta_t_d * (RAAN_dot_p - RAAN_dot_tgt) / (RAAN_dot_w - RAAN_dot_tgt);
delta_t_w_theta = -delta_t_d * (theta_dot_p - theta_dot_tgt) / (theta_dot_w - theta_dot_tgt);
delta_t_w = delta_t_w_theta;
delta_t_tot = delta_t_d + delta_t_w;

if delta_t_d ~= 0
    fprintf("Deviation from time optimal solution: Δt_d = %+.2f days\n", delta_t_d/3600/24)
    fprintf("Total increase in duration of transfer: %+.2f days\n", delta_t_tot/3600/24)
    fprintf("Time spent in waypoint orbit for RAAN  alignment: %.2f days\n", delta_t_w_RAAN/3600/24)
    fprintf("Time spent in waypoint orbit for theta alignment: %.2f days\n\n", delta_t_w_theta/3600/24)
end

%% J2 Perturbation Functions

function RAAN_dot = J2_RAAN(a, e, i, R, mu, J2) % in rad/s
    n = sqrt(mu/a^3);
    p = a*(1 - e^2);
    RAAN_dot = (3/2) * (n*R^2*J2) / (p^2) * cos(i);
end

function M_dot = J2_M_secular(a, e, i, R, mu, J2)
    n = sqrt(mu/a^3);
    p = a*(1 - e^2);

    M_dot = n + (3/4) * (n*R^2*J2) / (a*p) * (3*cos(i)^2 - 1);
end

function omega_dot = J2_omega_secular(a, e, i, R, mu, J2)
    n = sqrt(mu/a^3);
    p = a*(1 - e^2);

    omega_dot = (3/4) * (n*R^2*J2) / (p^2) * (5*cos(i)^2 - 1);
end

% function t_d_theta = time_departure_theta(t0, delta_theta, theta_dot_p, theta_dot_tgt, Ts)

%% Plots

a_list = linspace(R_earth, a_tgt, 1000);
RAAN_dot_list = zeros(1, length(a_list));
theta_dot_list = zeros(1, length(a_list));
for k = 1:length(a_list)
    RAAN_dot_list(k) = J2_RAAN(a_list(k), e, i, R_earth, mu_earth, J2_earth);
    theta_dot_list(k) = J2_M_secular(a_list(k), e, i, R_earth, mu_earth, J2_earth) + J2_omega_secular(a_list(k), e, i, R_earth, mu_earth, J2_earth);
end

% figure

% plot(a_list, RAAN_dot_list)
% title("RAAN dot vs a")
% 
% figure
% plot(a_list, theta_dot_list)
% title("\theta_dot vs a")