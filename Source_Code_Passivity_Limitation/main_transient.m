clear all; clc; close all;

%% settings

% system parameters
[System_params, GFMInv_params] = setting_params();

% simulation settings
te = 10;
dt = 50e-6;
tspan = 0:dt:te;
opts = odeset('RelTol',1e-6,'AbsTol',1e-8);

% SCR sequence
SCR_seq = [2, 10];

% transient simulation settings
transient_opt.disturb = 'p_ref';
transient_opt.VIenable = false;
transient_opt.VIxv = 0.1;

%% simulations under varied SCRs (separated simulation)

for rr = 1:length(SCR_seq)
System_params.Lg = 1 / SCR_seq(rr) / (100*pi);

%% w/o cross-loop controller

% compute equilibrium
x_equi = calc_equilibrium(GFMInv_params, System_params, tf([0],[1]), tf([0],[1]), transient_opt);

% small-signal analysis
Jacobi = func_numerical_Jacobi(@(x) calc_dynamics(0, x, GFMInv_params, System_params, tf([0],[1]), tf([0],[1]), transient_opt), x_equi, 1e-10);

% simulation
[t, x] = ode15s(@(t, x) calc_dynamics(t, x, GFMInv_params, System_params, tf([0],[1]), tf([0],[1]), transient_opt), tspan, x_equi, opts);
[p, q] = calc_power(x);


%% plots
figure(1);
subplot(1,2,1); hold on; box on;
plot(t, x(:,10), 'LineWidth', 1.5);
title('(a)'); ylabel('f (Hz)'); xlabel('Time (s)')

subplot(1,2,2); hold on; box on;
plot(t, sqrt(x(:,1).^2+x(:,2).^2) - sqrt(x_equi(1).^2+x_equi(2).^2), 'LineWidth', 1.5);
title('(b)'); ylabel('V (V)'); xlabel('Time (s)')
end