clear all; clc; close all;

%% initialization
[System_params, GFMInv_params] = setting_params();

s = tf('s');

w = logspace(-3, 10, 10000);

%% modeling 

% modeling of EMT loops
G_SL = GFMInv_params.Dv / (GFMInv_params.tau * s + 1);
G_VL = (GFMInv_params.kvp*s + GFMInv_params.kvi) / (GFMInv_params.Cf*s^2 + GFMInv_params.kvp*s + GFMInv_params.kvi);
G_IL = (GFMInv_params.kip*s + GFMInv_params.kii) / (GFMInv_params.Lf*s^2 + (GFMInv_params.kip+GFMInv_params.Rf)*s + GFMInv_params.kii);
G_DL = 1 / (0.0001*s + 1);

% modeling with different relative degree
G_RD_1 = G_SL;
G_RD_2 = G_VL * G_RD_1;
G_RD_3 = G_IL * G_RD_2;
G_RD_4 = G_DL * G_RD_3;

%% Nyquist plots of device dynamics with different relative degree
G_list = {G_RD_1, G_RD_2, G_RD_3, G_RD_4};
legend_text = {'𝔫=1', '𝔫=2', '𝔫=3', '𝔫=4'};

colors = [
	0.70, 0.84, 0.98;
	0.47, 0.69, 0.93;
	0.24, 0.53, 0.84;
	0.07, 0.34, 0.64
];

figure(1);
hold on;
for k = 1:numel(G_list)
	[re, im] = nyquist(G_list{k}, w);
	re = squeeze(re);
	im = squeeze(im);

	plot(re, im, 'LineWidth', 1.6, 'Color', colors(k, :), 'DisplayName', legend_text{k});
	plot(re, -im, 'LineWidth', 1.6, 'Color', colors(k, :), 'HandleVisibility', 'off');
end
box on;
axis equal;
xlabel('$\Re(G)$','Interpreter','latex');
ylabel('$\Im(G)$','Interpreter','latex');

%% passivization with dynamic operators
% 1/G_VL = 1 + s * tau_v
% 1/G_IL = 1 + s * tau_i
tau_v = GFMInv_params.Cf * s / (GFMInv_params.kvp*s+GFMInv_params.kvi);
tau_i = (GFMInv_params.Lf * s + GFMInv_params.Rf) / (GFMInv_params.kip*s+GFMInv_params.kii);

operator_Q = 1 + s * (tau_v + tau_i); 
% noticing lambda_min(H)<0 (network reversal), we can take H=lambda_min(H)*I<0 as its worst case
% Then, the network condition sgn(w)*Im(QP)(H+H^T)<=0
% is equivalent to sgn(w)*Im(QP)>=0

sigma_dev = 1;
figure(2);
G_fig3 = s * operator_Q * G_RD_3 / (1 - sigma_dev * operator_Q * G_RD_3);
[re3, im3] = nyquist(G_fig3, w);
re3 = squeeze(re3);
im3 = squeeze(im3);

hold on;
plot(re3, im3, 'LineWidth', 1.6, 'Color', colors(4, :), ...
	'DisplayName', ['sigma dev=', num2str(sigma_dev)]);
plot(re3, -im3, 'LineWidth', 1.6, 'Color', colors(4, :), 'HandleVisibility', 'off');
box on;
axis equal;
xlabel('$\Re(G)$','Interpreter','latex');
ylabel('$\Im(G)$','Interpreter','latex');
legend('Interpreter', 'none', 'Location', 'best');
