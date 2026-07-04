clear all; clc; close all;

%% settings
[System_params, GFMInv_params] = setting_params();

% Keep this consistent with main_transient.m when comparing SCR cases.
tf_opt.disturb = 'none';
tf_opt.VIenable = false;
tf_opt.VIxv = 0.1;
tf_opt.emech_voltage_mode = 'q_droop';

G_FQ = tf([0], [1]);
G_VP = tf([0], [1]);

SCR_seq = [3, 10];
w = logspace(-2, 7, 2000);

%% equivalent open-loop transfer functions under varied SCRs
% Device:  G = [theta_v; V] / -[p_gfm; q_gfm]
% Network: H = [p_gfm; q_gfm] / [theta_v; V]
% Loop:    L = G * H
n_scr = length(SCR_seq);
G_scr = cell(n_scr, 1);
H_scr = cell(n_scr, 1);
L_scr = cell(n_scr, 1);
ss_scr = cell(n_scr, 1);
lin_scr = cell(n_scr, 1);
System_scr = cell(n_scr, 1);
legend_text = cell(n_scr, 1);

for rr = 1:n_scr
    System_rr = System_params;
    System_rr.Lg = 1 / SCR_seq(rr) / (100*pi);
    System_rr.Xg = System_rr.Lg * System_rr.omega0_nominal;

    x_equi = calc_equilibrium(GFMInv_params, System_rr, G_FQ, G_VP, tf_opt);
    [G_scr{rr}, ss_scr{rr}, lin_scr{rr}] = calc_device_tf_polar( ...
        GFMInv_params, System_rr, G_FQ, G_VP, tf_opt, x_equi, 'electromagnetic');

    H_scr{rr} = calc_network_H(System_rr, x_equi);
    L_scr{rr} = minreal(G_scr{rr} * H_scr{rr}, [], false);

    System_scr{rr} = System_rr;
    legend_text{rr} = sprintf('SCR = %g', SCR_seq(rr));
end

for rr = 1:length(SCR_seq)
    fprintf('SCR = %g, Lg = %.6g, theta_v = %.6g, V = %.6g, p = %.6g, q = %.6g\n', ...
        SCR_seq(rr), System_scr{rr}.Lg, lin_scr{rr}.theta_v_equi, ...
        lin_scr{rr}.V_equi, lin_scr{rr}.p_gfm_equi, lin_scr{rr}.q_gfm_equi);
end

%% bode plot of equivalent open-loop transfer functions
figure(1);
bode_args = cell(1, n_scr + 1);
for rr = 1:n_scr
    bode_args{rr} = L_scr{rr};
end
bode_args{end} = w;
h = bodeplot(bode_args{:});
setoptions(h, 'PhaseWrapping', 'on', 'PhaseWrappingBranch', -180);
grid on;
legend(legend_text, 'Location', 'best');
title('Equivalent open-loop transfer functions G(s)H(s) under different SCRs');

ax = findall(gcf, 'Type', 'axes');
for kk = 1:length(ax)
    xlabel(ax(kk), '');
    ylabel(ax(kk), '');
end

%% signed-log real parts of equivalent open-loop G(s)
figure(2);
color_order = get(gca, 'ColorOrder');
G0 = 1;

for out_idx = 1:2
    for in_idx = 1:2
        subplot(2, 2, (out_idx - 1)*2 + in_idx);
        hold on; box on; grid on;

        for rr = 1:n_scr
            freq_resp = freqresp(L_scr{rr}(out_idx, in_idx), w);
            re_resp = real(squeeze(freq_resp));
            re_resp_plot = sign(re_resp) .* log10(1 + abs(re_resp));
            plot(w, re_resp_plot, ...
                'LineWidth', 1.4, ...
                'Color', color_order(mod(rr - 1, size(color_order, 1)) + 1, :));
        end

        set(gca, 'XScale', 'log');
        title(sprintf('$(GH)_{%d%d}$', out_idx, in_idx), 'Interpreter', 'latex');
        xlabel('$\omega\ \mathrm{(rad/s)}$', 'Interpreter', 'latex');
        ylabel('$\mathrm{sgn}(\Re\{(GH)_{ij}\})\log_{10}\!\left(1+|\Re\{(GH)_{ij}\}|\right)$', ...
            'Interpreter', 'latex');
    end
end

legend(legend_text, 'Location', 'best');
sgtitle('Signed-log real parts of equivalent open-loop transfer-function elements');
