function [G_dev, ss_dev, lin_data] = calc_device_tf_polar(GFMInv_params, System_params, G_FQ, G_VP, opt, x_equi, model_type)
%CALC_DEVICE_TF_POLAR Linearized device model in polar power coordinates.
%   Inputs  : u = -[p_gfm; q_gfm]
%   Outputs : y = [theta_v; V]
%
%   theta_v = atan2(v_gfm_Q, v_gfm_D), and
%   V = sqrt(v_gfm_D^2 + v_gfm_Q^2).

    if nargin < 3 || isempty(G_FQ)
        G_FQ = tf([0], [1]);
    end

    if nargin < 4 || isempty(G_VP)
        G_VP = tf([0], [1]);
    end

    if nargin < 5 || isempty(opt)
        opt.VIenable = false;
        opt.VIxv = 0.1;
    end

    if nargin >= 6 && (ischar(x_equi) || isa(x_equi, 'string'))
        model_type = x_equi;
        x_equi = [];
    end

    if nargin < 7 || isempty(model_type)
        if isfield(opt, 'model_type')
            model_type = opt.model_type;
        else
            model_type = 'electromagnetic';
        end
    end

    if nargin < 6 || isempty(x_equi)
        x_equi = calc_equilibrium(GFMInv_params, System_params, G_FQ, G_VP, opt);
    end

    switch lower(char(model_type))
        case {'electromagnetic', 'emt', 'detailed'}
            [G_dev, ss_dev, lin_data] = calc_electromagnetic_polar_tf( ...
                GFMInv_params, System_params, G_FQ, G_VP, opt, x_equi);
        case {'electromechanical', 'emech', 'sync'}
            [G_dev, ss_dev, lin_data] = calc_electromechanical_polar_tf( ...
                GFMInv_params, System_params, opt, x_equi);
        otherwise
            error('Unknown model_type: %s', char(model_type));
    end
end

function [G_dev, ss_dev, lin_data] = calc_electromagnetic_polar_tf(GFMInv_params, System_params, G_FQ, G_VP, opt, x_equi)
    n_state = length(x_equi);
    dev_state_idx = [1:10, 13:n_state];
    x_dev0 = x_equi(dev_state_idx);
    [p0, q0] = calc_pq_from_full_state(x_equi);
    u0 = -[p0; q0];

    ssA = calc_numerical_jacobian( ...
        @(x_dev) calc_electromagnetic_polar_dx(x_dev, u0, x_equi, dev_state_idx, GFMInv_params, System_params, G_FQ, G_VP, opt), ...
        x_dev0, 1e-10);
    ssB = calc_numerical_jacobian( ...
        @(u) calc_electromagnetic_polar_dx(x_dev0, u, x_equi, dev_state_idx, GFMInv_params, System_params, G_FQ, G_VP, opt), ...
        u0, 1e-10);
    ssC = calc_numerical_jacobian( ...
        @(x_dev) calc_electromagnetic_polar_output(x_dev, x_equi, dev_state_idx), ...
        x_dev0, 1e-10);
    ssD = zeros(2, 2);

    ss_dev = ss(ssA, ssB, ssC, ssD);
    ss_dev.InputName = {'-p_gfm', '-q_gfm'};
    ss_dev.OutputName = {'theta_v', 'V'};
    ss_dev.StateName = make_state_names(dev_state_idx);
    ss_dev.Name = 'Electromagnetic';

    G_dev = tf(ss_dev);
    G_dev.Name = ss_dev.Name;

    y0 = calc_electromagnetic_polar_output(x_dev0, x_equi, dev_state_idx);
    lin_data.model_type = 'electromagnetic';
    lin_data.x_equi = x_equi;
    lin_data.device_state_index = dev_state_idx;
    lin_data.p_gfm_equi = p0;
    lin_data.q_gfm_equi = q0;
    lin_data.theta_v_equi = y0(1);
    lin_data.V_equi = y0(2);
end

function dx_dev = calc_electromagnetic_polar_dx(x_dev, u, x_template, dev_state_idx, GFMInv_params, System_params, G_FQ, G_VP, opt)
    x_full = x_template;
    x_full(dev_state_idx) = x_dev;

    p_gfm = -u(1);
    q_gfm = -u(2);

    v_od = x_full(1);
    v_oq = x_full(2);
    theta_gfm = x_full(9);

    [i_od, i_oq] = calc_current_from_pq(v_od, v_oq, p_gfm, q_gfm);
    x_full(11) = i_od * cos(theta_gfm) - i_oq * sin(theta_gfm);
    x_full(12) = i_od * sin(theta_gfm) + i_oq * cos(theta_gfm);

    dx_full = calc_dynamics(0, x_full, GFMInv_params, System_params, G_FQ, G_VP, opt);
    dx_dev = dx_full(dev_state_idx);
end

function y = calc_electromagnetic_polar_output(x_dev, x_template, dev_state_idx)
    x_full = x_template;
    x_full(dev_state_idx) = x_dev;

    v_od = x_full(1);
    v_oq = x_full(2);
    theta_gfm = x_full(9);

    v_D = v_od * cos(theta_gfm) - v_oq * sin(theta_gfm);
    v_Q = v_od * sin(theta_gfm) + v_oq * cos(theta_gfm);

    y = [atan2(v_Q, v_D); sqrt(v_D^2 + v_Q^2)];
end

function [G_dev, ss_dev, lin_data] = calc_electromechanical_polar_tf(GFMInv_params, System_params, opt, x_equi)
    x0 = [x_equi(9); x_equi(10)];
    [p0, q0] = calc_pq_from_full_state(x_equi);
    u0 = -[p0; q0];

    emech_params.voltage_mode = get_option(opt, 'emech_voltage_mode', 'q_droop');
    emech_params.V0 = sqrt(x_equi(1)^2 + x_equi(2)^2);

    ssA = calc_numerical_jacobian( ...
        @(x) calc_electromechanical_polar_dx(x, u0, GFMInv_params, System_params), ...
        x0, 1e-10);
    ssB = calc_numerical_jacobian( ...
        @(u) calc_electromechanical_polar_dx(x0, u, GFMInv_params, System_params), ...
        u0, 1e-10);
    ssC = calc_numerical_jacobian( ...
        @(x) calc_electromechanical_polar_output(x, u0, GFMInv_params, emech_params), ...
        x0, 1e-10);
    ssD = calc_numerical_jacobian( ...
        @(u) calc_electromechanical_polar_output(x0, u, GFMInv_params, emech_params), ...
        u0, 1e-10);

    ss_dev = ss(ssA, ssB, ssC, ssD);
    ss_dev.InputName = {'-p_gfm', '-q_gfm'};
    ss_dev.OutputName = {'theta_v', 'V'};
    ss_dev.StateName = {'theta_v', 'omega_gfm'};
    ss_dev.Name = 'Electromechanical';

    G_dev = tf(ss_dev);
    G_dev.Name = ss_dev.Name;

    y0 = calc_electromechanical_polar_output(x0, u0, GFMInv_params, emech_params);
    lin_data.model_type = 'electromechanical';
    lin_data.x_equi = x_equi;
    lin_data.emech_voltage_mode = emech_params.voltage_mode;
    lin_data.device_state_index = [9, 10];
    lin_data.p_gfm_equi = p0;
    lin_data.q_gfm_equi = q0;
    lin_data.theta_v_equi = y0(1);
    lin_data.V_equi = y0(2);
end

function dx = calc_electromechanical_polar_dx(x, u, GFMInv_params, System_params)
    omega_gfm = x(2);
    p_gfm = -u(1);

    dx = zeros(2, 1);
    dx(1) = System_params.omega0_nominal * omega_gfm;
    dx(2) = (GFMInv_params.p_ref - p_gfm - GFMInv_params.D * omega_gfm) / GFMInv_params.M;
end

function y = calc_electromechanical_polar_output(x, u, GFMInv_params, emech_params)
    theta_v = x(1);
    q_gfm = -u(2);

    switch lower(char(emech_params.voltage_mode))
        case 'constant'
            V = emech_params.V0;
        case {'q_droop', 'droop'}
            V = GFMInv_params.v_ref - GFMInv_params.Dv * (q_gfm - GFMInv_params.q_ref);
        otherwise
            error('Unknown opt.emech_voltage_mode: %s', char(emech_params.voltage_mode));
    end

    y = [theta_v; V];
end

function [i_od, i_oq] = calc_current_from_pq(v_od, v_oq, p_gfm, q_gfm)
    V2 = v_od^2 + v_oq^2;
    i_od = (v_od * p_gfm + v_oq * q_gfm) / (1.5 * V2);
    i_oq = (v_oq * p_gfm - v_od * q_gfm) / (1.5 * V2);
end

function [p_gfm, q_gfm] = calc_pq_from_full_state(x)
    v_od = x(1);
    v_oq = x(2);
    theta_gfm = x(9);
    i_LineD = x(11);
    i_LineQ = x(12);

    i_od = i_LineD * cos(theta_gfm) + i_LineQ * sin(theta_gfm);
    i_oq = -i_LineD * sin(theta_gfm) + i_LineQ * cos(theta_gfm);

    p_gfm = 1.5 * (v_od * i_od + v_oq * i_oq);
    q_gfm = 1.5 * (v_oq * i_od - v_od * i_oq);
end

function value = get_option(opt, field_name, default_value)
    if isstruct(opt) && isfield(opt, field_name)
        value = opt.(field_name);
    else
        value = default_value;
    end
end

function J = calc_numerical_jacobian(f, x0, tol)
    y0 = f(x0);
    J = zeros(length(y0), length(x0));
    for kk = 1:length(x0)
        x1 = x0;
        x2 = x0;
        x1(kk) = x1(kk) + tol;
        x2(kk) = x2(kk) - tol;
        J(:, kk) = (f(x1) - f(x2)) / (2 * tol);
    end
end

function state_names = make_state_names(dev_state_idx)
    base_names = { ...
        'v_od', 'v_oq', 'x_vd', 'x_vq', 'i_Ld', 'i_Lq', ...
        'x_id', 'x_iq', 'theta_gfm', 'omega_gfm', ...
        'i_LineD', 'i_LineQ'};

    state_names = cell(length(dev_state_idx), 1);
    for kk = 1:length(dev_state_idx)
        idx = dev_state_idx(kk);
        if idx <= length(base_names)
            state_names{kk} = base_names{idx};
        else
            state_names{kk} = sprintf('x_ctrl_%d', idx - length(base_names));
        end
    end
end
