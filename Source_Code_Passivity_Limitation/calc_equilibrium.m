function x_equi = calc_equilibrium(GFMInv_params, System_params, G_FQ, G_VP, opt)
    % preparations
    if nargin <= 2
        G_FQ = tf([0], [1]);
        G_VP = tf([0], [1]);
    end
    
    % Virtual inductor parameter (default: not employed)
    if nargin <= 4
        opt.VIenable = false;
        opt.VIxv = 0.1;
    end

    if isfield(opt, 'fsolve_options')
        fsolve_opts = opt.fsolve_options;
    else
        max_iter = get_option(opt, 'fsolve_MaxIterations', 1e4);
        max_fun_eval = get_option(opt, 'fsolve_MaxFunctionEvaluations', 1e5);
        fsolve_opts = optimoptions('fsolve', ...
            'MaxIterations', max_iter, ...
            'MaxFunctionEvaluations', max_fun_eval);
    end

    vod_init = GFMInv_params.v_ref;
    voq_init = 0.0;
    xvd_init = 0.0;
    xvq_init = 0.0;
    iLd_init = GFMInv_params.p_ref / 1.5 / vod_init; % Approximate from P = 1.5 * vd * id
    iLq_init = GFMInv_params.q_ref / 1.5 / vod_init; % Approximate from Q = -1.5 * vd * iq (if voq=0)
    xid_init = 0.0;
    xiq_init = 0.0;
    theta_init = 0.0;
    omega_init = 0.0;
    i_LineD = 0.0;
    i_LineQ = 0.0;
        
    x_init = [vod_init; voq_init; xvd_init; xvq_init; iLd_init; iLq_init; xid_init; xiq_init; theta_init; omega_init; i_LineD; i_LineQ];
    
    % add cross-loop controllers
    matA_AQ = tf2ss(G_FQ.num{1}, G_FQ.den{1});
    matA_VP = tf2ss(G_VP.num{1}, G_VP.den{1});

    x_init = [x_init; zeros(size(matA_AQ,1),1); zeros(size(matA_VP,1),1)];

    x_equi = fsolve(@(x) calc_dynamics(0, x, GFMInv_params, System_params, G_FQ, G_VP, opt), x_init, fsolve_opts);
end

function value = get_option(opt, field_name, default_value)
    if isstruct(opt) && isfield(opt, field_name)
        value = opt.(field_name);
    else
        value = default_value;
    end
end
