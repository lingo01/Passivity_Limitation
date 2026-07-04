function dx = calc_dynamics(t, x, GFMInv_params, System_params, G_FQ, G_VP, opt)
    %% preparations
    if nargin <= 4
        G_FQ = tf([0], [1]);
        G_VP = tf([0], [1]);
    end

    if nargin <= 6
        opt.disturb = 'p_ref';
        opt.VIenable = false;
        opt.VIxv = 0.1;
    end

    % transfer cross-loop controllers into state space model
    [matA_FQ, matB_FQ, matC_FQ, matD_FQ] = tf2ss(G_FQ.num{1}, G_FQ.den{1});
    [matA_VP, matB_VP, matC_VP, matD_VP] = tf2ss(G_VP.num{1}, G_VP.den{1});
    
    % define the order of state variants
    dx = zeros(12 + size(matA_FQ,1) + size(matA_VP,1), 1); % 12 state variables for GFM and line dynamics
   
    % bias of GFM and system states
    v_od = x(1);
    v_oq = x(2);
    x_vd = x(3); % d-axis integrator state of voltage control loop
    x_vq = x(4); % q-axis integrator state of voltage control loop
    i_Ld = x(5); % d-axis current of filter inductor
    i_Lq = x(6); % q-axis current of filter inductor
    x_id = x(7); % d-axis integrator state of current control loop
    x_iq = x(8); % q-axis integrator state of current control loop
    theta_gfm = x(9); % Internal angle of GFM (d-axis relative to global D-axis)
    omega_gfm = x(10);% Rotor angular frequency deviation of GFM (rad/s, p.u. of omega_sync if M is in p.u. time)
    i_LineD = x(11); % D-axis component of line current
    i_LineQ = x(12); % Q-axis component of line current

    %% paramter deinitions
    % GFM dynamic parameters
    p_ref = GFMInv_params.p_ref;
    v_ref = GFMInv_params.v_ref;
    q_ref = GFMInv_params.q_ref;
    Cf    = GFMInv_params.Cf;
    Lf    = GFMInv_params.Lf;
    kip   = GFMInv_params.kip;
    kii   = GFMInv_params.kii;
    kvp   = GFMInv_params.kvp;
    kvi   = GFMInv_params.kvi;
    tau   = GFMInv_params.tau;
    dv    = GFMInv_params.Dv; % Q-V droop coefficient
    d_damping = GFMInv_params.D; % P-omega damping coefficient
    Rf = GFMInv_params.Rf; % Filter resistance (if included in the model)
    omega0_nominal = System_params.omega0_nominal; % Synchronous angular frequency (e.g., 2*pi*50 or 1 p.u.)
    M     = GFMInv_params.M; % Inertia

    % system dynamic paramters
    Lg = System_params.Lg;
    rg = System_params.Rg; % Line resistance

    theta_inf = System_params.theta_inf;
    V_inf = System_params.V_inf;

    % set disturbance
    if t >= 1
        if strcmp(opt.disturb, 'p_ref')
            p_ref = p_ref * 1.05;
        elseif strcmp(opt.disturb, 'q_ref')
            q_ref = q_ref * 1.05;
        elseif strcmp(opt.disturb, 'v_ref')
            v_ref = v_ref * 1.05;
        elseif strcmp(opt.disturb, 'theta_gfm')
            theta_gfm = theta_gfm * 1.05;
        elseif strcmp(opt.disturb, 'short-circuit')
            if t <= 1.1 % clearing time CT = 0.1 seconds
                V_inf = 0.75;
            end
        else
            
        end
    end

    %% framework transformation
    % GFM output voltage in (D,Q) frameworks
    v_gfm_D = v_od * cos(theta_gfm) - v_oq * sin(theta_gfm);
    v_gfm_Q = v_od * sin(theta_gfm) + v_oq * cos(theta_gfm);

    % GFM output current in (d,q) frameworks
    i_od = i_LineD * cos(theta_gfm) + i_LineQ * sin(theta_gfm);
    i_oq = -i_LineD * sin(theta_gfm) + i_LineQ * cos(theta_gfm);

    % GFM output voltage in (D,Q) frameworks
    V_inf_D = V_inf * cos(theta_inf);
    V_inf_Q = V_inf * sin(theta_inf);

    % active and reactive power computation
    p_gfm = 1.5 * (v_od * i_od + v_oq * i_oq);
    q_gfm = 1.5 * (v_oq * i_od - v_od * i_oq); % Note: q = vq*id - vd*iq

    %% cross-loop controller dynamics
    % G_FQ dynamics
    order_FQ = size(matA_FQ,1);
    dx(12+1:12+order_FQ) = matA_FQ * x(12+1:12+order_FQ) + matB_FQ * (-1 * (q_gfm - q_ref));
    omega_cross = matC_FQ * x(12+1:12+order_FQ) + matD_FQ * (-1 * (q_gfm - q_ref));
    if min(size(omega_cross)) == 0  % Do not apply the cross-loop controller
        omega_cross = 0;
    end

    % G_VP dynamics
    dx(12+order_FQ+1:end) = matA_VP * x(12+order_FQ+1:end) + matB_VP * (-1 * (p_gfm - p_ref));
    v_cross = matC_VP * x(12+order_FQ+1:end) + matD_VP * (-1 * (p_gfm - p_ref));
    if min(size(v_cross)) == 0  % Do not apply the cross-loop controller
        v_cross = 0;
    end

    % limiter
    v_cross = calc_limiter(v_cross, [-0.005, 0.005]*2);

    % applying cross-loop control adjustments
    omega_gfm_new = omega_gfm + omega_cross; % Adjust GFM angle
    v_new = v_ref + v_cross;             % Adjust GFM voltage reference
    
    %% GFM internal dynamics and line dynamics
    % Swing equation
    dx(10) = (p_ref - p_gfm - d_damping * (omega_gfm)) / M; % d(omega_gfm)/dt
    dx(9)  = omega0_nominal * omega_gfm_new; % d(theta_gfm)/dt, theta_gfm is absolute angle

    % Voltage control loop
    if ~opt.VIenable % if not employing the virtual inductor control
        vod_ref = v_new - dv * (q_gfm - q_ref); % Q-V droop
        voq_ref = 0; % Typically, the q-axis voltage reference is zero
    else
        vod_ref = v_new - dv * (q_gfm - q_ref) + opt.VIxv * i_Lq; % Q-V droop
        voq_ref = 0 - opt.VIxv * i_Ld; % Typically, the q-axis voltage reference is zero
    end

    dx(3) = vod_ref - v_od; % d(x_vd)/dt
    dx(4) = voq_ref - v_oq; % d(x_vq)/dt

    % Current reference calculation (from voltage loop output)
    iLd_ref = kvp * (vod_ref - v_od) + kvi * x_vd - omega0_nominal * Cf * v_oq + i_od;
    iLq_ref = kvp * (voq_ref - v_oq) + kvi * x_vq + omega0_nominal * Cf * v_od + i_oq;

    iLd_ref = calc_limiter(iLd_ref, [-1.5, 1.5]);
    iLq_ref = calc_limiter(iLq_ref, [-1.5, 1.5]);

    % Current control loop
    dx(7) = iLd_ref - i_Ld; % d(x_id)/dt
    dx(8) = iLq_ref - i_Lq; % d(x_iq)/dt

    % PWM voltage calculation (output of current loop)
    v_id_pwm = kip * (iLd_ref - i_Ld) + kii * x_id + v_od - omega0_nominal * Lf * i_Lq;
    v_iq_pwm = kip * (iLq_ref - i_Lq) + kii * x_iq + v_oq + omega0_nominal * Lf * i_Ld;

    v_id_pwm = calc_limiter(v_id_pwm, [-1.2, 1.2]);
    v_iq_pwm = calc_limiter(v_iq_pwm, [-1.2, 1.2]);

    % LC filter dynamics (inductor current)
    dx(5) = (v_id_pwm - v_od - Rf * i_Ld + omega0_nominal * (1+omega_gfm) * Lf * i_Lq) / Lf;
    dx(6) = (v_iq_pwm - v_oq - Rf * i_Lq - omega0_nominal * (1+omega_gfm) * Lf * i_Ld) / Lf;

    % LC filter dynamics (capacitor voltage)
    dx(1) = (i_Ld - i_od + omega0_nominal * (1+omega_gfm) * Cf * v_oq) / Cf;
    dx(2) = (i_Lq - i_oq - omega0_nominal * (1+omega_gfm) * Cf * v_od) / Cf;

    % Line dynamic equations (global DQ reference frame)
    dx(11) = (v_gfm_D - V_inf_D + omega0_nominal*Lg*i_LineQ - rg*i_LineD) / Lg;
    dx(12) = (v_gfm_Q - V_inf_Q - omega0_nominal*Lg*i_LineD - rg*i_LineQ) / Lg;
end

function x_lim = calc_limiter(x, lim)
    min_lim = lim(1);
    max_lim = lim(2);

    % Limiter function to constrain x within [min_lim, max_lim]
    if x >= max_lim
        x_lim = max_lim;
    elseif x <= min_lim
        x_lim = min_lim;
    else
        x_lim = x;
    end
end