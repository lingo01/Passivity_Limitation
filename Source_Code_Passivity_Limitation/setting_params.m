function [System_params, GFMInv_params] = setting_params()
    % network parameters
    
    % NOTE: if the network is resistive, all controller filter parameters
    % should be re-tuning.
    System_params.Lg = 0.1885/(100*pi);
    System_params.Rg = 0.01; % default 0.01
    
    System_params.theta_inf = 0;
    System_params.V_inf = 1;
    
    System_params.omega0_nominal = 100*pi;

    System_params.Xg = System_params.Lg * System_params.omega0_nominal;
    
    % device parameters
    GFMInv_params.Lf = 0.012/(100*pi);
    GFMInv_params.Rf = 0.001;
    GFMInv_params.Cf = 0.044/(100*pi);
    
    GFMInv_params.p_ref = 1.0;
    GFMInv_params.v_ref = 1;
    GFMInv_params.q_ref = 0.0;
    GFMInv_params.M = 5;
    GFMInv_params.D = 10;
    GFMInv_params.Dv = 1;
    GFMInv_params.kip = 0.3;
    GFMInv_params.kii = 7.854;
    GFMInv_params.kvp = 0.1;
    GFMInv_params.kvi = 0.1;
    GFMInv_params.tau = 0.002;
end