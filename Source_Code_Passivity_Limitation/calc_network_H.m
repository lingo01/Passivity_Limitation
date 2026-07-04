%%
function [H] = calc_network_H(System_params, x_equi)

    Lg = System_params.Lg;
    Rg = System_params.Rg;
    w1 = System_params.omega0_nominal;
    Xg = Lg * w1;

    A = x_equi(9);
    V = sqrt(x_equi(1)^2 + x_equi(2)^2);
    A_v = atan2(x_equi(2), x_equi(1));
    v_D = V * cos(A + A_v);
    v_Q = V * sin(A + A_v);
    % I = sqrt(x_equi(11)^2 + x_equi(12)^2);
    % A_i = atan(x_equi(12)/x_equi(11));
    % i_D = I * cos(A + A_i);
    % i_Q = I * sin(A + A_i);
    I_complex = (v_D+1j*v_Q-1) / (Rg+1j*Xg);
    I = abs(I_complex);
    i_D = real(I_complex);
    i_Q = imag(I_complex);

    P = 1.5*(i_D*v_D+i_Q*v_Q);
    Q = 1.5*(i_D*v_Q-i_Q*v_D);


    s = tf('s');

        % coefficients for H elements
        % H_PV
        a2 = Lg^2*P/V;
        a1 = 1.5*Lg*V + 2*Lg*Rg*P/V;
        a0 = Rg^2*P/V + 1.5*Rg*V + Xg^2*P/V;
        % H_QA
        b2 = Lg^2*P;
        b1 = 2*Lg*Rg*P - 1.5*Lg*V^2;
        b0 = Rg^2*P - 1.5*Rg*V^2 + Xg^2*P;
        % H_PA
        c2 = -Lg^2*Q;
        c1 = -2*Lg*Rg*Q;
        c0 = 1.5*Xg*V^2 - (Rg^2 + Xg^2)*Q;
        % H_QV
        d2 = Lg^2*Q/V;
        d1 = 2*Lg*Rg*Q/V;
        d0 = 1.5*Xg*V + (Rg^2 + Xg^2)*Q/V;

        den = (Rg + s*Lg)^2 + (Xg)^2;

        H_PV = (a2*s^2 + a1*s + a0) / den;
        H_QA = (b2*s^2 + b1*s + b0) / den;
        H_PA = (c2*s^2 + c1*s + c0) / den;
        H_QV = (d2*s^2 + d1*s + d0) / den;

        H = [H_PA, H_PV; H_QA, H_QV];

        % % temp test
        % M = 5;
        % D = 10;
        % Dv = 1;
        % Cf = 0.044/(100*pi);
        % kvp = 0.1;
        % kvi = 0.1;
        % 
        % Giinv = (Cf*s^2 + kvp*s + kvi) / (kvp*s + kvi); 
        % 
        % 
        % G11inv = s*(M*s+D) * Giinv;
        % G22inv = Dv * Giinv;
        % 
        % test_poly = +( den*G11inv + c2*s^2 + c1*s + c0) * (den*G22inv + d2*s^2 + d1*s + d0)...
        % - (b2*s^2 + b1*s + b0) * (c2*s^2 + c1*s + c0);
        % 
        % z = zero(test_poly)
        % 
        

        % calcPolLineTransferFunction(1, w1, 1, Lg, V, A)
        % 
        % H_lead1(1,1) = tf2lead1(H(1,1));
        % H_lead1(1,2) = tf2lead1(H(1,2));
        % H_lead1(2,1) = tf2lead1(H(2,1));
        % H_lead1(2,2) = tf2lead1(H(2,2));
end

% function G1 = tf2lead1(G)
% % 将传递函数G转换为分母首项系数为r的标准型
% r = 0.01^2;
% [num, den] = tfdata(G, 'v');
% if den(1) == 0
%     error('分母首项系数为0，无法归一化');
% end
% scale = r / den(1);
% G1 = tf(num * scale, den * scale);
% end
