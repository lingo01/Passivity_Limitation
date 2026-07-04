function J = func_numerical_Jacobi(f, x_equi, tol)
    n = length(x_equi);
    J = zeros(n, n);
    dx = tol;
    for k = 1:n
        x1 = x_equi;
        x1(k) = x1(k) + dx;
        x2 = x_equi;
        x2(k) = x2(k) - dx;
        J(:,k) = (f(x1) - f(x2)) / (2*dx);
    end
end