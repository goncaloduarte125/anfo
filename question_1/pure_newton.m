function [x_min, r, p] = pure_newton(ic, n, func)

    syms x y

    jacob = jacobian(func, [x, y]);
    hess  = jacobian([jacob(1), jacob(2)], [x, y]);

    jacob_1    = matlabFunction(jacob(1),  'Vars', [x y]);
    jacob_2    = matlabFunction(jacob(2),  'Vars', [x y]);
    hessian_11 = matlabFunction(hess(1,1), 'Vars', [x y]);
    hessian_12 = matlabFunction(hess(1,2), 'Vars', [x y]);
    hessian_21 = matlabFunction(hess(2,1), 'Vars', [x y]);
    hessian_22 = matlabFunction(hess(2,2), 'Vars', [x y]);

    x_k = ic(:);
    r = zeros(n+1, 1);

    jacobian_matrix = [jacob_1(x_k(1), x_k(2));
                       jacob_2(x_k(1), x_k(2))];

    hessian_matrix = [hessian_11(x_k(1), x_k(2)), hessian_12(x_k(1), x_k(2));
                      hessian_21(x_k(1), x_k(2)), hessian_22(x_k(1), x_k(2))];

    if norm(jacobian_matrix) == 0
        error("Gradient of the initial condition can not be equal to zero.")
    end

    lambda = eig(hessian_matrix);
    if any(lambda <= 0)
        error("Hessian at the initial condition must be positive definite.")
    end

    for i = 1:n

        hessian_matrix = [hessian_11(x_k(1), x_k(2)), hessian_12(x_k(1), x_k(2));
                          hessian_21(x_k(1), x_k(2)), hessian_22(x_k(1), x_k(2))];

        jacobian_matrix = [jacob_1(x_k(1), x_k(2));
                           jacob_2(x_k(1), x_k(2))];

        s_k = linsolve(hessian_matrix, -jacobian_matrix);

        x_k = s_k + x_k;

        r(i) = norm(jacobian_matrix);
    end

    r(n+1) = norm([jacob_1(x_k(1), x_k(2));
                   jacob_2(x_k(1), x_k(2))]);

    % experimental rate of convergence:  p(k) = log(r(k+1)/r(k)) / log(r(k)/r(k-1))
    p = NaN(n+1, 1);
    for k = 2:n
        if r(k-1) > 0 && r(k) > 0 && r(k+1) > 0 && r(k) ~= r(k-1)
            p(k) = log(r(k+1)/r(k)) / log(r(k)/r(k-1));
        end
    end

    x_min = x_k;

end