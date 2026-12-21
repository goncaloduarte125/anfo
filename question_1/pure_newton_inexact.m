function [x_min] = pure_newton_inexact(ic, n, gamma, beta, c1, func)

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

    jacobian_matrix = [jacob_1(x_k(1), x_k(2));
                       jacob_2(x_k(1), x_k(2))];

    if norm(jacobian_matrix) == 0
        error("Gradient of the initial condition can not be equal to zero.")
    end

    for i = 1:n

        jacobian_matrix = [jacob_1(x_k(1), x_k(2));
                           jacob_2(x_k(1), x_k(2))];

        if norm(jacobian_matrix) < 1e-10
            break
        end

        hessian_matrix = [hessian_11(x_k(1), x_k(2)), hessian_12(x_k(1), x_k(2));
                          hessian_21(x_k(1), x_k(2)), hessian_22(x_k(1), x_k(2))];

        lambda = eig(hessian_matrix);
        tau_k  = max(0, gamma - min(lambda));
        E_k    = tau_k*eye(2);
        B_k    = hessian_matrix + E_k;

        p_k     = linsolve(B_k, -jacobian_matrix);
        alpha_k = armijo_back(x_k, p_k, beta, c1, func);
        x_k     = x_k + alpha_k*p_k;

    end

    x_min = x_k;

end