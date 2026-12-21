function [x_min] = SR1_inexact(ic, ih, n, beta, c1, func)

    syms x y

    jacob = jacobian(func, [x, y]);

    jacob_1 = matlabFunction(jacob(1), 'Vars', [x y]);
    jacob_2 = matlabFunction(jacob(2), 'Vars', [x y]);

    x_k = ic(:);
    h_k = ih;

    jacobian_matrix = [jacob_1(x_k(1), x_k(2));
                       jacob_2(x_k(1), x_k(2))];

    if norm(jacobian_matrix) == 0
        error("Gradient of the initial condition can not be equal to zero.")
    end

    if norm(ih - ih.') > 0
        error("Initial matrix H0 must be symmetric.")
    end

    for i = 1:n

        j_k = [jacob_1(x_k(1), x_k(2));
               jacob_2(x_k(1), x_k(2))];

        if norm(j_k) < 1e-10
            break
        end

        p_k = linsolve(h_k, -j_k);

        alpha_k = armijo_back(x_k, p_k, beta, c1, func);

        s_k = alpha_k*p_k;

        j_k_1 = [jacob_1(x_k(1) + s_k(1), x_k(2) + s_k(2));
                 jacob_2(x_k(1) + s_k(1), x_k(2) + s_k(2))];

        y_k = j_k_1 - j_k;

        x_k = x_k + s_k;

        v_k = y_k - h_k*s_k;
        if abs(v_k.'*s_k) >= 1e-8*norm(s_k)*norm(v_k)
            h_k = h_k + (v_k*v_k.')/(v_k.'*s_k);
        end

    end

    x_min = x_k;

end