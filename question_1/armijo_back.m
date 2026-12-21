function [alpha_k] = armijo_back(x_k, p_k, beta, c1, func)
    
    syms x y

    alpha_k = 1;

    f = matlabFunction(func, 'Vars', [x y]);

    jacob = jacobian(func, [x, y]);
    jacob_1    = matlabFunction(jacob(1),  'Vars', [x y]);
    jacob_2    = matlabFunction(jacob(2),  'Vars', [x y]);
    
    jacobian_matrix = [jacob_1(x_k(1), x_k(2));
                       jacob_2(x_k(1), x_k(2))];
    
    if jacobian_matrix.'*p_k >= 0
        error("armijo_back: p_k is not a descent direction.")
    end

    while f(x_k(1) + alpha_k*p_k(1), x_k(2) + alpha_k*p_k(2)) > f(x_k(1), x_k(2)) + c1*alpha_k*jacobian_matrix'*p_k

        alpha_k = beta*alpha_k;
    end
end
