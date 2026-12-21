function [x_min, r, p] = SR1(ic, ih, n, func) 

    syms x y

    jacob = jacobian(func, [x, y]);

    jacob_1    = matlabFunction(jacob(1),  'Vars', [x y]);
    jacob_2    = matlabFunction(jacob(2),  'Vars', [x y]);

    x_k = ic(:);
    h_k = ih;
    r = nan(n+1, 1);

    jacobian_matrix = [jacob_1(x_k(1), x_k(2));
                       jacob_2(x_k(1), x_k(2))];

    if norm(jacobian_matrix) == 0
        error("Gradient of the initial condition can not be equal to zero.")
    end

    if norm(ih - ih.') > 0
        error("Initial Hessian, H0, must be symmetric.")
    end
      
    for i = 1:n

        j_k = [jacob_1(x_k(1), x_k(2));
               jacob_2(x_k(1), x_k(2))];

        r(i) = norm(j_k);

        if r(i) < 1e-10
            break
        end

        s_k = linsolve(h_k, -j_k);

        j_k_1 = [jacob_1((x_k(1) + s_k(1)), (x_k(2) + s_k(2)));
                           jacob_2( (x_k(1) + s_k(1)), (x_k(2) + s_k(2)) )];
        y_k = j_k_1 - j_k;
        
        x_k = s_k + x_k;

        v_k = y_k - h_k*s_k;
        if abs(v_k.'*s_k) >= 1e-8*norm(s_k)*norm(v_k)
            h_k = h_k + (v_k*v_k.')/(v_k.'*s_k);
        end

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