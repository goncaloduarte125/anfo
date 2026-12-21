n_iter = 20;        % iterations per run
gamma = 0.1;
beta = 0.5;
c1 = 0.3;

syms x y
f = 100*(y - x^2)^2 + (6.4*(y - 0.5)^2 - x - 0.6)^2;

% ---- grid of starting points ----
g1 = linspace(-2,2, 5);
g2 = linspace(-2,2, 5);
[G1, G2] = meshgrid(g1, g2);
P0   = [G1(:), G2(:)];        % list of starting points, npts x 2
npts = size(P0, 1);

% ---- output list: converged point for each starting point ----
XC = nan(npts, 2);            % stays NaN whenever the method yields no result

ws = warning('off', 'MATLAB:singularMatrix');
warning('off', 'MATLAB:nearlySingularMatrix');

for k = 1:npts
    try
        xc = pure_newton_inexact(P0(k,:), n_iter, gamma, beta, c1, f);
        if all(isfinite(xc))
            XC(k,:) = xc(:).';
        end
    catch
        % hypotheses of pure newton fail at this starting point: leave NaN
    end
end

warning(ws);

% ---- results table ----
results = table(P0(:,1), P0(:,2), XC(:,1), XC(:,2), ...
    'VariableNames', {'x1_0','x2_0','x1_conv','x2_conv'})