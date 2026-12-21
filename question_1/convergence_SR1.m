n_iter = 7;

syms x y
f = 100*(y - x^2)^2 + (6.4*(y - 0.5)^2 - x - 0.6)^2;

g1 = linspace(-1, 1.5, 5);
g2 = linspace(-1, 1.5, 5);
[G1, G2] = meshgrid(g1, g2);
P0   = [G1(:), G2(:)];
npts = size(P0, 1);
ih   = [1, 0; 0, 1];

PK = nan(npts, n_iter-1);     % only p2 ... p_n are computable

ws = warning('off', 'MATLAB:singularMatrix');
warning('off', 'MATLAB:nearlySingularMatrix');

for k = 1:npts
    try
        [~, ~, p] = SR1(P0(k,:), ih, n_iter, f);
        PK(k,:) = p(2:n_iter).';
    catch
        % the method broke down at this starting point: leave NaN
    end
end

warning(ws);

pnames  = arrayfun(@(i) sprintf('p%d', i), 2:n_iter, 'UniformOutput', false);
results = [array2table(P0, 'VariableNames', {'x1_0','x2_0'}), ...
           array2table(PK, 'VariableNames', pnames)]