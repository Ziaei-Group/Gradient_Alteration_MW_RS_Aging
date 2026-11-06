function value = mean_top_fraction_lower_tri(matrix, fraction)
% Mean of the largest fraction of strictly lower-triangular entries.
% The analysis uses 0.20 to preserve the original implementation.
validateattributes(matrix, {'numeric'}, {'2d','square','real','finite'});
validateattributes(fraction, {'numeric'}, {'scalar','>',0,'<=',1});
entries = matrix(tril(true(size(matrix)), -1));
assert(~isempty(entries), 'The matrix must contain at least two rows.');
entries = sort(entries, 'descend');
count = max(1, round(fraction * numel(entries)));
value = mean(entries(1:count));
end
