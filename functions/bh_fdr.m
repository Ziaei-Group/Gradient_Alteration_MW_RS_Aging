function adjusted = bh_fdr(p)
% Benjamini-Hochberg adjusted p-values, preserving shape and missing values.
validateattributes(p, {'numeric'}, {'real'});
valid = isfinite(p);
assert(all(p(valid) >= 0 & p(valid) <= 1), 'Finite p-values must be in [0, 1].');
adjusted = nan(size(p));
values = p(valid);
if isempty(values), return; end
[ordered, order] = sort(values(:));
count = numel(ordered);
q = ordered .* count ./ (1:count)';
q = min(flipud(cummin(flipud(q))), 1);
restored = zeros(count,1);
restored(order) = q;
adjusted(valid) = restored;
end
