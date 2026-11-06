function result = correlation_plot_table(correlations, p_values)
% Reshape six metric columns for downstream plotting, excluding eigenvalues.
% Column order: rs_exp, mv_exp, rs_range, mv_range, rs_std, mv_std.
r = table2array(correlations);
p = table2array(p_values);
assert(isequal(size(r),size(p)) && size(r,2) == 6, ...
    'Expected two equally sized tables with six metric columns.');
count = size(r,1);
output = zeros(6*count,5);
output(:,1) = reshape(r(:,[1 3 5 2 4 6]),[],1);
output(:,2) = reshape(p(:,[1 3 5 2 4 6]),[],1);
output(:,3) = [ones(3*count,1);zeros(3*count,1)];
output(:,4) = repelem([1;2;0;1;2;0],count);
output(:,5) = repmat((1:count)',6,1);
output(output(:,4) == 1,:) = [];
output(:,6) = bh_fdr(output(:,2));
result = array2table(output,'VariableNames', ...
    {'r-value','p-value','group','index','Gradient','p_FDR'});
end
