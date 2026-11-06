function result = gradient_histogram_table(gm_rs, gm_mv, behavior, network_index)
% Mean ROI gradients for younger (<30) and older (>60) participants.
groups = {find(behavior.Age < 30), find(behavior.Age > 60)};
assert(all(cellfun(@numel, groups) > 0), ...
    'Histogram comparisons require both younger and older participants.');
roi_count = numel(network_index);
rest = zeros(2*roi_count,3);
movie = rest;
for group = 1:2
    rows = (group-1)*roi_count + (1:roi_count);
    group_rs = zeros(roi_count,3);
    group_mv = group_rs;
    for subject = groups{group}(:)'
        group_rs = group_rs + gm_rs.aligned{subject}(:,1:3);
        group_mv = group_mv + gm_mv.aligned{subject}(:,1:3);
    end
    rest(rows,:) = group_rs / numel(groups{group});
    movie(rows,:) = group_mv / numel(groups{group});
end
result = array2table([rest movie], 'VariableNames', ...
    {'g1_rs','g2_rs','g3_rs','g1_mv','g2_mv','g3_mv'});
result.group = [ones(roi_count,1); 2*ones(roi_count,1)];
result.network = [network_index(:); network_index(:)];
end
