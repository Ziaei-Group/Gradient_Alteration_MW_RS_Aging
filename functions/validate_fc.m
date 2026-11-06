function validate_fc(fc, roi_count)
% Validate an untransformed correlation matrix before applying Fisher z.
validateattributes(fc, {'numeric'}, ...
    {'real','finite','size',[roi_count roi_count]});
assert(all(abs(fc(:)) <= 1), 'FC values must be correlations in [-1, 1].');
assert(max(abs(fc(:) - reshape(fc.',[],1))) < 1e-6, ...
    'FC must be symmetric within numerical tolerance.');
end
