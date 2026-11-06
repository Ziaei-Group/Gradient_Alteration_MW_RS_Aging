function validate_file_index(index, file_count)
% Validate an index into the directory listing used for FC input files.
validateattributes(index, {'numeric'}, ...
    {'scalar','integer','positive','<=',file_count});
end
