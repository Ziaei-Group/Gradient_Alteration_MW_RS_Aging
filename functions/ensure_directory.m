function ensure_directory(folder)
% Create an output directory if it does not exist.
if ~isfolder(folder)
    mkdir(folder);
end
end
