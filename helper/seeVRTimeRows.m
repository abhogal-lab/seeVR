function matrix = seeVRTimeRows(matrix, frames, name)
%SEEVRTIMEROWS Normalize a regressor array to time x column order.
if isempty(matrix)
    matrix = zeros(frames,0);
    return
end
validateattributes(matrix, {'numeric'}, {'2d','real','finite'}, mfilename, name);
if size(matrix,1) ~= frames
    if size(matrix,2) ~= frames
        error('seeVR:RegressorLength', '%s must contain %d frames.', name, frames);
    end
    matrix = matrix.';
end
matrix = double(matrix);
end
