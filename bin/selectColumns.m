function weights = selectColumns(param,pastTraj)
    Hu = haenkel(param.udata,param.l,param.nu);
    Hy = haenkel(param.ydata,param.l,param.ny);
    H = [Hu;Hy];
    % Compute Euclidean distance for each column
    numCols = size(H, 2);
    distances = zeros(1, numCols);
    for i = 1:numCols
        distances(i) = norm(H(:, i) - pastTraj);
    end

    % Find indices of the NrCol closest columns
    [~, idx] = sort(distances, 'ascend');

    % Create binary weight vector
    weights = zeros(numCols,1);
    weights(idx(1:param.selectNr)) = 1;
end