function idx = rangesearch_fast(tree, Y, radius)
% tree   : struct produced by buildKDTree_fast
% Y      : query points (nY x nDims)
% radius : radius (scalar)
% idx    : cell(nY,1), each cell holds neighbor indices (unsorted)

    % ---- 1. radius check ----
    if ~(isscalar(radius) && isnumeric(radius) && radius >= 0)
        error('Invalid radius');
    end
    
    X2 = tree.X;
    
    % ---- 2. dimension check ----
    [nDims, nX] = size(X2);
    [nDims2, nY] = size(Y);
    if nDims2 ~= nDims
        error('Dimension mismatch');
    end

    % ---- 3. early return for empty data ----
    if nX == 0 || nY == 0
        idx = repmat({zeros(1,0)}, nY, 1);
        return;
    end

    % ---- 4. NaN handling ----
    wasNaNY  = any(isnan(Y), 1)';

    % ---- 5. fixed params (Chebyshev & no sort) ----
    minExp = inf;    % = inf
    doSort = false;          % no sort for speed (post-processing does not depend on order)

    % ---- 6. call mex ----
    idx = internal.statslib.KDTreeSearcher.knnsearchmex( ...
        X2, Y, [], minExp, ...
        tree.cutDim, tree.cutVal, ...
        tree.lowerBounds, tree.upperBounds, ...
        tree.leftChild, tree.rightChild, ...
        tree.leafNode, tree.idx, ...
        tree.nx_nonan, wasNaNY, [], radius, doSort);
end
