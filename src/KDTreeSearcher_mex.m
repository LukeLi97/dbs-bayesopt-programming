function obj = KDTreeSearcher_mex(X, dist, bSize)
    % Call MEX to build the KD-tree structure (C++ implementation, returns a struct)
    treeStruct = kdtree_builder(X, bSize);

    % Extract fields from the struct
    idxCell    = {treeStruct.indices}';
    cutDim     = [treeStruct.cutDim]';
    cutVal     = [treeStruct.cutVal]';
    leftChild  = [treeStruct.leftChild]';
    rightChild = [treeStruct.rightChild]';
    leafNode   = [treeStruct.isLeaf]';

    [nx, nDims] = size(X);
    wasnan = any(isnan(X),2)';
    hasNaNs = any(wasnan);
    notnan = 1:nx;
    if hasNaNs
        notnan = find(~wasnan);
        wasnanIdx = find(wasnan);
        nx = numel(notnan);
    else
        wasnanIdx = [];
    end

    numNodes = numel(cutDim);
    lowerBounds = -Inf(numNodes, nDims);
    upperBounds = Inf(numNodes, nDims);

    % Convert 0-based index to MATLAB 1-based (C++ side already +1, can be skipped)
    % leftChild = leftChild;
    % rightChild = rightChild;
    % cutDim = cutDim;

    % Update lower/upper bounds
    for i = 1:numNodes
        if ~leafNode(i)
            d = cutDim(i);
            v = cutVal(i);
            l = leftChild(i);
            r = rightChild(i);
            upperBounds(l,:) = upperBounds(i,:);
            upperBounds(l,d) = v;
            lowerBounds(r,:) = lowerBounds(i,:);
            lowerBounds(r,d) = v;
        end
    end

    % Build the returned struct
    obj = struct();
    obj.X = X';
    obj.Distance = dist;
    obj.BucketSize = bSize;
    obj.cutDim = cutDim;
    obj.cutVal = cutVal;
    obj.leftChild = leftChild;
    obj.rightChild = rightChild;
    obj.idx = idxCell;
    obj.leafNode = logical(leafNode);
    obj.lowerBounds = lowerBounds';
    obj.upperBounds = upperBounds';
    obj.nx_nonan = nx;
    obj.wasnanIdx = wasnanIdx;
    obj.numNodes = numNodes;
end





