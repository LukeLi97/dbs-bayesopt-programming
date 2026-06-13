classdef EarlyStopState < handle
    properties
        bestSoFar = -inf
        noImproveCount = 0
        earlyStopTriggered = false
        evalCount = 0
    end
end
