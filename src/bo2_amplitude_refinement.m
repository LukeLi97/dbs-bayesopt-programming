% Author: Liang Li et al. (see README and associated paper)
% date: 2026/01/21
% bayesopt horn (DISCRETE idx + DISCRETE voltage)
% Part of: github.com/LukeLi97/dbs-bayesopt-programming

clc;
close all;
clear all;
%% ===================== Parameter initialization =====================
patientID = 'demo_subject';
OutPath   = fullfile(strcat('.\SelectTop\corr_outputs_', patientID, '\'));
load(strcat(OutPath, 'Out.mat'));   % expects Out + maybe other vars

% Load top-20 data
load('Top20_sub-demo_20260120_193151.mat');

excelData = top_struct.top20Params;
excelData = excelData(:,3:end);  % drop the first two columns (CombinationIdx, BestCorrelation, etc.)

%% ===================== Load fibers / fidx / tree (if missing) =====================
if ~exist('fibers', 'var')
    load('fibers.mat', 'fibers');
end
if ~exist('fidx', 'var')
    load('fidx.mat', 'fidx');
end
if ~exist('tree', 'var')
    load('tree.mat', 'tree');
end

%% ===================== Load map & patient data =====================
map = ea_load_nii('.\templates\spacedefinitions\222.nii');

% Load the reference model nii
nii_model = 'dMRI_Rmap_leoo_0.nii';
nii_model = spm_vol(nii_model);
nii_model = spm_read_vols(nii_model);

leaddbs_path = './derivatives/leaddbs/';
root_sub     = strcat('sub-', patientID);

data = load([leaddbs_path, '\', root_sub, '\reconstruction\', root_sub, '_desc-reconstruction.mat']);
data.fibers   = fibers;
data.fidx     = fidx;
data.tree     = tree;
data.map      = map;
data.nii_model = nii_model;

side_para = [1, 2];
coords_mm = data.reco.native.coords_mm;

% Voltage parameters (20 combinations x 60 voltages = 1200 pairs)
voltage_array = 0.1:0.1:6;   % 0.1, 0.2, ..., 6.0

% Total evaluation budget (adjust as needed, e.g. 200)
totalBudget = 300;

% Timing
t1 = tic;

%% ===================== Run BayesOpt (single-stage 2D) =====================
[bestIdx, bestVoltage, bestScore, resultsBayes, historyTable, initObj] = bayes_search_hybrid_2D( ...
    excelData, voltage_array, side_para, root_sub, data, coords_mm, leaddbs_path, ...
    totalBudget, true);

fprintf('\n=== FINAL BEST ===\n');
fprintf('bestIdx = %d, bestVoltage = %.2f V, bestScore(corr) = %.6f\n', bestIdx, bestVoltage, bestScore);
fprintf('Total elapsed: %.2f sec\n', toc(t1));

%% Plot the Bayesian optimization iteration curve
initObj = sort(initObj,'descend');
obsTrace = resultsBayes.ObjectiveMinimumTrace;
obsTrace = obsTrace(~isnan(obsTrace));

obsTraceFull = vertcat(initObj,obsTrace);
n     = numel(obsTraceFull);
steps = (1:n)';

figure('Name','Pseudo Iteration Curve from historyTable','NumberTitle','off');
plot(steps, obsTraceFull, '-b', 'LineWidth', 3);

xlabel('Iteration',  'FontSize', 18);
ylabel('Correlation','FontSize', 18);
title('Bayesian Optimization Minimum Objective Value', ...
      'FontSize', 20);
grid on;

% Axis tick font
set(gca, 'FontSize', 16, 'LineWidth', 1.5);

save('resultsBayes.mat','resultsBayes','-v7.3');
save('obsTraceFull.mat','obsTraceFull');
%% =====================================================================
%% ===================== Main optimization function: single-stage 2D BayesOpt ================
%% =====================================================================
function [bestIdx, bestVoltage, bestScore, resultsBayes, historyTable,initObj] = bayes_search_hybrid_2D( ...
    excelData, voltage_array, side_para, root_sub, data, coords_mm, root_path, ...
    totalBudget, verbose)
% bayes_search_hybrid_2D (single-stage version)
% Discrete 2D optimization: (idx in 1..Nidx) x (vIdx in 1..Nv)
% Logic:
%   1) Use ~40% of the budget for LHS random evaluation (initial sample)
%   2) Run a single bayesopt within the remaining budget
%   3) Use bayesopt built-in PlotFcn to draw:
%      - plotMinObjective      (minimum objective value curve)
%      - plotObjectiveModel    (2D parameter response surface)
%
% Outputs:
%   bestIdx, bestVoltage, bestScore(corr),
%   resultsBayes (bayesopt result object),
%   historyTable (best corr aggregated by (idx,vIdx)),

    if nargin < 10 || isempty(verbose),     verbose = true; end
    if nargin < 9  || isempty(totalBudget), totalBudget = 200; end

    Nidx = size(excelData, 1);
    Nv   = numel(voltage_array);

    if Nidx < 1, error('excelData is empty.'); end
    if Nv   < 1, error('voltage_array is empty.'); end

    % ====== Budget clipping ======
    totalPairs  = Nidx * Nv;
    totalBudget = min(totalBudget, totalPairs);
    totalBudget = max(totalBudget, 5);  % evaluate at least a few times

    % Initial random-evaluation fraction (small random phase within the single stage)
    initRatio   = 0.3;
    initBudget  = min(max(30, round(initRatio * totalBudget)), totalBudget - 1);
    bayesBudget = totalBudget - initBudget;

    if verbose
        fprintf('\n===== SINGLE-STAGE 2D BAYES OPT =====\n');
        fprintf('Space: Nidx=%d, Nv=%d, totalPairs=%d\n', Nidx, Nv, totalPairs);
        fprintf('Budget: initRandom=%d, bayes=%d, total=%d\n', initBudget, bayesBudget, totalBudget);
    end

    % ====== Cache: pair -> objective(-corr) ======
    cacheMap = containers.Map('KeyType','char','ValueType','double');

    % ====== History sequence (per evaluation, used for historySeq) ======
    hist_idx  = [];
    hist_vIdx = [];
    hist_corr = [];   % raw corr_raw (may be NaN)
    hist_obj  = [];   % objective = -corr (NaN handled -> penalty value)

    %% =========================
    %% Single-stage Step 1: initial LHS sampling
    %% =========================
    if verbose
        fprintf('\n[Single-Stage] Initial LHS sampling: %d pairs\n', initBudget);
    end

    Nidx       = size(excelData,1);   % e.g. 20
    Nv         = numel(voltage_array);

    % 1) First ensure each idx appears at least once
    baseN   = min(Nidx, initBudget);     % cover at least this many idx
    idxBase = (1:baseN)';                % 1,2,...,baseN
    vBase   = randi([1 Nv], baseN, 1);   % one random voltage per idx

    initPairs = [idxBase, vBase];

    % 2) If initBudget > Nidx, add extra (idx, vIdx) for exploration
    rest = initBudget - baseN;
    if rest > 0
        lhs  = lhsdesign(rest, 2);
        idx2 = floor(lhs(:,1) * Nidx) + 1;
        v2   = floor(lhs(:,2) * Nv)   + 1;
        idx2 = min(Nidx, max(1, idx2));
        v2   = min(Nv,   max(1, v2));

        extraPairs = [idx2, v2];
        initPairs  = [initPairs; extraPairs];
    end

    % 3) Finally deduplicate rows to avoid fully repeated (idx,vIdx)
    initPairs = unique(initPairs, 'rows', 'stable');

    % 4) If needed (e.g. after dedup count < initBudget), top up as required
    while size(initPairs,1) < initBudget
        need = initBudget - size(initPairs,1);
        lhs2 = lhsdesign(need, 2);
        idx2 = floor(lhs2(:,1) * Nidx) + 1;
        v2   = floor(lhs2(:,2) * Nv)   + 1;
        idx2 = min(Nidx, max(1, idx2));
        v2   = min(Nv,   max(1, v2));

        extraPairs = [idx2, v2];
        initPairs  = unique([initPairs; extraPairs], 'rows', 'stable');
    end

    initPairs = initPairs(1:initBudget,:);

    % Evaluate this batch of initial points
    runPairs(initPairs);

    % Export initial points from cache for bayesopt
    [initPairs2, initObj] = exportCacheToInitial(cacheMap);

    if isempty(initObj)
        error('Initial LHS sampling produced no valid evaluations (all corr NaN); cannot continue.');
    end

    % Actual number of initial points (some may be dropped due to NaN)
    initN = size(initPairs2,1);
    bayesBudget = max(bayesBudget, 1);
    maxObjEvalsTotal = initN + bayesBudget;

    %% =========================
    %% Single-stage Step 2: a single bayesopt optimization
    %% =========================
    if verbose
        fprintf('[Single-Stage] BayesOpt: initial=%d, new=%d, total=%d\n', initN, bayesBudget, maxObjEvalsTotal);
    end

    optVars = [
        optimizableVariable('idx',  [1, Nidx], 'Type', 'integer')
        optimizableVariable('vIdx', [1, Nv],   'Type', 'integer')
    ];

    objectiveFcn = @(x) cachedObjective2D(x.idx, x.vIdx);

    initialX = table(initPairs2(:,1), initPairs2(:,2), 'VariableNames', {'idx','vIdx'});

    % Early-stop setup (counted by newly added evaluations)
    enableAfterFrac = 0.6;
    patience       = round(0.8 * bayesBudget);  % ~60
    minImprovement = 2e-4;
    [outputFcn, getEarlyStopTriggered] = makeEarlyStopFcn2D(patience, minImprovement, initN, bayesBudget, enableAfterFrac);

    % Use BayesOpt built-in PlotFcn: minimum objective curve + parameter model
    resultsBayes = bayesopt(objectiveFcn, optVars, ...
        'MaxObjectiveEvaluations', maxObjEvalsTotal, ...
        'IsObjectiveDeterministic', true, ...
        'AcquisitionFunctionName', 'expected-improvement-plus', ...
        'ExplorationRatio', 0.7, ...            % favor exploration
        'NumSeedPoints', 1, ...
        'InitialX', initialX, ...
        'InitialObjective', initObj, ...
        'UseParallel', false, ...
        'Verbose', double(verbose), ...
        'PlotFcn', {@plotObjectiveModel, @plotMinObjective}, ...
        'OutputFcn', outputFcn);

    if verbose
        if getEarlyStopTriggered()
            fprintf('[Single-Stage] EarlyStopping triggered.\n');
        else
            fprintf('[Single-Stage] EarlyStopping not triggered.\n');
        end
    end

    % Write the bayes-phase trace back to the cache (just in case)
    idxTrace  = resultsBayes.XTrace.idx(:);
    vIdxTrace = resultsBayes.XTrace.vIdx(:);
    objTrace  = resultsBayes.ObjectiveTrace(:);
    for n = 1:numel(idxTrace)
        cacheMap(makeKey2D(idxTrace(n), vIdxTrace(n))) = objTrace(n);
    end

    % Current best (overall best)
    bestIdx     = resultsBayes.XAtMinObjective.idx;
    bestVIdx    = resultsBayes.XAtMinObjective.vIdx;
    bestVoltage = voltage_array(bestVIdx);
    bestScore   = -resultsBayes.MinObjective;

    if verbose
        fprintf('[Single-Stage] BEST: idx=%d, v=%.2f, corr=%.6f\n', bestIdx, bestVoltage, bestScore);
    end

    %% =========================
    %% Output historyTable (take max corr for duplicate pairs)
    %% =========================
    historyTable = buildHistoryTableUnique(hist_idx, hist_vIdx, hist_corr, voltage_array);

    if verbose
        fprintf('\n===== DONE (Single-Stage) =====\n');
        fprintf('BEST: idx=%d, voltage=%.2f, corr=%.6f\n', bestIdx, bestVoltage, bestScore);
        fprintf('Evaluated unique pairs: %d\n', height(historyTable));
    end

    %% ========= Internal nested functions =========

    function y = cachedObjective2D(idx, vIdx)
        % 1) Check cache
        k = makeKey2D(idx, vIdx);
        if isKey(cacheMap, k)
            y = cacheMap(k);
            return;
        end

        % 2) Compute corr_raw
        v = voltage_array(vIdx);
        try
            corr_raw = main_horn(idx, excelData, side_para, root_sub, ...
                                 data, coords_mm, root_path, v);
        catch
            corr_raw = NaN;
        end

        % 3) Handle NaN/Inf: penalize failed points with a very poor corr
        % corr = corr_raw;
        % if ~isfinite(corr)
        %     corr = -1;  % could also use -0.99
        % end

        % 4) objective = -corr
        y = -corr_raw;

        % 5) Write cache (finite values only)
        if isfinite(y)
            cacheMap(k) = y;
        end

        % 6) Append to history (keep raw corr_raw and the y used for optimization)
        appendHistory(idx, vIdx, corr_raw, y);
    end

    function k = makeKey2D(idx, vIdx)
        k = sprintf('%d_%d', idx, vIdx);
    end

    function T = buildHistoryTableUnique(idxList, vIdxList, corrList, voltage_array)
        % Keep max corr for duplicate (idx,vIdx) and ensure consistent output column lengths

        % Normalize to column vectors
        idxList  = idxList(:);
        vIdxList = vIdxList(:);
        corrList = corrList(:);

        % Keep only records with finite corr
        ok = isfinite(corrList);
        idxList  = idxList(ok);
        vIdxList = vIdxList(ok);
        corrList = corrList(ok);

        % If no valid records, return an empty table (consistent structure)
        if isempty(corrList)
            T = table([],[],[],[], 'VariableNames', ...
                {'CombinationIdx','VIdx','Voltage','Correlation'});
            return;
        end

        % Ensure vIdx is within the valid range
        NvLocal = numel(voltage_array);
        vIdxList = round(vIdxList);
        vIdxList(vIdxList < 1)    = 1;
        vIdxList(vIdxList > NvLocal) = NvLocal;

        % Group (idx, vIdx) using findgroups
        [G, idxVals, vIdxVals] = findgroups(idxList, vIdxList);

        % Compute max corr per group (one-to-one with groups)
        maxCorr = splitapply(@max, corrList, G);

        % Map voltage values (ensure column vector)
        Voltage = voltage_array(vIdxVals(:));
        Voltage = Voltage(:);
        idxVals = idxVals(:);
        vIdxVals = vIdxVals(:);
        maxCorr  = maxCorr(:);

        % Build table
        T = table(idxVals, vIdxVals, Voltage, maxCorr, ...
            'VariableNames', {'CombinationIdx','VIdx','Voltage','Correlation'});

        % Sort by correlation descending
        T = sortrows(T, 'Correlation', 'descend');
    end

    function runPairs(pairs)
        for m = 1:size(pairs,1)
            idx  = pairs(m,1);
            vIdx = pairs(m,2);
            v    = voltage_array(vIdx);
            if verbose
                fprintf('  eval %d/%d: idx=%d v=%.2f\n', m, size(pairs,1), idx, v);
            end
            cachedObjective2D(idx, vIdx);
        end
    end

    function [pairs, obj] = exportCacheToInitial(cacheMap)
        ks = keys(cacheMap);
        n  = numel(ks);
        pairs = zeros(n,2);
        obj   = zeros(n,1);
        for i = 1:n
            s = ks{i};
            parts = sscanf(s, '%d_%d');
            pairs(i,1) = parts(1);
            pairs(i,2) = parts(2);
            obj(i)     = cacheMap(s);
        end
        % Keep only finite values
        ok = isfinite(obj);
        pairs = pairs(ok,:);
        obj   = obj(ok);
    end

    function appendHistory(idx, vIdx, corr_raw, objVal)
        % Flatten to columns then append
        idx      = idx(:);
        vIdx     = vIdx(:);
        corr_raw = corr_raw(:);
        objVal   = objVal(:);

        hist_idx  = [hist_idx;  idx];
        hist_vIdx = [hist_vIdx; vIdx];
        hist_corr = [hist_corr; corr_raw];
        hist_obj  = [hist_obj;  objVal];
    end

    function [fcn, getEarlyStopTriggered] = makeEarlyStopFcn2D(patience, minDelta, initN, newBudget, enableAfterFrac)
        % Early stopping counted by number of newly added evaluations

        if nargin < 5 || isempty(enableAfterFrac)
            enableAfterFrac = 0.4;
        end

        bestSoFar = -inf;        % largest corr so far
        noImproveCount = 0;      % consecutive non-significant-improvement count
        earlyStopTriggered = false;

        lastTraceLen = initN;    % number of XTrace rows seen last time (including initial points)
        evalNewCount = 0;        % new-evaluation count (excluding initial)

        fcn = @logic;
        getEarlyStopTriggered = @() earlyStopTriggered;

        function [stop, options, optchanged] = logic(results, state)
            stop = false; options = []; optchanged = false;

            % Only check in the 'iteration' state
            if ~strcmp(state, 'iteration')
                return;
            end

            % XTrace gains a row for each new evaluation point
            traceLen = height(results.XTrace);
            if traceLen <= lastTraceLen
                return;
            end

            % How many evaluations were added in this iteration
            deltaN = traceLen - lastTraceLen;
            lastTraceLen = traceLen;

            evalNewCount = evalNewCount + deltaN;

            % Current best corr: -MinObjective (since y = -corr)
            currentBest = -results.MinObjective;

            % Early stop disabled during the first enableAfterFrac * newBudget new evaluations
            if evalNewCount < round(enableAfterFrac * newBudget)
                fprintf('-> Bayes %d/%d bestCorr=%.6f (early-stop disabled)\n', ...
                        evalNewCount, newBudget, currentBest);
                return;
            end

            fprintf('-> Bayes %d/%d bestCorr=%.6f\n', ...
                    evalNewCount, newBudget, currentBest);

            % Decide whether there is a "significant improvement"
            if currentBest - bestSoFar > minDelta
                bestSoFar = currentBest;
                noImproveCount = 0;
            else
                noImproveCount = noImproveCount + 1;
            end

            % Condition 1: consecutive non-improvement exceeds patience
            if noImproveCount >= patience
                earlyStopTriggered = true;
                stop = true;
                fprintf('EarlyStopping: noImproveCount=%d (minDelta=%.3g)\n', ...
                        patience, minDelta);
                return;
            end

            % Condition 2: reached the new-evaluation budget (extra safeguard)
            if evalNewCount >= newBudget
                stop = true;
                fprintf('-> Reached bayes newBudget=%d.\n', newBudget);
                return;
            end
        end
    end

end
