% Author: Liang Li et al. (see README and associated paper)
% date: 2026/01/19
% bayesopt horn (DISCRETE voltage)
% Part of: github.com/LukeLi97/dbs-bayesopt-programming

clc;
%% ==================== Basic Config ====================
patientID = 'demo_subject';

OutPath = fullfile(strcat('.\SelectTop\corr_outputs_', patientID, '\'));
load(strcat(OutPath, 'Out.mat'));  % expects variable Out, fibers, fidx, tree ...

map = ea_load_nii('.\templates\spacedefinitions\222.nii');

leaddbs_path = './derivatives/leaddbs/';
root_sub = strcat('sub-', patientID);

data = load([leaddbs_path, '\', root_sub, '\reconstruction\', root_sub, '_desc-reconstruction.mat']);
data.fibers = fibers;
data.fidx   = fidx;
data.tree   = tree;
data.map    = map;

side_para = [1, 2];

excelData = readtable('.\SelectTop\all_combinations_92x92_final.xlsx', 'VariableNamingRule', 'preserve');

coords_mm = data.reco.native.coords_mm;

% Discrete voltage grid (you can change step, but keep it discrete)
voltage_array = 0.1:0.1:6;
volt_list = voltage_array(:)';     % 1 x M
M = numel(volt_list);

%% ==================== BayesOpt Config ====================
maxEvals          = 300;     % total evaluations (incl. seeds)
numSeedPoints     = 50;
explorationRatio  = 0.1;
useParallel       = false;
acqf              = 'expected-improvement-plus';

% Local refinement (DISCRETE)
local_pos_halfwidth   = 3;   % pos_window = best_pos +/- 3
local_voltpos_halfwin = 5;   % volt_pos window around best volt_pos (+/-5 indices)

timestamp = datestr(now, 'yyyymmdd_HHMMSS');
outMat = sprintf('bayesopt_results_discrete_%s_%s.mat', patientID, timestamp);

%% ==================== Checks ====================
if ~exist('Out', 'var')
    error('Variable Out not found; ensure Out is loaded and column 3 contains combination indices.');
end
if isempty(volt_list)
    error('volt_list is empty; check voltage_array.');
end

idx_list = unique(table2array(Out(:,3)));   % true combination indices
N = numel(idx_list);

fprintf('N combos = %d\n', N);
fprintf('Voltage grid M = %d (%.2f -> %.2f, step=%.3f)\n', ...
    M, volt_list(1), volt_list(end), volt_list(2)-volt_list(1));

%% ==================== Parallel Pool (optional) ====================
if useParallel
    try
        if isempty(gcp('nocreate'))
            parpool('local');
        end
    catch ME
        warning('Failed to start parallel pool: %s\nContinuing in serial mode.', ME.message);
        useParallel = false;
    end
end

t1 = tic;

%% ==================== Discrete Variable Space ====================
vars = [
    optimizableVariable('idx_pos',  [1, N], 'Type', 'integer')
    optimizableVariable('volt_pos', [1, M], 'Type', 'integer')
];

% Discrete objective wrapper (minimize -val)
objFcn = @(x) bayes_wrapper_idx_voltpos( ...
    x, idx_list, volt_list, excelData, side_para, root_sub, data, coords_mm, leaddbs_path);

%% ==================== Run BayesOpt ====================
resultsBO = bayesopt(objFcn, vars, ...
    'AcquisitionFunctionName', acqf, ...
    'ExplorationRatio', explorationRatio, ...
    'MaxObjectiveEvaluations', maxEvals, ...
    'NumSeedPoints', numSeedPoints, ...
    'IsObjectiveDeterministic', true, ...   % if you observe noise, set false
    'UseParallel', useParallel, ...
    'Verbose', 1);

bestX = resultsBO.XAtMinEstimatedObjective;
best_pos = bestX.idx_pos;
best_idx = idx_list(best_pos);

best_volt_pos = bestX.volt_pos;
best_voltage  = volt_list(best_volt_pos);

best_value_est = -resultsBO.MinEstimatedObjective;

fprintf('\n=== BayesOpt final (estimated) optimum ===\n');
fprintf('best_pos = %d (true idx = %d)\n', best_pos, best_idx);
fprintf('best_volt_pos = %d / %d\n', best_volt_pos, M);
fprintf('best_voltage = %.6f\n', best_voltage);
fprintf('estimated best value = %.6f\n', best_value_est);

%% ==================== Local Refinement (DISCRETE) ====================
pos_window = max(1, best_pos - local_pos_halfwidth) : min(N, best_pos + local_pos_halfwidth);
voltpos_window = max(1, best_volt_pos - local_voltpos_halfwin) : min(M, best_volt_pos + local_voltpos_halfwin);

fprintf('\nLocal refinement (discrete):\n');
fprintf('pos_window = %s\n', mat2str(pos_window));
fprintf('voltpos_window = %s\n', mat2str(voltpos_window));

best_local_val = -inf;
best_local_idx = NaN;
best_local_voltpos = NaN;
best_local_voltage = NaN;

total_local = numel(pos_window) * numel(voltpos_window);
cnt = 0;
tloc = tic;

for p = pos_window
    idx_val = idx_list(p);
    for vp = voltpos_window
        cnt = cnt + 1;
        if mod(cnt, 10) == 0
            fprintf('[local] %d/%d (%.1f%%) elapsed=%.1fs\n', ...
                cnt, total_local, 100*cnt/total_local, toc(tloc));
        end

        v = volt_list(vp);
        val = horn_objective_cached(idx_val, v, excelData, side_para, root_sub, data, coords_mm, leaddbs_path);

        if isnan(val)
            continue;
        end
        if val > best_local_val
            best_local_val = val;
            best_local_idx = idx_val;
            best_local_voltpos = vp;
            best_local_voltage = v;
        end
    end
end

fprintf('\n=== Local refinement (discrete) results ===\n');
fprintf('best_local_idx = %d\n', best_local_idx);
fprintf('best_local_voltpos = %d\n', best_local_voltpos);
fprintf('best_local_voltage = %.6f\n', best_local_voltage);
fprintf('best_local_value = %.6f\n', best_local_val);

%% ==================== Save Results ====================
res_struct = struct();
res_struct.resultsBO = resultsBO;

res_struct.best_pos = best_pos;
res_struct.best_idx = best_idx;
res_struct.best_volt_pos = best_volt_pos;
res_struct.best_voltage = best_voltage;
res_struct.best_value_est = best_value_est;

res_struct.best_local_idx = best_local_idx;
res_struct.best_local_voltpos = best_local_voltpos;
res_struct.best_local_voltage = best_local_voltage;
res_struct.best_local_value = best_local_val;

res_struct.idx_list = idx_list;
res_struct.volt_list = volt_list;
res_struct.pos_window = pos_window;
res_struct.voltpos_window = voltpos_window;

elapsed = toc(t1);
fprintf('bayesopt elapsed: %.5f sec\n', elapsed);
res_struct.elapsed_sec = elapsed;

success = safe_save_struct(outMat, 'res_struct', res_struct);
if ~success
    warning('All save attempts failed. Manually check disk, permissions, or whether the target file is locked.');
end
fprintf('Results saved to %s\n', outMat);

fprintf('\nBayesian optimization (DISCRETE) + local refinement done.\n');

%% ==================== Local Functions ====================

function objective = bayes_wrapper_idx_voltpos(x, idx_list, volt_list, excelData, side_para, root_sub, data, coords_mm, leaddbs_path)
    % Map integer positions -> true (idx, voltage)
    pos  = x.idx_pos;
    vpos = x.volt_pos;

    % Robust clamp (should not happen, but keep safe)
    pos  = max(1, min(numel(idx_list), round(pos)));
    vpos = max(1, min(numel(volt_list), round(vpos)));

    idx = idx_list(pos);
    voltage = volt_list(vpos);

    val = horn_objective_cached(idx, voltage, excelData, side_para, root_sub, data, coords_mm, leaddbs_path);

    if isnan(val)
        objective = 1e6;     % penalty
    else
        objective = -val;    % maximize val => minimize -val
    end
end

function y = horn_objective_cached(idx, voltage, excelData, side_para, root_sub, data, coords_mm, leaddbs_path)
    % Persistent cache (per worker)
    persistent cacheMap
    if isempty(cacheMap)
        cacheMap = containers.Map('KeyType', 'char', 'ValueType', 'any');
    end

    % IMPORTANT: make key stable for discrete grid
    % voltage is from volt_list, so it should be stable; still quantize to avoid float formatting issues
    key = sprintf('%d_%d', idx, round(voltage * 1000));  % 0.001V quantization

    if cacheMap.isKey(key)
        y = cacheMap(key);
        return;
    end

    try
        y = main_horn(idx, excelData, side_para, root_sub, data, coords_mm, leaddbs_path, voltage);
    catch ME
        warning('main_horn error (idx=%d, v=%.6f): %s', idx, voltage, ME.message);
        y = NaN;
    end

    cacheMap(key) = y;
end

function ok = safe_save_struct(targetMatPath, structVarName, structValue)
    ok = false;

    % Prefer -v7.3
    try
        if exist(targetMatPath, 'file')
            try delete(targetMatPath); catch, end
        end
        S.(structVarName) = structValue;
        save(targetMatPath, '-struct', 'S', '-v7.3');
        fprintf('Saved successfully: %s\n', targetMatPath);
        ok = true;
        return;
    catch ME1
        warning('Direct save failed (tried -v7.3): %s', ME1.message);
    end

    % Save to temp then move
    try
        tmpName = ['tmp_save_' char(java.util.UUID.randomUUID()) '.mat'];
        tmpPath = fullfile(tempdir, tmpName);
        S.(structVarName) = structValue;
        save(tmpPath, '-struct', 'S', '-v7.3');

        try
            if exist(targetMatPath, 'file'); delete(targetMatPath); end
        catch
        end

        movefile(tmpPath, targetMatPath, 'f');
        fprintf('Saved to temp dir then moved successfully: %s -> %s\n', tmpPath, targetMatPath);
        ok = true;
        return;
    catch ME2
        warning('Temp-dir save/move failed: %s', ME2.message);
    end

    % Fallback -v7
    try
        tmpName2 = ['tmp_save_fallback_' char(java.util.UUID.randomUUID()) '.mat'];
        tmpPath2 = fullfile(tempdir, tmpName2);
        S.(structVarName) = structValue;
        save(tmpPath2, '-struct', 'S', '-v7');

        try
            if exist(targetMatPath, 'file'); delete(targetMatPath); end
        catch
        end

        movefile(tmpPath2, targetMatPath, 'f');
        fprintf('Fallback save succeeded: %s -> %s\n', tmpPath2, targetMatPath);
        ok = true;
        return;
    catch ME3
        warning('Fallback save also failed: %s', ME3.message);
    end

    ok = false;
end
