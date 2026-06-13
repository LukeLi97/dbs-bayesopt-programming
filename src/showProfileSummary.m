function showProfileSummary(p, varargin)
% showProfileSummary(p, 'TopN', 30, 'SortBy', 'TotalTime', 'SaveCSV', false, 'OutCSV', 'profile_summary.csv')
% Visualize profile('info') structure p.
% Options:
%   'TopN'   - number of top functions to show (default 30)
%   'SortBy' - 'TotalTime' | 'SelfTime' | 'AvgTime' (default 'TotalTime')
%   'SaveCSV' - logical, save table to CSV (default false)
%   'OutCSV' - filename for CSV (default 'profile_summary.csv')

opts = struct('TopN',30,'SortBy','TotalTime','SaveCSV',false,'OutCSV','profile_summary.csv');
opts = parseOptions(opts, varargin{:});

% Defensive: ensure p has FunctionTable
if ~isstruct(p) || ~isfield(p,'FunctionTable') || isempty(p.FunctionTable)
    error('Input p does not contain FunctionTable. Did you call p = profile(''info'')?');
end

FT = p.FunctionTable;
nFunc = numel(FT);

% Build arrays robustly
names = cell(nFunc,1);
total = zeros(nFunc,1);
selft = zeros(nFunc,1);
ncalls = zeros(nFunc,1);

for k = 1:nFunc
    names{k} = safeGetField(FT, k, 'FunctionName', sprintf('func_%d',k));
    total(k) = safeGetFieldNumeric(FT, k, 'TotalTime', 0);
    selft(k) = safeGetFieldNumeric(FT, k, 'SelfTime', 0);
    ncalls(k) = safeGetFieldNumeric(FT, k, 'NumCalls', 0);
end

avg = zeros(nFunc,1);
nonzero = ncalls>0;
avg(nonzero) = total(nonzero) ./ ncalls(nonzero);

T = table(names, total, selft, ncalls, avg, 'VariableNames', ...
    {'Function','TotalTime','SelfTime','NumCalls','AvgTime'});

% Choose sorting
switch lower(opts.SortBy)
    case 'totaltime'
        [~, idx] = sort(T.TotalTime, 'descend');
    case 'selftime'
        [~, idx] = sort(T.SelfTime, 'descend');
    case 'avgtime'
        [~, idx] = sort(T.AvgTime, 'descend');
    otherwise
        [~, idx] = sort(T.TotalTime, 'descend');
end

T = T(idx, :);

% Keep top N
topN = min(opts.TopN, height(T));
Ttop = T(1:topN, :);

% Print top table
fprintf('Top %d functions by %s:\n', topN, opts.SortBy);
disp(Ttop);

% Optionally save CSV
if opts.SaveCSV
    try
        writetable(T, opts.OutCSV);
        fprintf('Saved full table to %s\n', opts.OutCSV);
    catch
        warning('Failed to write CSV to %s', opts.OutCSV);
    end
end

% -------------------- Improved Plotting with Axis and Title Labels --------------------
% Prepare labels: extract and shorten
rawNames = Ttop.Function;
if isstring(rawNames), rawNames = cellstr(rawNames); end

% Keep only last segment after '>' if present, otherwise whole name
shortNames = cellfun(@(s) regexprep(s, '.*>', ''), rawNames, 'UniformOutput', false);

% Further truncate long names with ellipsis
Nchar = 48; % max chars to display per label (adjustable)
for ii = 1:numel(shortNames)
    s = shortNames{ii};
    if numel(s) > Nchar
        shortNames{ii} = [s(1:Nchar-3) '...'];
    end
end

% Plot data (flip so top item appears at top)
vals = flipud(Ttop.TotalTime);
labels = flipud(shortNames);

fig = figure('Name','Profile Summary','NumberTitle','off','Color',[1 1 1]);
% Adjustable figure size for readability
fig.Position = [100 100 1200 800];

ax = axes('Parent',fig);
barh(ax, vals, 'FaceColor',[0 0.4470 0.7410]);
ax.YTick = 1:numel(labels);
ax.YTickLabel = labels;
% Important: disable TeX interpreter so underscores/backslashes are shown literally
ax.TickLabelInterpreter = 'none';

% Put top at top visually
set(ax, 'YDir', 'reverse');

% X and Y axis labels (explicit, bold) and title
xlabel(ax, 'Execution time (seconds)', 'FontSize', 12, 'FontWeight', 'bold');
ylabel(ax, 'Function (short name)', 'FontSize', 12, 'FontWeight', 'bold');

mainTitle = sprintf('MATLAB Profiler: Top %d functions by %s', topN, opts.SortBy);
title(ax, mainTitle, 'FontSize', 14, 'FontWeight', 'bold');

% Subtitle with additional info (note about TotalTime)
subtitleStr = sprintf('%d functions shown. Note: TotalTime includes time spent in child function calls.', topN);
% Add subtitle as a textbox under title (position tweak if needed)
annotation(fig,'textbox',[0.13 0.92 0.7 0.04],'String',subtitleStr,'EdgeColor','none','HorizontalAlignment','left','FontSize',10,'Interpreter','none');

grid(ax,'on');

% Adjust left margin to avoid label clipping
drawnow; % ensure positions updated
outerpos = ax.OuterPosition;
ax.Position = [outerpos(1)+0.12 outerpos(2) outerpos(3)-0.12 outerpos(4)];

% Add numeric labels on bars, aligned to bar ends
xlimMax = max(vals);
if xlimMax == 0
    xlimMax = 1;
end
xlim(ax, [0 xlimMax*1.08]);  % little padding on right

for ii = 1:numel(vals)
    y = ii;
    x = vals(ii);
    txt = sprintf('%.3f s', vals(ii));
    % If bar is wide enough, place text inside bar with white color; otherwise outside
    if x > xlimMax*0.12
        text(ax, x - xlimMax*0.02, y, txt, 'HorizontalAlignment','right', ...
            'VerticalAlignment','middle', 'Color','w', 'FontWeight','bold', 'Interpreter','none');
    else
        text(ax, x + xlimMax*0.01, y, txt, 'HorizontalAlignment','left', ...
            'VerticalAlignment','middle', 'Color','k', 'Interpreter','none');
    end
end

ax.FontSize = 10;
ax.YTickLabelRotation = 0;

% Provide info for inspecting lines
fprintf('To view per-line elapsed for a function, call inspectFunctionLines(p, functionNameOrIndex)\n');

end

%% helper utilities
function v = safeGetFieldNumeric(FT, k, fname, default)
    v = default;
    if isfield(FT, fname)
        try
            val = FT(k).(fname);
            if isnumeric(val)
                v = double(val);
            end
        catch
            v = default;
        end
    end
end

function s = safeGetField(FT, k, fname, default)
    s = default;
    if isfield(FT, fname)
        try
            val = FT(k).(fname);
            if ischar(val) || isstring(val)
                s = char(val);
            elseif iscell(val) && ~isempty(val)
                s = char(val{1});
            else
                s = default;
            end
        catch
            s = default;
        end
    end
end

function opts = parseOptions(defaults, varargin)
    opts = defaults;
    if isempty(varargin), return; end
    for i = 1:2:numel(varargin)
        if i+1>numel(varargin), break; end
        key = varargin{i}; val = varargin{i+1};
        if isfield(opts, key)
            opts.(key) = val;
        end
    end
end
