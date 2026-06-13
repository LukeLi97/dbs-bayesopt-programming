% function correlation_coefficient = main_horn(j,excelData,side_para,root_sub,data,coords_mm,patientData_path)
% function correlation_coefficient = main_horn(j,excelData,side_para,root_sub,data,coords_mm,m_valtage,patientData_path,thresh)
function correlation_coefficient = main_horn(varargin)

% disp(['Voltage input: ', num2str(m_valtage)]);
if nargin==6
    j=varargin{1};
    excelData=varargin{2};
    side_para=varargin{3};
    root_sub=varargin{4};
    data=varargin{5};
    patientData_path=varargin{6};
elseif nargin==7
    j=varargin{1};
    excelData=varargin{2};
    side_para=varargin{3};
    root_sub=varargin{4};
    data=varargin{5};
    coords_mm=varargin{6};
    patientData_path=varargin{7};
elseif nargin==8
    % coords=varargin{1}; % Not used anymore, will reload coords using ea_load_reconstruction
    j=varargin{1};
    excelData=varargin{2};
    side_para=varargin{3};
    root_sub=varargin{4};
    data=varargin{5};
    coords_mm=varargin{6};
    patientData_path=varargin{7};
    m_valtage=varargin{8};
elseif nargin==9
    j=varargin{1};
    p=varargin{2};
    excelData=varargin{3};
    side_para=varargin{4};
    root_sub=varargin{5};
    data=varargin{6};
    coords_mm=varargin{7};
    patientData_path=varargin{8};
    m_valtage=varargin{9};
end

%% Loop over each stimulation label
label_value = excelData{j,1};
mode_value = 'SimBio/FieldTrip (see Horn 2017)'; % hard-coded SimBio/FieldTrip (see Horn 2017), excelData{j,2}
% active = [];
% if  strcmp(active_value, 'yes')
%     active =[1,1];
% else
%     active =[0,0];
% end
%% 2025/7/1, code refactoring and optimization
for i = 1:length(side_para)
    if side_para(i) == 1
        temp = excelData{j,5:12};
        [touch_model_positive, touch_model_negative] = get_touch_models(temp);
        case1 = get_case_struct(touch_model_positive, excelData{j,13});
        k_array1 = init_k_array(temp, touch_model_positive, touch_model_negative);
    else
        temp = excelData{j,15:22};
        [touch_model_positive, touch_model_negative] = get_touch_models(temp);
        case2 = get_case_struct(touch_model_positive, excelData{j,13});
        k_array2 = init_k_array(temp, touch_model_positive, touch_model_negative);
    end
end

% Left and right source voltage amplitude (unit: V)
if nargin>=8
    R_source = m_valtage;
    L_source = m_valtage;
else
    R_source = excelData{j,4};
    L_source = excelData{j,14};
end

% Build k_R
k_R = struct();
for idx = 1:8
    field_name = ['k', num2str(idx-1)];
    k_R.(field_name) = k_array1{idx};
end
k_R.amp = R_source;
k_R.va = 1;
k_R.case = case1;

% Build k_L
k_L = struct();
for idx = 1:8
    field_name = ['k', num2str(idx+7)];
    k_L.(field_name) = k_array2{idx};
end
k_L.amp = L_source;
k_L.va = 1;
k_L.case = case2;

% Use a try-catch block to create the S struct
try
  S = struct( ...
    'label', label_value, ...
    'Rs1', k_R, ...
    'Rs2', k_R, ...
    'Rs3', k_R, ...
    'Rs4', k_R, ...
    'Ls1', k_L, ...
    'Ls2', k_L, ...
    'Ls3', k_L, ...
    'Ls4', k_L, ...
    'active', [1 1], ...
    'model', mode_value, ...  % 'Fastfield (Baniasadi 2020)'
    'monopolarmodel', 0, ...
    'sources', 1, ...
    'volume', [0 1.2352e+03] ...
);
    a1 = excelData{j,5};
    a2 = excelData{j,6};
    a3 = excelData{j,7};
    a4 = excelData{j,8};
    a5 = excelData{j,9};
    a6 = excelData{j,10};
    a7 = excelData{j,11};
    a8 = excelData{j,12};

    b1 = excelData{j,15};
    b2 = excelData{j,16};
    b3 = excelData{j,17};
    b4 = excelData{j,18};
    b5 = excelData{j,19};
    b6 = excelData{j,20};
    b7 = excelData{j,21};
    b8 = excelData{j,22};

    S.amplitude = {[R_source 0 0 0],[L_source 0 0 0]};
    S.activecontacts = {[a1 a2 a3 a4 a5 a6 a7 a8],[b1 b2 b3 b4 b5 b6 b7 b8]};
    % stimparams struct created successfully
    stimparams = S;
    % disp('Successfully created stimparams structure.');

catch ME
    % On error, print the error message
    disp('Error occurred while creating stimparams structure:');
    disp(ME.message);
end
% Check the contents of stimparams
% disp('Checking stimparams...');
% disp(stimparams);

% Retrieve options
try
    % options = ea_getptopts('C:/sub/derivatives/leaddbs/sub-02');
    path = strcat(patientData_path,root_sub);
    options = ea_getptopts(path);
    % disp('Successfully retrieved options using ea_getptopts.');
catch ME
    disp('Error occurred while retrieving options:');
    disp(ME.message);
    %return;
end

Vout = cell(1, numel(side_para));
% Continue with the VTA simulation
try
    % disp('Running VTA simulation...');
    % t1 = tic;
    for i = 1:length(side_para)
        if nargin <=9
           Vout{i} = ea_genvat_horn(stimparams, data, side_para(i), options, label_value,root_sub,patientData_path);
           % ea_genvat_horn(stimparams, side_para(i), options, label_value,root_sub,patientData_path);
           % ea_genvat_dembek(coords_mm, stimparams, side_para(i), options,label_value);
        elseif nargin==9
           Vout{i} = ea_genvat_horn(data, coords_mm, stimparams, side_para(i), options, label_value,root_sub,patientData_path,thresh);
           % ea_genvat_horn(stimparams, side_para(i), options, label_value,root_sub,patientData_path);
        end
        % disp(['j:',num2str(j),',','side:',num2str(side_para(i)),',','VTA simulation completed successfully.']);
    end
    % return;
    % fprintf('ea_genvat_horn time (consistent precision): %.5f sec\n', toc(t1));
catch ME
    disp('An error occurred during VTA simulation:');
    disp(ME.message);
end

% % Re-initialize and configure options
options = getoptslocal_mapper(options.earoot);
options.lcm.seeddef = 'vats';
options.lcm.odir = [];
options.lcm.omask = [];
options.lcm.struc.do = 1;
options.lcm.struc.connectome = 'MGH-USC HCP 32 (Horn 2017)';
options.lcm.struc.espace = 1;
options.lcm.func.do = 0;
options.lcm.func.exportgmtc = 0;
options.lcm.func.connectome = 'No functional connectome found.';
options.lcm.cmd = 1;

options.lcm.seeds = cell2mat(label_value);              % set seeds
root_dir = cellstr([patientData_path,root_sub]);
options.uivatdirs = root_dir;
options.uipatdirs = root_dir;
options.connBaseFolder = '.\connectomes\';
options.fibers = data.fibers;
options.fidx = data.fidx;
options.tree = data.tree;
options.nii_model = data.nii_model;

options.prefs.lcm.vatseed = 'binary';%efieldgauss/efield/binary
options.model = 'SimBio/FieldTrip (see Horn 2017)'; %'SimBio/FieldTrip (see Horn 2017)'/'Dembek 2017'

% put the *_sim-binary_model-simbio_hemi-*.nii struct into options
% if R_source > 4
%    options.Vout = data.headModel_common(j,:,2);
% else
%    options.Vout = data.headModel_common(j,:,1);
% end

options.Vout = Vout;

options.nFibers = size(options.fidx, 1);
options.map = data.map;
% Directly modify the machine settings
if isfield(options, 'prefs') && isfield(options.prefs, 'machine') && ...
        isfield(options.prefs.machine, 'vatsettings')
    if iscell(mode_value)
       options.prefs.machine.vatsettings.butenko_connectome = cell2mat(mode_value);
    else
       options.prefs.machine.vatsettings.butenko_connectome = mode_value;
    end

else
    warning('Machine settings or vatsettings field is missing in options structure');
end
% fprintf('options init time: %.5f sec\n', toc(t1));

% tic;                    % start timing
% ea_run('run',options);
correlation_coefficient = dbs_optimization(options);

% Determine touch model
function [touch_model_positive, touch_model_negative] = get_touch_models(temp)
    idx_positive = find(temp == 1);
    idx_nagtive = find(temp == -1);

    touch_model_negative = min(length(idx_nagtive), 4); % cap at 4

    pos_len = length(idx_positive);
    if pos_len >= 1 && pos_len <= 3
        touch_model_positive = pos_len;
    else
        touch_model_positive = 0;
    end
end

% Initialize the array of k structs
function k_array = init_k_array(temp, touch_model_positive, touch_model_negative)
    k_array = cell(1,length(temp));
    for idx = 1:length(temp)
        k_array{idx} = k_struct_init(temp(idx), touch_model_positive, touch_model_negative);
    end
end

% Build the case struct
function case_struct = get_case_struct(touch_model_positive, excel_flag)
    if touch_model_positive > 0
        case_struct = struct('perc', 0, 'pol', 0);
    elseif excel_flag == 1
        case_struct = struct('perc', 100, 'pol', 2);
    else
        case_struct = [];
    end
end
end
