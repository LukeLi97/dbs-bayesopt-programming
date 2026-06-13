%% auto Horn main function implementation:
function result = dbs_optimization(options)
% Andreas Horn
% t1 = tic;
options = ea_resolve_elspec(options);
% fprintf('ea_resolvevatseeds time: %.5f sec\n', toc(t1));

% t0 = tic;
% options = buildElspec(options);
% opts.saveToDisk = false;
% opts.useParallel = false;  % set true if the underlying functions are confirmed thread-safe
% opts.verbose = false;
% fprintf('buildElspec time: %.5f sec\n', toc(t0));

% check connectome-mapper tags
if strcmp(options.leadprod, 'mapper')
    if options.lcm.struc.do
        % main wrapper for lead connectome mapper runs
        if strcmp(options.lcm.seeddef,'vats')
            % originalseeds=options.lcm.seeds;

            % t2 = tic;
            % [options.lcm.seeds, seeds_data] = ea_resolvevatseeds(options,'dMRI');
            % fprintf('ea_resolvevatseeds time: %.5f sec\n', toc(t2));
            
            % t3 = tic;
            [options.lcm.seeds, seeds_data] = ea_resolvevatseeds_fast(options,'dMRI');
            % fprintf('ea_resolvevatseeds_fast time: %.5f sec\n', toc(t3));

            if ~isempty(options.lcm.odir) && ~exist(options.lcm.odir,'dir')
                mkdir(options.lcm.odir);
            end
        elseif strcmp(options.lcm.seeddef,'parcellation')
            options=ea_resolveparcseeds(options,'dMRI');
        end
        % ea_lcm_struc(options);
        if strcmp(options.lcm.struc.connectome,'No structural connectome found.')
            return
        end
        % disp('Running structural connectivity...');

        % t1 = tic;
        % useNativeSeed = options.prefs.lcm.struc.patienttracts.nativeseed;
        % if strcmp(options.lcm.struc.connectome, 'Patient''s fiber tracts')
        %     connBaseFolder = 'Patient''s fiber tracts';
        %     if useNativeSeed
        %         options.lcm.struc.connectome = strrep(options.prefs.FTR_unnormalized, '.mat', '_anat.mat');
        %     else
        %         options.lcm.struc.connectome = options.prefs.FTR_normalized;
        %     end
        % else
        %     connBaseFolder = options.connBaseFolder;
        %     connName = options.lcm.struc.connectome;
        %     sfile = ea_handleseeds(options.lcm.seeds');
        %     switch options.lcm.struc.espace
        %         case 1
        %             space = '222.nii';
        %         case 2
        %             space = '111.nii';
        %         case 3
        %             space = '555.nii';
        %         otherwise
        %             space = strcat('222_', num2str(options.lcm.struc.espace),'.nii');
        %     end
        %     fprintf('ea_resolvevatseeds time: %.5f sec\n', toc(t1));
        % 
        %     t2 = tic;
        %     % cs_dmri_conseed_map_new(connBaseFolder,connName,sfile,options,seeds_data);
        %     cs_dmri_conseed_map_new(connName,sfile,options,seeds_data);
        %     fprintf('cs_dmri_conseed_map_new time: %.5f sec\n', toc(t2));
        %     % disp('Done.');
        % end
        
        % connName = options.lcm.struc.connectome;
        % sfile = ea_handleseeds(options.lcm.seeds');
        % t2 = tic;
        % cs_dmri_conseed_map_new(connBaseFolder,connName,sfile,options,seeds_data);
        result = cs_dmri_conseed_map_new(options, seeds_data);
        % fprintf('cs_dmri_conseed_map_new time: %.5f sec\n', toc(t2));
    end
end

% if strcmp(options.leadprod, 'predict')
%    ea_predict(options);
% end
end

function [seeds,seeds_data] = ea_resolvevatseeds_fast(options,modality)
% Memory-first, non-parfor optimized ea_resolvevatseeds
% Returns:
%   seeds: cell array of seed file paths (string)
%   seeds_data: struct array of in-memory NIfTI-like structs (with voxsize, dim, hdr, mat, img, fname, dt)
seeds_data = [];
seeds = cell(0);

vtaType = options.prefs.lcm.vatseed;
if strcmp(vtaType, 'binary')
    dinterp = 0;
else
    dinterp = 1;
end

% Precompute constants
modelLabel_global = ea_simModel2Label(options.model);
useNativeSeed = options.prefs.lcm.struc.patienttracts.nativeseed;

switch modality
    case 'dMRI'
        for pt = 1:length(options.uivatdirs)
            udir = options.uivatdirs{pt};
            [~, subPrefix] = fileparts(udir);

            % prepare vatdir and bbfile
            if useNativeSeed
                vatdir = fullfile(udir,'stimulations', ea_nt(1), options.lcm.seeds);
                try
                    if ~isfile(fullfile(vatdir,'bb.nii'))
                        copyfile(fullfile(ea_space,'bb.nii'), fullfile(vatdir,'bb.nii'));
                        options = ea_getptopts(udir);
                        ea_apply_normalization_tofile(options, {fullfile(vatdir,'bb.nii')}, {fullfile(vatdir,'bb.nii')}, 1);
                    end
                    bbfile = fullfile(vatdir,'bb.nii');
                catch
                    % fallback
                    bbfile = fullfile(ea_space,'bb.nii');
                end
            else
                vatdir = fullfile(udir,'stimulations', ea_nt(0), options.lcm.seeds);
                bbfile = fullfile(ea_space,'bb.nii');
            end

            % list files once
            % dirList = dir(fullfile(vatdir,'*.nii'));
            % names = {dirList.name};

            % seed file path
            seedFile = fullfile(vatdir, [subPrefix, '_sim-', vtaType, '_model-', modelLabel_global, '_seed-dMRI.nii']);

            % process both hemispheres in memory
            imgs = {}; cnt = 0; Vref_used = [];
            for side = 1:2
                if side == 1, sidec = 'R'; else sidec = 'L'; end

                % pattern = [subPrefix, '_sim-', vtaType, '_model-', modelLabel_global, '_hemi-', sidec, '.nii'];
                % idx = find(endsWith(names, pattern));
                % if isempty(idx)
                %     error('Seed file for %s (hemi %s) not found in %s', subPrefix, sidec, vatdir);
                % end
                % vtaFile = fullfile(vatdir, names{idx(1)});

                % try in-memory conform/reslice (SPM)
                try
                    vtaFile = options.Vout{side};
                    [img_res, Vref] = conform_to_ref_mem(bbfile, vtaFile, dinterp);
                    Vref_used = Vref; % store last Vref (same ref each side)
                catch ME
                    % fallback to file-based conform
                    warning('In-memory conform failed (%s). Falling back to ea_conformspaceto (file-based).', ME.message);
                    tmpname = fullfile(vatdir, ['tmp_', sidec, '.nii']);
                    copyfile(vtaFile, tmpname);
                    warning('off'); ea_conformspaceto(bbfile, tmpname, dinterp); warning('on');
                    nii_struct = ea_load_nii(tmpname);
                    img_res = nii_struct.img;
                    % cleanup tmp
                    if exist(tmpname,'file'), delete(tmpname); end
                end

                img_res(isnan(img_res)) = 0;
                cnt = cnt + 1;
                imgs{cnt} = img_res;
            end

            % combine hemispheres
            Cimg = imgs{1};
            for k = 2:cnt
                Cimg = Cimg + imgs{k};
            end

            % construct Cnii struct and populate header-compatible fields
            Cnii = struct();
            Cnii.fname = seedFile;
            Cnii.img = Cimg;

            try
                if exist('Vref_used','var') && ~isempty(Vref_used) && isstruct(Vref_used) && isfield(Vref_used,'mat')
                    voxsize = sqrt(sum(Vref_used.mat(1:3,1:3).^2,1));
                    Cnii.voxsize = double(voxsize(:)'); % 1x3
                    Cnii.mat = Vref_used.mat;
                else
                    % fallback
                    imgSize = size(Cnii.img);
                    if numel(imgSize) < 3, imgSize = [imgSize, ones(1,3-numel(imgSize))]; end
                    Cnii.dim = imgSize(1:3);
                    Cnii.voxsize = [1 1 1];
                    Cnii.dt = [];
                    Cnii.hdr = struct();
                    Cnii.hdr.dime.pixdim = [0, Cnii.voxsize];
                    Cnii.mat = eye(4);
                end
            catch ME
                warning('Failed to populate Cnii header fields: %s', ME.message);
                if ~isfield(Cnii,'dim'), Cnii.dim = size(Cnii.img); end
                if ~isfield(Cnii,'voxsize'), Cnii.voxsize = [1 1 1]; end
                if ~isfield(Cnii,'hdr'), Cnii.hdr.dime.pixdim = [0, Cnii.voxsize]; end
                if ~isfield(Cnii,'mat'), Cnii.mat = eye(4); end
                if ~isfield(Cnii,'dt'), Cnii.dt = []; end
            end

            % append outputs: do NOT write large dMRI file to disk (per your note)
            seeds{end+1} = seedFile;
            if isempty(seeds_data)
                seeds_data = Cnii;
            else
                seeds_data(end+1) = Cnii; %#ok<AGROW>
            end

            % ensure we didn't accidentally leave tmp files behind
            % try
            %     tmpfiles = dir(fullfile(vatdir,'tmp_*.nii'));
            %     for t = 1:numel(tmpfiles)
            %         try delete(fullfile(vatdir,tmpfiles(t).name)); catch; end
            %     end
            % catch
            %     % ignore
            % end
        end

    case 'fMRI'
        for pt = 1:length(options.uivatdirs)
            udir = options.uivatdirs{pt};
            [~, subPrefix] = fileparts(udir);

            vatdir = fullfile(udir,'stimulations', ea_nt(options), options.lcm.seeds);
            cname = options.lcm.func.connectome;

            if ismember('>', cname)
                delim = strfind(cname,'>');
                subset = cname(delim+1:end); %#ok<NASGU>
                cname = cname(1:delim-1);
            end

            if ~strcmp(cname,'No functional connectome found.') && ~isfile(fullfile(ea_getconnectomebase('fMRI'),cname,'dataset_volsurf.mat'))
                seedLabel = erase(cname, 'Patient''s fMRI - ');
            else
                seedLabel = 'fMRI';
            end

            stimParams = ea_regexpdir(vatdir, 'stimparameters\.mat$', 0);
            if isempty(stimParams)
                error('No stimparameters.mat found in %s', vatdir);
            end
            load(stimParams{1}, 'S');
            modelLabel = ea_simModel2Label(S.model);

            seedFile = fullfile(vatdir, [subPrefix,'_sim-', vtaType, '_model-', modelLabel, '_seed-', seedLabel, '.nii']);

            % always recreate for now (keeps previous behavior)
            dirList = dir(fullfile(vatdir,'*.nii'));
            names = {dirList.name};

            imgs = {}; cnt = 0; Vref_used = [];
            for side = 1:2
                if side == 1, sidec = 'R'; else sidec = 'L'; end

                pattern = [subPrefix, '_sim-', vtaType, '_model-', modelLabel, '_hemi-', sidec, '.nii'];
                idx = find(endsWith(names, pattern));
                if isempty(idx)
                    warning('No VTA file for %s %s', subPrefix, sidec);
                    continue;
                end
                vtaFile = fullfile(vatdir, names{idx(1)});

                if ~strcmp(cname,'No functional connectome found.')
                    if ~exist(fullfile(ea_getconnectomebase('fMRI'),cname,'dataset_volsurf.mat'),'file') && ~isfield(options.lcm,'onlygenvats')
                        nii_struct = ea_warp_vat2rest(cname, vatdir, sidec, options);
                    else
                        nii_struct = ea_conformseedtofmri(fullfile(ea_getconnectomebase('fMRI'),cname,'dataset_volsurf.mat'), vtaFile);
                    end

                    nii = nii_struct;
                    nii.img(isnan(nii.img)) = 0;
                    nii.img(nii.img < 0) = 0;
                    if strcmp(vtaType,'efield')
                        try
                            thr = multithresh(nii.img);
                            nii.img(nii.img < thr) = 0;
                        catch
                            % skip threshold if fails
                        end
                    end
                    if ~any(nii.img(:))
                        try
                            msgbox(['Created empty VTA for ',subPrefix,' (',options.lcm.seeds,', ',sidec,' hemisphere).']);
                        catch
                            % ignore GUI error in headless env
                        end
                    end
                    cnt = cnt + 1;
                    imgs{cnt} = nii.img;
                end
            end

            if isempty(imgs)
                % fallback: empty vol
                try
                    Vref_tmp = spm_vol(fullfile(ea_space,'bb.nii'));
                    imgs{1} = zeros(Vref_tmp.dim);
                    Vref_used = Vref_tmp;
                catch
                    imgs{1} = zeros([1 1 1]);
                end
            end

            Cimg = imgs{1};
            for k = 2:length(imgs)
                Cimg = Cimg + imgs{k};
            end

            % write combined nii (fMRI branch keeps original behavior of writing)
            wrote_ok = false;
            try
                if ~exist('Vref_used','var') || isempty(Vref_used)
                    Vref_used = spm_vol(fullfile(ea_space,'bb.nii'));
                end
                Vout = Vref_used;
                Vout.fname = seedFile;
                % ensure dt exists
                if ~isfield(Vout,'dt'), Vout.dt = Vref_used.dt; end
                spm_write_vol(Vout, Cimg);
                wrote_ok = true;
            catch
                % fallback to ea_write_nii
                try
                    Cnii = Vref_used; Cnii.fname = seedFile; Cnii.img = Cimg;
                    ea_write_nii(Cnii);
                    wrote_ok = true;
                catch
                    warning('Failed to write seedFile %s', seedFile);
                end
            end

            % cleanup tmp files created by fallback routines
            try
                tmpFiles = dir(fullfile(vatdir,'tmp_*'));
                for t = 1:length(tmpFiles)
                    try delete(fullfile(vatdir,tmpFiles(t).name)); catch; end
                end
            catch
            end

            % optional: split L/R
            try
                ea_split_nii_lr(seedFile);
            catch
            end

            disp('Done.');
            seeds{end+1} = seedFile;

            % build seeds_data entry for fMRI too (consistent format)
            Cnii = struct();
            Cnii.fname = seedFile;
            Cnii.img = Cimg;
            try
                if exist('Vref_used','var') && isstruct(Vref_used) && isfield(Vref_used,'mat')
                    voxsize = sqrt(sum(Vref_used.mat(1:3,1:3).^2,1));
                    Cnii.voxsize = double(voxsize(:)');
                    Cnii.dim = Vref_used.dim;
                    Cnii.dt = Vref_used.dt;
                    Cnii.hdr.dime.pixdim = [0, double(Cnii.voxsize(:)')];
                    Cnii.mat = Vref_used.mat;
                else
                    imgSize = size(Cnii.img);
                    if numel(imgSize) < 3, imgSize = [imgSize, ones(1,3-numel(imgSize))]; end
                    Cnii.dim = imgSize(1:3);
                    Cnii.voxsize = [1 1 1];
                    Cnii.dt = [];
                    Cnii.hdr.dime.pixdim = [0, Cnii.voxsize];
                    Cnii.mat = eye(4);
                end
            catch
                if ~isfield(Cnii,'dim'), Cnii.dim = size(Cnii.img); end
                if ~isfield(Cnii,'voxsize'), Cnii.voxsize = [1 1 1]; end
                if ~isfield(Cnii,'hdr'), Cnii.hdr.dime.pixdim = [0, Cnii.voxsize]; end
                if ~isfield(Cnii,'mat'), Cnii.mat = eye(4); end
                if ~isfield(Cnii,'dt'), Cnii.dt = []; end
            end

            if isempty(seeds_data)
                seeds_data = Cnii;
            else
                seeds_data(end+1) = Cnii; %#ok<AGROW>
            end
        end

    otherwise
        error('Unknown modality %s', modality);
end
end

function [outImg, Vref] = conform_to_ref_mem(refFile, inFile, interpOrder)
% Resample inFile into refFile voxel grid in memory.
% interpOrder: 0 = nearest, 1 = linear
% Returns outImg (3D array) and Vref (spm_vol of refFile)
outImg = [];
Vref  = [];

if nargin < 3, interpOrder = 1; end

% Check SPM
if isempty(which('spm_vol'))
    error('SPM function spm_vol not found on path.');
end
% spm_sample_vol used only for disk-backed path
has_spm_sample = ~isempty(which('spm_sample_vol'));

% Read reference header (take first volume if multi-volume)
Vref_all = spm_vol(refFile);
if isempty(Vref_all), error('Failed to read reference header: %s', refFile); end
Vref = Vref_all(1);

% Normalize input (accept filename, spm_vol struct, or in-memory struct)
% vinInfo = normalize_vin_for_sampling(inFile);

vinInfo = inFile;

% Preallocate output dimensions
refDim = Vref.dim(1:3);
nx = refDim(1); ny = refDim(2); nz = refDim(3);

% Choose path
% if strcmp(vinInfo.mode,'disk')
%     if ~has_spm_sample
%         error('spm_sample_vol not found; cannot use disk-backed reslice path.');
%     end
%     Vin = vinInfo.V;
%     A = Vin.mat \ Vref.mat;
%     % precompute xy grid
%     [xRefGrid, yRefGrid] = ndgrid(1:nx, 1:ny);
%     outImg = zeros(nx,ny,nz);
%     for z = 1:nz
%         N = numel(xRefGrid);
%         coords_ref = [reshape(xRefGrid,1,N); reshape(yRefGrid,1,N); z*ones(1,N); ones(1,N)];
%         coords_in = A * coords_ref;
%         XI = reshape(coords_in(1,:), nx, ny);
%         YI = reshape(coords_in(2,:), nx, ny);
%         ZI = reshape(coords_in(3,:), nx, ny);
%         % spm_sample_vol returns double
%         outImg(:,:,z) = spm_sample_vol(Vin, XI, YI, ZI, interpOrder);
%     end
% else
%     % in-memory input
%     if islogical(vinInfo.img) && interpOrder==0
%         outImg = fast_nn_reslice(Vref, vinInfo);
%     else
%         outImg = inmem_linear_reslice(Vref, vinInfo, interpOrder);
%     end
% end

% in-memory input
if islogical(vinInfo.img) && interpOrder==0
    outImg = fast_nn_reslice(Vref, vinInfo);
else
    outImg = inmem_linear_reslice(Vref, vinInfo, interpOrder);
end

% sanitize
outImg(isnan(outImg)) = 0;
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% ---- nested helpers ----------------------------------------------------
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function vinInfo = normalize_vin_for_sampling(Vin)
% Vin can be filename, spm_vol struct, or in-memory struct with .img / .private.image
vinInfo = struct('mode','','V',[],'img',[],'mat',[],'dim',[]);
% filename string?
if ischar(Vin) || isstring(Vin)
    V = spm_vol(char(Vin));
    vinInfo.mode = 'disk';
    vinInfo.V = V(1);
    vinInfo.mat = vinInfo.V.mat;
    vinInfo.dim = vinInfo.V.dim(1:3);
    return;
end
% If spm_vol-like struct with fname and private, prefer disk if file exists
if isstruct(Vin) && isfield(Vin,'fname') && ischar(Vin.fname)
    try
        if exist(Vin.fname,'file')
            vinInfo.mode = 'disk';
            vinInfo.V = Vin;
            vinInfo.mat = Vin.mat;
            vinInfo.dim = Vin.dim(1:3);
            return;
        end
    catch
    end
end
% Otherwise treat as in-memory
if isstruct(Vin)
    % prefer private.image
    if isfield(Vin,'private') && isstruct(Vin.private) && isfield(Vin.private,'image') && ~isempty(Vin.private.image)
        img = Vin.private.image;
    elseif isfield(Vin,'img') && ~isempty(Vin.img)
        img = Vin.img;
    else
        error('Input struct has no .img or .private.image for in-memory reslice.');
    end
    vinInfo.mode = 'mem';
    vinInfo.img = img;
    if isfield(Vin,'mat'), vinInfo.mat = Vin.mat; else vinInfo.mat = eye(4); end
    if isfield(Vin,'dim'), vinInfo.dim = Vin.dim(1:min(3,numel(Vin.dim))); else vinInfo.dim = size(img); end
    return;
end
error('Unsupported input type for inFile.');
end

function out = fast_nn_reslice(Vref, vinInfo)
% Very fast nearest-neighbour reslice for in-memory binary/logical images
src = vinInfo.img;
if ndims(src) > 3, src = src(:,:,:,1); end
srcSz = size(src);
A = vinInfo.mat \ Vref.mat; % map ref -> src vox

nx = Vref.dim(1); ny = Vref.dim(2); nz = Vref.dim(3);
out = zeros(nx,ny,nz,'like',src);

[xRefGrid, yRefGrid] = ndgrid(1:nx, 1:ny);
Nxy = numel(xRefGrid);

for z = 1:nz
    coords_ref = [reshape(xRefGrid,1,Nxy); reshape(yRefGrid,1,Nxy); z*ones(1,Nxy); ones(1,Nxy)];
    coords_src = A * coords_ref;
    xi = round(coords_src(1,:));
    yi = round(coords_src(2,:));
    zi = round(coords_src(3,:));
    valid = xi>=1 & xi<=srcSz(1) & yi>=1 & yi<=srcSz(2) & zi>=1 & zi<=srcSz(3);
    out_flat = zeros(Nxy,1,'like',src);
    if any(valid)
        lin = sub2ind(srcSz, xi(valid), yi(valid), zi(valid));
        vals = src(lin);
        out_flat(valid) = vals;
    end
    out(:,:,z) = reshape(out_flat, nx, ny);
end

    % preserve logical if source logical
    if islogical(src)
        out = out ~= 0;
    end
end

function out = inmem_linear_reslice(Vref, vinInfo, interpOrder)
% General in-memory reslice using interpn (linear). interpOrder: 0->nearest, 1->linear
src = vinInfo.img;
if ndims(src) > 3, src = src(:,:,:,1); end
src = double(src); % interpn expects numeric
srcSz = size(src);
A = vinInfo.mat \ Vref.mat;

nx = Vref.dim(1); ny = Vref.dim(2); nz = Vref.dim(3);
out = zeros(nx,ny,nz);

[xRefGrid, yRefGrid] = ndgrid(1:nx, 1:ny);
Nxy = numel(xRefGrid);

% Source grid vectors
sx = 1:srcSz(1);
sy = 1:srcSz(2);
sz = 1:srcSz(3);

method = 'linear';
if interpOrder == 0
    method = 'nearest';
end

% Use griddedInterpolant once if memory allows (faster for many points)
F = griddedInterpolant({sx, sy, sz}, src, method, 'none');

for z = 1:nz
    coords_ref = [reshape(xRefGrid,1,Nxy); reshape(yRefGrid,1,Nxy); z*ones(1,Nxy); ones(1,Nxy)];
    coords_src = A * coords_ref;
    qx = coords_src(1,:)'; qy = coords_src(2,:)'; qz = coords_src(3,:)';
    try
        vq = F(qx, qy, qz); % returns column
    catch
        % fallback to interpn
        vq = interpn(sx, sy, sz, src, qx, qy, qz, method, 0);
    end
    vq(isnan(vq)) = 0;
    out(:,:,z) = reshape(vq, nx, ny);
end
end

function [seeds,seeds_data] = ea_resolvevatseeds(options,modality)
% disp('Preparing VATs as seedfiles...');
seeds_data = [];
vtaType = options.prefs.lcm.vatseed;

if strcmp(vtaType, 'binary') %binary/efieldgauss/efield
    dinterp=0;  % interpolation method (0 nearest, 1 linear, etc.), passed to spm_reslice
else
    dinterp=1;
end

% prepare for dMRI
switch modality
    case 'dMRI'
        seeds=cell(0);
        useNativeSeed = options.prefs.lcm.struc.patienttracts.nativeseed;
        for pt=1:length(options.uivatdirs)
            [~, subPrefix] = fileparts(options.uivatdirs{pt});
            if useNativeSeed
                vatdir = [options.uivatdirs{pt}, filesep, 'stimulations', filesep, ea_nt(1), options.lcm.seeds, filesep];
                copyfile([ea_space,'bb.nii'], vatdir);
                options = ea_getptopts(options.uivatdirs{pt});
                ea_apply_normalization_tofile(options, {[vatdir,'bb.nii']}, {[vatdir,'bb.nii']}, 1);
                bbfile = [vatdir,'bb.nii'];
            else
                % t = tic;
                % a = ea_nt(1);
                % fprintf('ea_nt time: %.5f sec\n', toc(t));
                vatdir=[options.uivatdirs{pt},filesep,'stimulations',filesep,ea_nt(0),options.lcm.seeds,filesep];
                bbfile = [ea_space,'bb.nii'];
            end

            % t1 = tic;

            % Dembek model
            % S.model = 'Dembek 2017';
            % modelLabel = ea_simModel2Label(S.model);
            % Horn model
            % stimParams = ea_regexpdir(vatdir, 'stimparameters\.mat$', 0);
            % load(stimParams{1}, 'S');
            % modelLabel = ea_simModel2Label(S.model);
            % fprintf('load stimParams + convert modelLabel (pre-opt) time: %.5f sec\n', toc(t1));

            % 2025/07/04
            modelLabel = ea_simModel2Label(options.model);
            seedFile = [vatdir, subPrefix, '_sim-', vtaType, '_model-', modelLabel, '_seed-dMRI.nii'];
            % if ~isfile(seedFile) % only run the branch when seedFile does not exist; skip otherwise
                cnt=1;
                for side=1:2
                    switch side
                        case 1
                            sidec='R';
                        case 2
                            sidec='L';
                    end

                    % vtaFile = ea_regexpdir(vatdir, [subPrefix, '_sim-', vtaType, '_model-', modelLabel, '_hemi-', sidec, '\.nii$'], 0);
                    vtaFile = ea_regexpdir(vatdir, [subPrefix, '_sim-', vtaType, '_model-', modelLabel, '_hemi-', sidec, '\.nii$'], 0);
                    if ~isempty(vtaFile)
                        vtaFile = vtaFile{1};
                        copyfile(vtaFile,[vatdir,'tmp_',sidec,'.nii']);
                        warning('off');
                        ea_conformspaceto(bbfile,[vatdir,'tmp_',sidec,'.nii'],dinterp);
                        warning('on');
                        nii(cnt)=ea_load_nii([vatdir,'tmp_',sidec,'.nii']);
                        nii(cnt).img(isnan(nii(cnt).img))=0;
                        cnt=cnt+1;
                    else
                        error('Seed file %s doesn''t exist!', vtaFile);
                    end
                end

                Cnii=nii(1);

                for n=2:length(nii)
                    Cnii.img=Cnii.img+nii(n).img;
                end
                Cnii.fname = seedFile;
                seeds_data = Cnii;% assign merged L/R dMRI data to seeds_data
                %% 2025/7/11 during automated testing, skip writing the dMRI file (~122 MB) to save memory
                % ea_write_nii(Cnii);
                % delete([vatdir,'tmp_*']);
                delete([vatdir,'*.nii']);

                % t = tic;
                % ea_crop_nii(Cnii.fname);
                % ea_split_nii_lr(Cnii.fname);
                % fprintf('ea_split_nii_lr time: %.5f sec\n', toc(t));

                % disp('Done.');
            % end
            seeds{end+1} = seedFile;
        end
    case 'fMRI'
        % prepare for fMRI
        seeds=cell(0);
        for pt=1:length(options.uivatdirs)
            [~, subPrefix] = fileparts(options.uivatdirs{pt});
            vatdir=[options.uivatdirs{pt},filesep,'stimulations',filesep,ea_nt(options),options.lcm.seeds,filesep];
            cname=options.lcm.func.connectome;

            if ismember('>',cname)
                delim=strfind(cname,'>');
                subset=cname(delim+1:end);
                cname=cname(1:delim-1);
            end

            if ~strcmp(cname,'No functional connectome found.') && ~isfile([ea_getconnectomebase('fMRI'),cname,filesep,'dataset_volsurf.mat']) % patient specific rs-fMRI
                seedLabel = erase(cname, 'Patient''s fMRI - ');
            else
                seedLabel = 'fMRI';
            end

            stimParams = ea_regexpdir(vatdir, 'stimparameters\.mat$', 0);
            load(stimParams{1}, 'S');
            modelLabel = ea_simModel2Label(S.model);

            seedFile = [vatdir, subPrefix, '_sim-', vtaType, '_model-', modelLabel, '_seed-', seedLabel, '.nii'];
            % if ~isfile(seedFile)
            if 1 % for now always recreate
                cnt=1;
                for side=1:2
                    switch side
                        case 1
                            sidec='R';
                        case 2
                            sidec='L';
                    end

                    vtaFile = ea_regexpdir(vatdir, [subPrefix, '_sim-', vtaType, '_model-', modelLabel, '_hemi-', sidec, '\.nii$'], 0);
                    if ~isempty(vtaFile)
                        vtaFile = vtaFile{1};
                        if ~strcmp(cname,'No functional connectome found.')
                            if ~exist([ea_getconnectomebase('fMRI'),cname,filesep,'dataset_volsurf.mat'],'file') && ~isfield(options.lcm,'onlygenvats') % patient specific rs-fMRI
                                nii(cnt) = ea_warp_vat2rest(cname,vatdir,sidec,options);
                            else
                                nii(cnt) = ea_conformseedtofmri([ea_getconnectomebase('fMRI'),cname,filesep,'dataset_volsurf.mat'], vtaFile);
                            end

                            nii(cnt).img(isnan(nii(cnt).img))=0;
                            nii(cnt).img(nii(cnt).img<0)=0; % safety measure: VTAs should not have negative entries

                            if strcmp(vtaType,'efield')
                                nii(cnt).img(nii(cnt).img<multithresh(nii(cnt).img)) = 0; % remove small electric field values.
                            end

                            if ~any(nii(cnt).img(:))
                                msgbox(['Created empty VTA for ',subPrefix,' (',options.lcm.seeds,', ',sidec,' hemisphere).']);
                            end
                        end
                        cnt=cnt+1;
                    end
                end
                Cnii=nii(1);
                for n=2:length(nii)
                    Cnii.img=Cnii.img+nii(n).img;
                end

                Cnii.fname = seedFile;
                ea_write_nii(Cnii);
                delete([vatdir,'tmp_*']);

                ea_split_nii_lr(Cnii.fname);
                disp('Done.');
            end
            seeds{end+1} = seedFile;
        end
end
end


function vatseed = ea_warp_vat2rest(cname,vatdir,sidec,options)

restfname = erase(cname, 'Patient''s fMRI - ');

options.prefs.rest=[restfname,'.nii']; % make sure the proper rest_* is used

directory=[fileparts(fileparts(fileparts(fileparts(vatdir)))),filesep];
options=ea_getptopts(directory,options);

% warp VTA to native subject space (anchor modality):
ea_apply_normalization_tofile(options,{[vatdir,'tmp_',sidec,'.nii']},{[vatdir,'tmp_',sidec,'.nii']},1,1);

% get peak coordinate for if empty image results when downsampling to
% resting state file
anat_vat = ea_load_nii([vatdir,'tmp_',sidec,'.nii']);
[~,ix] = max(anat_vat.img(:));
[xx,yy,zz] = ind2sub(size(anat_vat.img),ix);
vox_anat = [xx;yy;zz;1];

% prepare coregistration from anchor modality to rest file
refname = ['r', restfname];
[~,anatfname] = fileparts(options.prefs.prenii_unnormalized);

% The real reference image is 'meanrest_*.nii' rather than 'rrest_*.nii'
reference = ['hdmean', restfname, '.nii'];

% Re-calculate hdmean re-aligned image if not found
if ~exist([directory, reference], 'file')
    % Re-calculate mean re-aligned image if not found
    if ~exist([directory, 'mean', options.prefs.rest],'file')
        ea_meanimage([directory, 'r', options.prefs.rest], ['mean', options.prefs.rest]);
    end
    % Reslice mean re-aligned image to hd re-aligned image
    ea_reslice_nii([directory,'mean', options.prefs.rest],[directory,reference],[0.7,0.7,0.7],0,0,1,[],[],3);
end

% Check coregistration method
coregmethodsused = load([directory,'ea_coregmrmethod_applied.mat']);
coregPrefix = [refname,'_',anatfname];
if isfield(coregmethodsused, coregPrefix) && ~isempty(coregmethodsused.(coregPrefix))
    % Disable Hybrid coregistration
    coregmethod = strrep(coregmethodsused.(coregPrefix), 'Hybrid SPM & ', '');
    fprintf(['For this pair of coregistrations, the user specifically approved the ',coregmethod,' method.\n',...
            'Will overwrite the current global options and use this method.\n']);
else
    coregmethod = 'SPM'; % fallback to SPM coregistration
end
options.coregmr.method = coregmethod;

% Check if the transformation already exists
xfm = [anatfname, '2', ea_stripext(reference), '_', lower(coregmethod), '\d*\.(mat|h5)$'];
transform = ea_regexpdir(directory, xfm, 0);

if numel(transform) == 0
    warning('Transformation not found! Running coregistration now!');
    transform = ea_coregimages(options,[directory,options.prefs.prenii_unnormalized],...
        [directory,reference],...
        [directory,'tmp.nii'],...
        [],1,[],1);
    ea_delete([directory,'tmp.nii']);
    transform = transform{1}; % Forward transformation
else
    if numel(transform) > 1
        warning(['Multiple transformations of the same type found! ' ...
            'Will use the last one:\n%s'], transform{end});
    end
    transform = transform{end};
end

% Apply transformation
ea_apply_coregistration([directory,reference], ...
    [vatdir,'tmp_',sidec,'.nii'], ...
    [vatdir,'tmp_',sidec,'.nii'], ...
    transform, 'linear');

rest_vat=ea_load_nii([vatdir,'tmp_',sidec,'.nii']);
if ~any(rest_vat.img(:)) % image empty, at least set original peak to 1.
    warning('Image empty (potentially due to poor resolution and interpolation), trying to set peak manually');
    [~, vox_rest] = ea_map_coords(vox_anat, ...
        [directory, options.prefs.prenii_unnormalized], ...
        transform, [directory,reference], upper(coregmethod));
    vox_rest=round(vox_rest);
    try
        rest_vat.img(vox_rest(1),vox_rest(2),vox_rest(3))=1;
        ea_write_nii(rest_vat);
    catch
        msgbox(['Attempted to manually set peak voxel to ''',rest_vat.fname,''', but it seems to reside out of bounds.']);
    end
end

vatseed = ea_load_nii([vatdir,'tmp_',sidec,'.nii']);

end


