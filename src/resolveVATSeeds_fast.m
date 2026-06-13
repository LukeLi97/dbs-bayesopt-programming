function [seeds, seeds_data] = resolveVATSeeds_fast(options, modality, opts)
% RESOLVEVATSEEDS_FAST accelerated version (synchronous, stable)
% [seeds, seeds_data] = resolveVATSeeds_fast(options, modality, opts)
%
% opts optional fields:
%   opts.saveToDisk (default false)
%   opts.verbose (default true)
%   opts.keepTmp (default false)
%   opts.skipHeaderMod (default false)
%   opts.fastNN (default false) - force the NN path (auto-enabled for binary data)
%
% Returns:
%   seeds - cell array of expected seed file paths
%   seeds_data - struct array of seed NIfTI structs (with img + header fields)

arguments
    options struct
    modality (1,:) char {mustBeMember(modality,{'dMRI','fMRI'})}
    opts.saveToDisk logical = false
    opts.verbose logical = true
    opts.keepTmp logical = false
    opts.skipHeaderMod logical = false
    opts.fastNN logical = false
end

% Pre-checks
if ~isfield(options,'uivatdirs') || isempty(options.uivatdirs)
    warning('No uivatdirs in options. Returning empty.');
    seeds = {}; seeds_data = struct([]); return;
end

vtaType = options.prefs.lcm.vatseed;
if strcmpi(vtaType,'binary')
    dinterp = 0;
else
    dinterp = 1;
end

uivatdirs = options.uivatdirs;
nSub = numel(uivatdirs);

% Precompute global model label if provided
modelLabel_global = '';
if isfield(options,'model') && ~isempty(options.model)
    modelLabel_global = ea_simModel2Label(options.model);
end

% Prepare outputs
seeds = cell(1,nSub);
seeds_data_cell = cell(1,nSub);

% Process each subject synchronously
for pt = 1:nSub
    uivatdir = uivatdirs{pt};
    try
        [sfile, sdata] = process_single_subject(uivatdir, options, modality, vtaType, modelLabel_global, dinterp, opts, ea_space);
        seeds{pt} = sfile;
        seeds_data_cell{pt} = sdata;
    catch ME
        if opts.verbose
            fprintf('Error processing %s: %s\n', uivatdir, ME.message);
        end
        seeds{pt} = '';
        seeds_data_cell{pt} = [];
    end
end

% Filter out failures and produce struct array
valid = ~cellfun(@(c) isempty(c), seeds_data_cell);
if any(valid)
    seeds_data = [seeds_data_cell{valid}];
else
    seeds_data = struct([]);
end

% Keep seeds as only valid ones
seeds = seeds(valid);

end

%% ------------------------------------------------------------------------
function [seedFile, seedNii] = process_single_subject(uivatdir, options, modality, vtaType, modelLabel_global, dinterp, opts, ea_space)
% Single-subject processing. Synchronous. Returns seed filename and full seedNii struct.

% defaults
if ~isfield(opts,'verbose'), opts.verbose = true; end
if ~isfield(opts,'saveToDisk'), opts.saveToDisk = false; end
if ~isfield(opts,'keepTmp'), opts.keepTmp = false; end
if ~isfield(opts,'skipHeaderMod'), opts.skipHeaderMod = false; end
if ~isfield(opts,'fastNN'), opts.fastNN = false; end

seedFile = ''; seedNii = [];

[~, subPrefix] = fileparts(uivatdir);

% seedNamePart robust
seedNamePart = 'UNKNOWNSEEDS';
try
    if isfield(options,'lcm') && isfield(options.lcm,'seeds')
        s = options.lcm.seeds;
        if ischar(s) || isstring(s), seedNamePart = char(s);
        elseif iscell(s) && ~isempty(s), seedNamePart = char(s{1}); end
    end
catch
end

vatdir = fullfile(uivatdir, 'stimulations', 'MNI152NLin2009bAsym', seedNamePart);
if ~exist(vatdir,'dir')
    if opts.verbose, warning('vatdir does not exist: %s. Skipping subject.', vatdir); end
    return;
end

% model label
if ~isempty(modelLabel_global)
    modelLabel = modelLabel_global;
else
    stimParams = ea_regexpdir(vatdir,'stimparameters\.mat$',0);
    if isempty(stimParams)
        modelLabel = 'unknown';
    else
        try
            tmp = load(stimParams{1}, 'S');
            if isfield(tmp,'S') && isfield(tmp.S,'model')
                modelLabel = ea_simModel2Label(tmp.S.model);
            else
                modelLabel = 'unknown';
            end
        catch
            modelLabel = 'unknown';
        end
    end
end

seedFile = fullfile(vatdir, [subPrefix, '_sim-', vtaType, '_model-', modelLabel, '_seed-', modality, '.nii']);

% find hemi files
hemiSides = {'R','L'};
foundVTA = cell(1,2);
for i=1:2
    pat = [subPrefix, '_sim-', vtaType, '_model-', modelLabel, '_hemi-', hemiSides{i}, '\.nii$'];
    m = ea_regexpdir(vatdir, pat, 0);
    foundVTA{i} = '';
    if ~isempty(m), foundVTA{i} = m{1}; end
end
if all(cellfun(@isempty, foundVTA))
    if opts.verbose, fprintf('No VTA hemi for %s\n', subPrefix); end
    return;
end

% persistent reuseMap cache keyed by bbfile path (cross-subject reuse)
persistent reuseMapCache
if isempty(reuseMapCache)
    reuseMapCache = containers.Map('KeyType','char','ValueType','any');
end
bbfile = fullfile(ea_space,'bb.nii');
bbkey = bbfile;
if reuseMapCache.isKey(bbkey)
    reuseMap_local = reuseMapCache(bbkey);
else
    reuseMap_local = [];
end

% prefer spmfast
spmfast_ok = (exist('ea_conformspaceto_spmfast','file') == 2);

t_conform = 0; t_read = 0; t_sum = 0; t_write = 0;
niiList = {};
tmpNames = {}; % to collect tmp files used (for header template)

for sideIdx = 1:2
    vtaFile = foundVTA{sideIdx};
    if isempty(vtaFile), continue; end
    sidec = hemiSides{sideIdx};

    tmpName = fullfile(vatdir, ['tmp_', sidec, '_', subPrefix, '.nii']);
    tmpNames{end+1} = tmpName; %#ok<AGROW>

    useNN = strcmpi(vtaType,'binary') || opts.fastNN;

    t0 = tic;
    try
        if useNN
            [outfn, reuseMap_local] = nn_reslice_cached(bbfile, vtaFile, tmpName, reuseMap_local, ~opts.skipHeaderMod);
            tmpName = outfn;
        else
            if spmfast_ok
                reuseMap_local = ea_conformspaceto_spmfast(bbfile, vtaFile, dinterp, 0, tmpName, ~opts.skipHeaderMod, 0, reuseMap_local);
            else
                try
                    ea_conformspaceto(bbfile, vtaFile, dinterp, [], tmpName, ~opts.skipHeaderMod, 0);
                catch
                    copyfile(vtaFile, tmpName);
                    ea_conformspaceto(bbfile, tmpName, dinterp, [], '', ~opts.skipHeaderMod, 0);
                end
            end
        end
    catch ME
        warning('Reslice failed for %s: %s', vtaFile, ME.message);
        continue;
    end
    t_conform = t_conform + toc(t0);

    t1 = tic;
    try
        img = niftiread(tmpName);
    catch ME
        warning('niftiread failed for %s: %s', tmpName, ME.message);
        continue;
    end
    t_read = t_read + toc(t1);

    img = single(img);
    img(isnan(img)) = 0;

    niiStruct.img = img;
    niiStruct.fname = tmpName;
    niiList{end+1} = niiStruct; %#ok<AGROW>

    if ~opts.keepTmp
        try delete(tmpName); catch end
    end
end

% store cache back
try
    reuseMapCache(bbkey) = reuseMap_local;
catch
end

% combine
t2 = tic;
if isempty(niiList)
    if opts.verbose, fprintf('No resliced hemi loaded for %s\n', subPrefix); end
    return;
end
combined = niiList{1}.img;
for k = 2:numel(niiList)
    if ~isequal(size(combined), size(niiList{k}.img))
        error('VTA volumes for subject %s have mismatched sizes.', subPrefix);
    end
    combined = combined + niiList{k}.img;
end
t_sum = t_sum + toc(t2);

% --- build full headered NIfTI struct for output ---
% choose header template from tmpNames or fallback to bbfile
hdrTemplate = [];
cands = tmpNames;
cands{end+1} = bbfile;
for p = 1:numel(cands)
    cand = cands{p};
    try
        if exist('ea_load_untouch_nii','file') == 2
            hdrTemplate = ea_load_untouch_nii(cand); break;
        end
    catch
        hdrTemplate = [];
    end
    try
        if exist('ea_load_nii','file') == 2
            hdrTemplate = ea_load_nii(cand); break;
        end
    catch
        hdrTemplate = [];
    end
    try
        if exist('spm_vol','file') == 2
            V = spm_vol(cand);
            hdrTemplate = struct();
            hdrTemplate.hdr.dime = struct();
            hdrTemplate.mat = V.mat;
            hdrTemplate.fname = V.fname;
            hdrTemplate.hdr.dime.bitpix = V.dt(1);
            hdrTemplate.hdr.dime.datatype = V.dt(1);
            hdrTemplate.img = []; break;
        end
    catch
        hdrTemplate = [];
    end
    try
        info = niftiinfo(cand);
        hdrTemplate = struct();
        hdrTemplate.hdr.dime = struct();
        if isfield(info,'Transform') && isprop(info.Transform,'T')
            try hdrTemplate.mat = info.Transform.T; catch; hdrTemplate.mat = eye(4); end
        else
            hdrTemplate.mat = eye(4);
        end
        hdrTemplate.hdr.dime.bitpix = info.BitsPerPixel;
        hdrTemplate.hdr.dime.datatype = info.Datatype;
        hdrTemplate.img = []; break;
    catch
        hdrTemplate = [];
    end
end

if isempty(hdrTemplate)
    error('Unable to obtain header template (need spm or ea helpers or valid NIfTI files).');
end

outNii = hdrTemplate;
outNii.img = combined;
outNii.fname = seedFile;

% convenience fields
outNii.dim = size(outNii.img);
if isfield(outNii,'hdr') && isfield(outNii.hdr,'dime') && isfield(outNii.hdr.dime,'bitpix')
    outNii.dt = outNii.hdr.dime.bitpix;
else
    try
        Vtmp = spm_vol(cands{1});
        outNii.dt = Vtmp.dt;
        outNii.mat = Vtmp.mat;
    catch
        outNii.dt = [];
    end
end
if isfield(outNii,'mat') && ~isempty(outNii.mat)
    A = outNii.mat(1:3,1:3);
    outNii.voxsize = sqrt(sum(A.^2,1));
else
    outNii.voxsize = [];
end
if ~isfield(outNii,'hdr') || ~isfield(outNii.hdr,'dime')
    outNii.hdr.dime = struct('bitpix', [], 'datatype', [], 'scl_slope', 1);
end
if ~isfield(outNii.hdr.dime,'scl_slope'), outNii.hdr.dime.scl_slope = 1; end

% write if requested
if opts.saveToDisk
    t3 = tic;
    try
        % Try to write with header template via niftiwrite (preferred)
        try
            info = niftiinfo(cands{1});
            niftiwrite(single(outNii.img), outNii.fname, info, 'Compressed', false);
        catch
            if exist('ea_write_nii','file') == 2
                ea_write_nii(outNii);
            else
                niftiwrite(single(outNii.img), outNii.fname);
            end
        end
    catch ME
        warning('Failed to write seed file %s: %s', outNii.fname, ME.message);
    end
    t_write = t_write + toc(t3);
end

if opts.verbose
    fprintf('Subject %s timings (s): conform=%.3f, read=%.3f, sum=%.3f, write=%.3f, total~%.3f\n', ...
        subPrefix, t_conform, t_read, t_sum, t_write, t_conform+t_read+t_sum+t_write);
end

seedNii = outNii;
end

%% ---------------- Helper: NN reslice with cache ----------------
function [outfn, reuseMap] = nn_reslice_cached(spacefn, srcfn, outfn, reuseMap, headermod)
% Nearest-neighbour reslice with optional mapping cache.
if nargin < 5, headermod = true; end

Vref = spm_vol(spacefn);
Vsrc = spm_vol(srcfn);

% prepare mapping cache if needed
if isempty(reuseMap) || ~isfield(reuseMap,'spaceMat') || ~isequal(reuseMap.spaceMat, Vref.mat)
    reuseMap = compute_ref_world_grid(Vref);
    reuseMap.spaceMat = Vref.mat;
    reuseMap.refDim = Vref.dim;
end

refDim = reuseMap.refDim;
out_img = zeros(refDim, 'uint8'); % binary -> uint8

% load src image
srcImg = niftiread(srcfn);
srcSz = size(srcImg);
invSrcMat = inv(Vsrc.mat);

% slice-by-slice mapping
for z = 1:refDim(3)
    world1 = reuseMap.y1_world{z};
    world2 = reuseMap.y2_world{z};
    world3 = reuseMap.y3_world{z};
    N = numel(world1);
    ijk_world = [world1(:)'; world2(:)'; world3(:)'; ones(1,N)];
    src_coords = invSrcMat * ijk_world;
    xi = round(src_coords(1,:));
    yi = round(src_coords(2,:));
    zi = round(src_coords(3,:));
    valid = xi >= 1 & xi <= srcSz(1) & yi >= 1 & yi <= srcSz(2) & zi >= 1 & zi <= srcSz(3);
    out_flat = zeros(N,1,'uint8');
    if any(valid)
        lin_idx = sub2ind(srcSz, xi(valid), yi(valid), zi(valid));
        tmpVals = srcImg(lin_idx);
        if ~islogical(tmpVals)
            tmpVals = tmpVals ~= 0;
        end
        out_flat(valid) = uint8(tmpVals);
    end
    out_img(:,:,z) = reshape(out_flat, refDim(1), refDim(2));
end

% write outfn using space header
try
    info = niftiinfo(spacefn);
    niftiwrite(out_img, outfn, info, 'Compressed', false);
catch
    Vout = Vref;
    Vout.fname = outfn;
    spm_write_vol(Vout, double(out_img));
end

% optional header sync (best-effort)
if headermod
    try
        sp_hdr = ea_load_untouch_nii(spacefn);
        tr = ea_load_untouch_nii(outfn);
        sp_hdr.img = cast(tr.img, class(sp_hdr.img));
        sp_hdr.hdr.dime.bitpix = tr.hdr.dime.bitpix;
        sp_hdr.hdr.dime.scl_slope = tr.hdr.dime.scl_slope;
        sp_hdr.hdr.dime.datatype = tr.hdr.dime.datatype;
        ea_save_untouch_nii(sp_hdr, outfn);
    catch
        % ignore
    end
end
end

function reuseMap = compute_ref_world_grid(Vref)
% Compute reference world coords per slice and cache
refDim = Vref.dim;
x1 = repmat((1:refDim(1))',1,refDim(2));
x2 = repmat(1:refDim(2),refDim(1),1);
nSlices = refDim(3);
reuseMap.refDim = refDim;
reuseMap.y1_world = cell(nSlices,1);
reuseMap.y2_world = cell(nSlices,1);
reuseMap.y3_world = cell(nSlices,1);
for z = 1:nSlices
    ijk = [x1(:)'; x2(:)'; repmat(z,1,numel(x1)); ones(1,numel(x1))];
    world = Vref.mat * ijk; % 4 x N
    reuseMap.y1_world{z} = reshape(world(1,:), refDim(1), refDim(2));
    reuseMap.y2_world{z} = reshape(world(2,:), refDim(1), refDim(2));
    reuseMap.y3_world{z} = reshape(world(3,:), refDim(1), refDim(2));
end
end
