function  correlation_Coefficient = getSpatialCorrelation(nii_file1,nii_file2)
% Load nii data (SPM)
nii1 = spm_vol(nii_file1);
nii2 = spm_vol(nii_file2);

data1 = spm_read_vols(nii1);
data2 = spm_read_vols(nii2);

% Check that the two data dimensions match
if ~isequal(size(data1), size(data2))
    error('The two nii files have different dimensions; cannot compute correlation.');
end

% Flatten data to 1D and remove NaN and Inf
data1 = data1(:);
data2 = data2(:);

valid_mask = isfinite(data1) & isfinite(data2);
data1_clean = data1(valid_mask);
data2_clean = data2(valid_mask);

% Compute Pearson correlation coefficient
correlation_Coefficient = corr(data1_clean, data2_clean, 'type', 'Pearson');
end