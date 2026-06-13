% clear all;
% % initialize 8464 head models
% headModel_array = cell(8464,2);
% load('results_99.mat');
% headModel_array(1:99,:) = headModel(1:99,:);
% 
% load('results100_384.mat');
% headModel_array(100:384,:) = headModel(100:384,:);
% 
% load('results385_1771.mat');
% headModel_array(385:1771,:) = headModel(385:1771,:);
% 
% load('results1772_3846.mat');
% headModel_array(1772:3846,:) = headModel(1772:3846,:);
% 
% load('results3847_4000.mat');
% headModel_array(3847:4000,:) = headModel(3847:4000,:);
% 
% load('results4001_4462.mat');
% headModel_array(4001:4462,:) = headModel(4001:4462,:);
% 
% load('results4463_5283.mat');
% headModel_array(4463:5283,:) = headModel(4463:5283,:);
% 
% load('results5284_7550.mat');
% headModel_array(5284:7550,:) = headModel(5284:7550,:);
% 
% load('results7551_8464.mat');
% headModel_array(7551:8464,:) = headModel(7551:8464,:);
% 
% save('headModel_array.mat','headModel_array','-v7.3');
% disp('headModel_array save sucess');

% headModel_lowwer4V = cell(8464,2);
% 
% load('results_1327.mat');
% headModel_lowwer4V(1:1327,:) = headModel(1:1327,:);
% 
% load('results_1328_8464.mat');
% headModel_lowwer4V(1328:8464,:) = headModel(1328:8464,:);

% save('headModel_lowwer4V.mat','headModel_lowwer4V','-v7.3');
% disp('headModel_lowwer4V save sucess');

headModel_common = cell(8464,2,2);
% load('headModel_lowwer4V.mat');
headModel_common(:,:,1) = headModel_lowwer4V;

load('headModel_beyond4V.mat');
headModel_common(:,:,2) = headModel_array;

save('headModel_common.mat','headModel_common','-v7.3');


