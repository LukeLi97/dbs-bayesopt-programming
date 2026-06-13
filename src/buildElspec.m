function options = buildElspec(options)
% BUILDELSPEC simplifies and centralizes elspec field setup (call at the start of the main program)
% Inputs:
%   options - struct (must contain options.elmodel)
% Outputs:
%   options - with options.elspec added/updated

if ~isfield(options,'elmodel')
    error('options.elmodel is required');
end
elmodel = options.elmodel;

elspec = struct();
elspec.elmodel = elmodel;
elspec.matfname = 'boston_vercise';
elspec.lead_diameter = 1.3;
elspec.lead_color = 0.7;
elspec.contact_length = 1.5;
elspec.contact_diameter = 1.3;
elspec.contact_color = 0.3;
elspec.tip_diameter = 1.3;
elspec.tip_color = 0.7;
elspec.tip_length = 1.1;
elspec.contact_spacing = 0.5;
elspec.numel = 8;
elspec.tipiscontact = 0;
% contactnames must match numel; order is customizable
elspec.contactnames = {'K9 (R)','K10 (R)','K11 (R)','K12 (R)','K13 (R)','K14 (R)','K15 (R)','K16 (R)', ...
                       'K1 (L)','K2 (L)','K3 (L)','K4 (L)','K5 (L)','K6 (L)','K7 (L)','K8 (L)'};
elspec.isdirected = 0;
% etagenames: first half R, second half L (consistent with the original logic)
half = length(elspec.contactnames)/2;
elspec.etagenames{1} = elspec.contactnames(1:half);
elspec.etagenames{2} = elspec.contactnames(half+1:end);
elspec.etageidx = num2cell(1:elspec.numel);
elspec.forstimulation = 1;

% eldist derived field
if ~isfield(elspec,'eldist') && numel(elspec.contact_spacing)>1
    elspec.eldist = elspec.contact_spacing(2) + elspec.contact_length;
elseif ~isfield(elspec,'eldist')
    elspec.eldist = elspec.contact_spacing + elspec.contact_length;
end

options.elspec = elspec;
end
