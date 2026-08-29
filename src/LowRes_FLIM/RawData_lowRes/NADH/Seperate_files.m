clear all
% % Choose folder

% folder = 'C:\Users\';
folder = pwd;

% % Get all files with .extension

extension = '.tiff';

% % Seperate using 'delimiter' (case sensitive)

delimiter = '_FLIM_';



% Only keep files with 'delimiter' in name
image_list = dir([ folder, '/*',extension]);
counter = 0;
for i=1:length(image_list)
    if ~contains(image_list(i-counter).name,delimiter)
        image_list(i-counter) = [];
        counter = counter + 1;
    end
end
% Check if no files found
if isempty(image_list)
    'No files found'
end
%Split name
for i=1:length(image_list)
all_names{i,1} = strsplit(image_list(i).name,delimiter);
end
%Check if error, create folders and move files
for i=1:length(image_list)
    if isequal(all_names{i,1}(1),"") || isequal(all_names{i,1}{2},extension)
        ['Issue with name of file : ' image_list(i).folder,'/', image_list(i).name]
        continue
    end
    if not(exist([folder,'/',all_names{i,1}{1},'/']))
        mkdir([folder,'/',all_names{i,1}{1}])
    end
    movefile([folder,'/',all_names{i,1}{1},delimiter,all_names{i,1}{2}], [folder,'/',all_names{i,1}{1},'/',all_names{i,1}{1},'_',all_names{i,1}{2}])
end
