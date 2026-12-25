
%% =========================================================
%  Batch anonymization and resaving of MAT files
%  Output: data1
% ==========================================================

clear; clc;

% 1. Paths
input_dir = 'E:\hyperdata2023\data';
output_dir = 'E:\hyperdata2023\data_for_upload\data';

if ~exist(output_dir, 'dir')
    mkdir(output_dir);
end

excel_file = fullfile(input_dir, 'behaviordata.xlsx');

% 2. Read anonymization mapping
T = readtable(excel_file, 'Sheet', 'all data');

original_ids = unique(T.subnum_full, 'stable');
original_ids = original_ids(~ismissing(original_ids));

% Note: This assumes original filenames contain the
% original subnum_full identifier.
new_ids = compose('S%03d', 1:numel(original_ids));

% Build mapping table
mapping = table(original_ids, new_ids', ...
    'VariableNames', {'OriginalID', 'NewID'});

disp(mapping);

% 3. Find MAT files
mat_files = dir(fullfile(input_dir, '*.mat'));

% 4. Process each MAT file
for i = 53:54

    old_name = mat_files(i).name;
    old_path = fullfile(input_dir, old_name);

    fprintf('\nProcessing: %s\n', old_name);

    % Identify participant ID from filename
    matched = false;

    for j = 1:height(mapping)

        old_id = string(mapping.OriginalID(j));

        if contains(string(old_name), old_id)

            new_id = mapping.NewID(j);

            % Replace original ID in filename
            new_name = strrep(old_name, ...
                char(old_id), char(new_id));

            matched = true;
            break;
        end
    end

    if ~matched
        warning('Cannot identify participant: %s', old_name);
        continue;
    end

    % Load original MAT file
    S = load(old_path);

    % 5. Save with new filename
    new_path = fullfile(output_dir, new_name);

    save(new_path, '-struct', 'S', '-v7.3');

    fprintf('Saved: %s\n', new_name);

end

disp('================================');
disp('MAT file anonymization completed.');
disp('================================');
