% Export some files for timing of glmmTMB
workDir = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/exp005_randCov_same_FSE';
outDir  = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/exp005_randCov_same_FSE/glmmTMB';

if not(exist(outDir, 'dir'))
    mkdir(outDir);
end

% Only work with nyVars == 1
listFldrs = dir(fullfile(workDir, '*nyVars-00001'));

for fldrs = 1:length(listFldrs)

    % Make a list of repeats
    listReps = dir(fullfile(workDir, listFldrs(fldrs).name, 'rep*_file_X.mat'));

    for repeats = 1:length(listReps)
        % Make output directory
        tmpOutDir = fullfile(outDir, listFldrs(fldrs).name);
        if not(exist(tmpOutDir, 'dir'))
            mkdir(tmpOutDir);
        end

        % Get and save X
        load(fullfile(listReps(repeats).folder, listReps(repeats).name));
        save(fullfile(tmpOutDir, listReps(repeats).name), 'iid', 'eid', 'agevec', 'fid', 'X', 'colnames');
        clear iid eid fid agevec X
       
        % Get and save ymat
        load(fullfile(listReps(repeats).folder, strrep(listReps(repeats).name, '_file_X.mat', '_file_ymat.mat')));
        save(fullfile(tmpOutDir, strrep(listReps(repeats).name, '_file_X.mat', '_file_ymat.mat')), 'iid', 'eid', 'ymat');
        clear iid eid ymat
    end
end