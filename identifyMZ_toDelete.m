%% Get pihatmat
dirData = '/ess/p697/cluster/users/parekh/2025-08-20_FEMA_compiled/data_MoBa';
grmInfo = load(fullfile(dirData, 'GRMData_FEMA.mat'));

% Read binary file
fid      = fopen(fullfile(dirData, 'GRMData_FEMA.dat'), 'r');
pihatmat = fread(fid, [length(grmInfo.uqObservations) length(grmInfo.uqObservations)], 'double');
fclose(fid);

% Make pihatmat full matrix
pihatmat = pihatmat + pihatmat.';

% Make diagonal equal to 1
tmp = size(pihatmat,1);
pihatmat(1:1+tmp:tmp*tmp) = 1;

% Convert to single
pihatmat = single(pihatmat);

%% Identify monozygotic twins
temp  = find(tril(pihatmat, -1) > 0.65);
[r,c] = ind2sub(size(pihatmat), temp);

%% Create twin pairs
twinList = [grmInfo.uqObservations(r), grmInfo.uqObservations(c)];

%% Randomly choose which twin to ignore
rng(20250826, 'twister');
toDel      = randi(2,length(twinList),1);
deleteList = cell(length(twinList),1);
for ii = 1:length(twinList)
    deleteList{ii,1} = twinList{ii,toDel(ii)};
end

%% Write out participants to ignore
writetable(cell2table(deleteList, 'VariableNames', {'toDelete'}), fullfile(dirData, 'monoList_toDelete.txt'));