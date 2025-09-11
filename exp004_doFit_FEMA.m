function exp004_doFit_FEMA(inDir, basename, writeLoc)
file_X    = fullfile(inDir, [basename, '_file_X.mat']);
file_ymat = fullfile(inDir, [basename, '_file_ymat.mat']);

load(file_X, 'X', 'iid', 'eid', 'fid', 'agevec');
load(file_ymat, 'ymat');
niter = 1;
nbins = 20;
[~, ~, ~, logpmat_us, ~, ~] = FEMA_fit(X, iid, eid, fid, agevec, ymat, niter, [], nbins, [], 'CovType', 'unstructured', 'RandomEffects', {'F', 'S', 'E'}, 'SingleOrDouble', 'double');
[~, ~, ~, logpmat_cs, ~, ~] = FEMA_fit(X, iid, eid, fid, agevec, ymat, niter, [], nbins, [], 'CovType', 'analytical', 'RandomEffects', {'F', 'S', 'E'}, 'SingleOrDouble', 'double');
save(fullfile(writeLoc, ['FEMA_actual-', basename, '.mat']), 'logpmat_us', 'logpmat_cs');
end