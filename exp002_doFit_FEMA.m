function exp002_doFit_FEMA(inDir, basename, writeLoc)
file_X    = fullfile(inDir, [basename, '_file_X.mat']);
file_ymat = fullfile(inDir, [basename, '_file_ymat.mat']);

load(file_X, 'X', 'iid', 'eid', 'fid', 'agevec');
load(file_ymat, 'ymat');
niter = 1;
nbins = 20;
tInit = tic;
[beta_hat, beta_se, zmat, logpmat, sig2tvec, sig2mat] =       ...
 FEMA_fit(X, iid, eid, fid, agevec, ymat, niter, [], nbins, [], 'CovType', 'unstructured', 'RandomEffects', {'F', 'S', 'E'}, 'SingleOrDouble', 'double');
elapsed = toc(tInit);
save(fullfile(writeLoc, ['FEMA_actual-', basename, '.mat']), 'beta_hat', 'beta_se', 'zmat', 'logpmat', 'sig2mat', 'sig2tvec', 'elapsed');
end