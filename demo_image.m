function varargout = demo_image(choice,fileName,limit)
% Run TTKA on one RGB image and evaluate the recovery.
if nargin < 1, choice = 'b'; end
if nargin < 2, fileName = 'desert.mat'; end
root = fileparts(mfilename('fullpath'));
oldPath = path;
oldState = rng;
restorePath = onCleanup(@() path(oldPath));
restoreState = onCleanup(@() rng(oldState));
addpath(fullfile(root,'lib'));

rng(42,'twister');
file = fullfile(root,'dataset',fileName);
data = load(file,'WW');
ref = double(data.WW)/255;
% Add impulse noise before Gaussian noise, then sample individual entries.
noisy = imnoise(ref,'salt & pepper',0.2)+sqrt(0.005)*randn(size(ref));
Omega = false(size(ref));
Omega(randperm(numel(ref),round(0.60*numel(ref)))) = true;
opts = struct('gamma',0.0014,'mu1',0.023,'mu2',0.014,'beta',0.007, ...
    'factor_m',[4 8 4 2],'factor_n',[8 4 4 2]);
G = noisy .* Omega;
opts.rho = 1e-5;
opts.lambda = 500;
opts.kl = 20;
opts.epsilon = 1e-4;
opts.tol = 1e-2;
opts.maxIter = 100;
opts.funchoice = choice;
opts.video = false;
if nargin >= 3, opts.maxIter = limit; end
out = TTKA(G,Omega,opts);
X = out.X;
iterations = out.iter;
scores = evaluate_result(ref,X,false);
scores.iterations = iterations;
fprintf('TTKA image | %s | observed %.2f%% | %d iterations | RSE %.6f | PSNR %.5f dB\n', ...
    fileName,100*mean(Omega(:)),iterations,scores.rse,scores.psnr);
if nargout == 0
    figure('Name','TTKA image');
    images = {ref,G,X};
    labels = {'Reference','Observed','TTKA'};
    for j = 1:3
        subplot(1,3,j);
        frame = images{j};
        image(min(1,max(0,frame)));
        axis image off
        title(labels{j});
    end
else
    outputs = {X,scores,G,Omega};
    varargout = outputs(1:nargout);
end
end
