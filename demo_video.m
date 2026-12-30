function varargout = demo_video(choice,fileName,limit)
% Run TTKA on one grayscale video and evaluate the recovery.
if nargin < 1, choice = 'b'; end
if nargin < 2, fileName = 'stefan_40.mat'; end
root = fileparts(mfilename('fullpath'));
oldPath = path;
oldState = rng;
restorePath = onCleanup(@() path(oldPath));
restoreState = onCleanup(@() rng(oldState));
addpath(fullfile(root,'lib'));

rng(42,'twister');
file = fullfile(root,'dataset',fileName);
data = load(file,'WW');
ref = double(data.WW(:,:,1:40));
ref = ref/max(abs(ref(:)));
% Add impulse noise before Gaussian noise, then sample individual entries.
noisy = imnoise(ref,'salt & pepper',0.2)+sqrt(0.005)*randn(size(ref));
Omega = false(size(ref));
Omega(randperm(numel(ref),round(0.70*numel(ref)))) = true;
opts = struct('gamma',0.002,'mu1',0.008,'mu2',0.03,'beta',0.006, ...
    'factor_m',[64 2 2],'factor_n',[2 64 2]);
G = noisy .* Omega;
opts.rho = 1e-5;
opts.lambda = 500;
opts.kl = 20;
opts.epsilon = 1e-4;
opts.tol = 1e-2;
opts.maxIter = 100;
opts.funchoice = choice;
opts.video = true;
if nargin >= 3, opts.maxIter = limit; end
out = TTKA(G,Omega,opts);
X = out.X;
iterations = out.iter;
% Both original video drivers clip before computing the scores.
X = min(1,max(0,X));
scores = evaluate_result(ref,X,true);
scores.iterations = iterations;
fprintf('TTKA video | %s | observed %.2f%% | %d iterations | RSE %.6f | PSNR %.5f dB | SSIM %.5f\n', ...
    fileName,100*mean(Omega(:)),iterations,scores.rse,scores.psnr,scores.ssim);
if nargout == 0
    figure('Name','TTKA video');
    images = {ref,G,X};
    labels = {'Reference','Observed','TTKA'};
    for j = 1:3
        subplot(1,3,j);
        frame = images{j};
        frame = repmat(frame(:,:,20),[1 1 3]);
        image(min(1,max(0,frame)));
        axis image off
        title(labels{j});
    end
else
    outputs = {X,scores,G,Omega};
    varargout = outputs(1:nargout);
end
end
