function scores = evaluate_result(ref,X,isVideo)
% Pool every scalar entry before taking the logarithm, with unit peak.
delta = ref-X;
scores.rse = norm(delta(:))/norm(ref(:));
scores.psnr = 10*log10(1/mean(delta(:).^2));
if ~isVideo
    return
end

% Valid 11-by-11 Gaussian windows on each channel, dynamic range 1.
[x,y] = meshgrid(-5:5);
kernel = exp(-(x.^2+y.^2)/(2*1.5^2));
kernel = kernel/sum(kernel(:));
average = @(a) conv2(a,kernel,'valid');
values = zeros(1,size(ref,3));
for c = 1:size(ref,3)
    a = ref(:,:,c);
    b = X(:,:,c);
    u = average(a);
    v = average(b);
    covariance = average(a.*b)-u.*v;
    varianceSum = average(a.^2)-u.^2 + average(b.^2)-v.^2;
    map = ((2*u.*v+0.01^2).*(2*covariance+0.03^2)) ./ ...
          ((u.^2+v.^2+0.01^2).*(varianceSum+0.03^2));
    values(c) = mean(map(:));
end
scores.ssim = mean(values);
end
