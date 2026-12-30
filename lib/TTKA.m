function Out=TTKA(G,Omega,opts)
% Recover a clean tensor and sparse corruption by weighted ket TT minimization.
timer = tic;
if ~isfield(opts,'funchoice'), opts.funchoice = 'b'; end
if ~isfield(opts,'video'), opts.video = false; end
minimum = 10;
if opts.video, minimum = 5; end
assert(islogical(Omega) && isequal(size(G),size(Omega)) && any(Omega(:)));
assert(prod(opts.factor_m)==size(G,2) && prod(opts.factor_n)==size(G,1));
% Penalize spatial differences independently in each channel or frame.
normG = norm(G(:));dim = size(G);
mu1 = opts.mu1; mu2 = opts.mu2;gamma=opts.gamma;
beta=opts.beta;lambda = opts.lambda;kl=opts.kl;
factor_m=opts.factor_m;factor_n=opts.factor_n;
epsilon = opts.epsilon;maxIter = opts.maxIter;
rho=opts.rho;tol = opts.tol;
H=diff(eye(dim(1)));
K=diff(eye(dim(2)));
Y = zeros(dim);
Y(Omega) = G(Omega);
Nway=[factor_m.*factor_n,dim(3)];
N=length(Nway);
X=rand(dim);S=rand(dim);W=zeros(dim);Q=zeros(dim);T=zeros(dim);
Xka = KA_high_order(X,opts);
ZkM=cell(1,N-1);Mk=cell(1,N-1);
Zk=cell(1,N-1);Mkm=cell(1,N-1);

for i=1:N-1
    ZkM{i}=unfold_tt(Xka,i,Nway);
    dims=size(ZkM{i});
    Zk{i}=Y;
    Mkm{i}=zeros(dims);
    Mk{i}=zeros(dim);
end
for k=1:maxIter
    % Alternate the smooth copy and signal around the observation projection.
  for ii=1:dim(3)
       W(:,:,ii)=(beta*X(:,:,ii)+T(:,:,ii))...
           /((beta+rho)*eye(dim(2))+mu2*K'*K);
  end
    X_last=X;
    for ii = 1:dim(3)
        Zkmsum=zeros(dim(1),dim(2));
        for kk=1:N-1
           temp1=Zk{kk};
           temp2=Mk{kk};
           Zkmsum=Zkmsum+beta*temp1(:,:,ii)-temp2(:,:,ii);
        end
        X(:,:,ii) = (((N+1)*beta+rho)*eye(dim(1))+ mu1*H'*H)...
           \(beta.*(Y(:,:,ii)-S(:,:,ii)-Q(:,:,ii)/beta)...
           +beta*W(:,:,ii)-T(:,:,ii)+Zkmsum);
    end
    % Enforce data fidelity only at sampled entries.
    Y=X+S+Q/beta;
    Y(Omega)=G(Omega);
    for ii = 1:dim(3)
        Zkmsum=zeros(dim(1),dim(2));
        for kk=1:N-1
           temp1=Zk{kk};
           temp2=Mk{kk};
           Zkmsum=Zkmsum+beta*temp1(:,:,ii)-temp2(:,:,ii);
        end
        X(:,:,ii) = (((N+1)*beta+rho)*eye(dim(1))+ mu1*H'*H)...
           \(beta.*(Y(:,:,ii)-S(:,:,ii)-Q(:,:,ii)/beta)...
           +beta*W(:,:,ii)-T(:,:,ii)+Zkmsum);
    end
    Xka=KA_high_order(X,opts);
   for ii=1:dim(3)
       W(:,:,ii)=(beta*X(:,:,ii)+T(:,:,ii))...
           /((beta+rho)*eye(dim(2))+mu2*K'*K);
   end
   y=zeros(N-1,1);
     for ii=1:N-1
         tempa{ii}=unfold_tt(Xka,ii,Nway);
     end
     % Adapt TT weights only during the initial iterations.
     if k<=kl
        for ii=1:N-1
            sigmas=svd(tempa{ii},'econ');
            y(ii)=sum(Laplace_fun(sigmas,epsilon,opts.funchoice));
        end
            alpha = solve_alpha(-y,lambda);
     end
   for ii=1:N-1
       temps=tempa{ii}+Mkm{ii}/beta;
       [U,Sigm,V]= svd(temps,'econ');
       s=svd(ZkM{ii},'econ');
       % Linearize the same surrogate at the preceding singular values.
       [~,weights] = Laplace_fun(s,epsilon,opts.funchoice);
       y1 = diag(Sigm)-weights/(beta/alpha(ii));
       Sigmass=max(y1,0);
       ZkM{ii}=U*diag(Sigmass)*V';
       temp=refold_tt(ZkM{ii},ii,Nway);
       Zk{ii}=inv_KA_lower_order(temp,opts);
   end
   % Separate sparse outliers and update the dual variables.
   S_last=S;
   S=sign(Y-X-Q/beta).*(max(abs(Y-X-Q/beta)-gamma/beta,0));
   Q=Q+beta.*(X+S-Y);
   T=T+beta.*(X-W);
    for ii=1:N-1
       Mk{ii}=Mk{ii}+beta*(X-Zk{ii});
       tempv=KA_high_order(Mk{ii},opts);
       Mkm{ii}=unfold_tt(tempv,ii,Nway);
    end
   chX(k)=norm(X(:)-X_last(:),inf);
   chS(k)=norm(S(:)-S_last(:),inf);
   dY=X+S-Y;
   cherror(k)=max([chX(k),chS(k),max(abs(dY(:)))]);

   if (chX(k) < tol && k >= minimum) || k == maxIter
      break;
   end
end
tt=toc(timer);
    Out.X=X;
    Out.S=S;
    Out.Y=Y;
    Out.iter=k;
    Out.rel_err = norm(X(:)+S(:)-G(:))/normG;
    Out.time=tt;
    Out.rho=rho;
    Out.err=[chX(:),chS(:),cherror(:)];
    Out.alpha=alpha;
end

function KA_A=KA_high_order(A,opts)
% Interleave column and row factors for ket augmentation.
factor_m=opts.factor_m;
factor_n=opts.factor_n;
num_m=length(factor_m);
num_n=length(factor_n);
p=size(A,3);
A1=reshape(permute(A,[2 1 3])...
    ,[factor_m,factor_n,p]);
order=[];
order(1:2:2*num_m)=1:num_m;
order(2:2:2*num_n)=num_m+1:num_m+num_n;
order=[order length(order)+1];
A2=permute(A1,order);
KA_A=reshape(A2,[factor_m.*factor_n,p]);
end

function INV_A=inv_KA_lower_order(KA_A,opts)
% Invert ket augmentation to recover the original three modes.
factor_m=opts.factor_m;
factor_n=opts.factor_n;
num_m=length(factor_m);
num_n=length(factor_n);
p=size(KA_A,num_m+1);
order1=[];
order1(1:2:2*length(factor_m))=factor_m;
order1(2:2:2*length(factor_n))=factor_n;
Temp1=reshape(KA_A,[order1,p]);
Temp2=permute(Temp1,[1:2:2*length(factor_m)...
    ,2:2:2*length(factor_n),num_m+num_n+1]);
Temp3=reshape(Temp2,[prod(factor_n),prod(factor_m),p]);
INV_A=permute(Temp3,[2 1 3]);
end

function Xunfold=unfold_tt(X,mode,dim)
% Combine the first mode dimensions into the TT row index.
    N = size(X);
orderX = size(N,2);
if mode == 1
    dim2 = prod(N(2:orderX));
    Xunfold = reshape(X,N(1), dim2);
else
    dim1 = prod(N(1:mode));
    dim2 = prod(N((mode+1):orderX));
    Xunfold = reshape(X, dim1, dim2);
end
end

function X = refold_tt(Xunfold, mode, N)
% Restore ket dimensions after a TT matrix update.
orderX = size(N,2);
if mode == 1
    X=reshape(Xunfold, N);
else
    if mode == orderX
        X=reshape(Xunfold', N);
    else
        perm = [1:mode,  (mode+1):orderX];
        resh = [N(1:mode), N((mode+1):orderX)];
        X=permute(reshape(Xunfold, resh), perm);
    end
end
end

function alpha=solve_alpha(y,lambda)
% Recover the original adaptive weights for the TT splits.
[yy,pos]=sort(y);
mu = 2*lambda+yy(1);
l=1;
% Preserve the legacy active-set loop and permutation for reproducibility.
while l==1
    if mu<=yy(l+1) && mu>yy(l)
        break;
    end
    l=l+1;
    mu = (2*lambda+sum(yy(1:l)))/l;
end
for i=1:length(y)
    if i<=l
        alpha(i)=(mu-yy(i))/(2*lambda);
    else
        alpha(i)=0;
    end
end
alpha = alpha(pos);
end
