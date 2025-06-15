function res = recon_loraks(k_loraks,csm,z,args)

% -------------------------------------------------------------------------
% args
% -------------------------------------------------------------------------

% for loraks
LORAKS_type     = args.LORAKS_type;
R_LORAKS        = args.R_LORAKS;
rank            = args.rank;
lambda          = args.lambda;
tol_loraks      = args.tol_loraks;
max_iter        = args.max_iter;
verbose         = args.verbose;

Niter           = args.Niter;
tol_cg          = args.tol_cg;

% -------------------------------------------------------------------------
% prepare
% -------------------------------------------------------------------------

[nx,ny,num_chan,ns] = size(k_loraks);

[in1,in2] = meshgrid(-R_LORAKS:R_LORAKS,-R_LORAKS:R_LORAKS);
idx = find(in1.^2+in2.^2<=R_LORAKS^2);
patchSize = numel(idx);

coil_sens = repmat(csm,[1,1,1,ns]);
coil_sens = permute(coil_sens,[1 2 4 3]);

% some operator
% sense forward and backward
k_mask  = k_loraks~=0;
A       = @(x) sense_forward(x,csm,k_mask);
At      = @(x) sense_backward(x,csm,k_mask);
AtA     = @(x) At(A(x));
Ahd     = At(k_loraks);

B = @(x) ft2(coil_sens.*repmat(x,[1 1 1 num_chan])); % SENSE encoding
Bh = @(x)  sum(conj(coil_sens).*ift2(x),4); % Adjoint of SENSE encoding

P_M = @(x) LORAKS_operators(x,nx,ny,ns*num_chan,R_LORAKS,LORAKS_type,[]);
Ph_M = @(x) LORAKS_operators(x,nx,ny,ns*num_chan,R_LORAKS,-LORAKS_type,[]);

N1 = nx;
N2 = ny;
Nc = num_chan*ns;

ZD = @(x) padarray(reshape(x,[N1 N2 Nc]),[2*R_LORAKS, 2*R_LORAKS], 'post');
ZD_H = @(x) x(1:N1,1:N2,:,:);


% -------------------------------------------------------------------------
% prepare
% -------------------------------------------------------------------------

for iter = 1:max_iter
    
    z_cur = z;
    pz = B(z);
    MM = P_M(pz);
    l = sum(MM,1);
    l = find(abs(l)>0);
    MM = MM(:,l);
    
    Um = svd_left(MM);
    nmm = Um(:,rank+1:end)'; % null space
    Bhr = 0;
    
    if LORAKS_type == 1 % S
        
        nf = size(nmm,1);
        nmm = reshape(nmm,[nf, patchSize, 2*Nc]);
        nss_h = reshape(nmm(:,:,1:2:end)+1j*nmm(:,:,2:2:end),[nf, patchSize*Nc]);
        Nis = filtfilt(nss_h,'C',N1,N2,Nc,R_LORAKS);
        Nis2 = filtfilt(nss_h,'S',N1,N2,Nc,R_LORAKS);
        
        L1 = @(x) ZD_H(ifft2(squeeze(sum(Nis.*repmat(fft2(ZD(B(x))),[1 1 1 Nc]),3))));
        L2 = @(x) ZD_H(ifft2(squeeze(sum(Nis2.*repmat(conj(fft2(ZD(B(x)))),[1 1 1 Nc]),3))));
        LhL = @(x) 2*Bh(reshape(L1(x)-L2(x),[nx ny ns num_chan]));
        
    end
    
    % data fitting
    M = @(x) AtA(x) + lambda*LhL(x);
    % [z,~] = pcg(M, Ahd + lambda*Bhr);
    z = CG_Recon(M,Ahd+lambda*Bhr,Niter,tol_cg,verbose);
    
    t = (norm(z_cur(:)-z(:))/norm(z(:)));
    
    % display the status
    if ~rem(iter,1) && verbose
        disp(['iter ' num2str(iter) ', relative change in solution: ' num2str(t)]);
    end
    
    % check for convergence
    if t < tol_loraks
        disp('Convergence tolerance met: change in solution is small');
        break;
    end
    
end

res = z;

end


%% inner function

function res = sense_forward(img,coil_sens,k_mask)

    [Nx,Ny,Rseg]    = size(img);
    num_chan        = size(coil_sens,3);
    img_coils   = repmat(reshape(img,[Nx,Ny,1,Rseg]),[1,1,num_chan,1]).*...
                    repmat(coil_sens,[1,1,1,Rseg]);
    res         = fft2call(img_coils).*k_mask;

end

function res = sense_backward(kspace,coil_sens,k_mask)

    Rseg        = size(kspace,4);
    img_coils   = ifft2call(kspace.*k_mask);
    res         = sq(sum(img_coils.*conj(repmat(coil_sens,[1,1,1,Rseg])),3));

end

