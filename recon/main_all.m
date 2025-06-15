% A demo script for msDPG and DPS reconstruction

% -------------------------------------------------------------------------
%% load data
% -------------------------------------------------------------------------

clearvars, clc, close all
addpath(genpath('./utils'))

load data_demo.mat

[Nx,Ny,Ncc,Nslice,Ndir] = size(raw_cc);
ky1 = find(raw_cc(1,:,1,1,1)~=0,1);
cNy = size(calib_mean_cc,2);


% -------------------------------------------------------------------------
%% calculate sensitivity maps
% -------------------------------------------------------------------------

disp('-------------------------------------------------------------------')
disp('Calculating sensitivity maps: Start')

receive = zeros(Nx,Ny,Ncc,Nslice);

n_acs = 30;
kernel_size = [7,7];
eigThresh_k = 0.03;
eigThresh_im = 0.6;

for s = 1:Nslice
    % use gre calib for ssmaps
    kcalib = crop(calib_gre_cc(:,:,:,s),[n_acs,n_acs,Ncc]);

    disp(['SENSE calibrating for slice ',int2str(s)])
    [kernel,S] = dat2Kernel(kcalib,kernel_size);
    idx = find(S >= S(1)*eigThresh_k, 1, 'last' );
    [M,W] = kernelEig(kernel(:,:,:,1:idx),[Nx,Ny]);
    maps = M(:,:,:,end).*repmat(W(:,:,end)>eigThresh_im,[1,1,Ncc]);
    % mask = bwareaopen(abs(maps(:,:,1))>0,50);
    receive(:,:,:,s) = maps;
end

clear calib_for_ssmap

disp('Calculating sensitivity maps: Done')

% -------------------------------------------------------------------------
%% dpg calibration
% -------------------------------------------------------------------------

close all
disp('-------------------------------------------------------------------')
disp('DPG calibration: Start')

% calibrate for dpg
% whether use lpc
k_calib = permute(calib_mean_cc,[2,1,3,4,5]);
kernels = cell(1,Nslice);

acs_size = 30;
acs = round(cNy/2-acs_size/2:cNy/2+acs_size/2);
kin = cell(Nslice,1);

k_pos = k_calib(:,:,:,:,1);
k_neg = k_calib(:,:,:,:,2);

for s = 1:Nslice
    disp(['DPG calibrating for slice ',int2str(s)])
    A = k_pos(:,:,:,s);
    B = k_neg(:,:,:,s);
    C = ifi(phzshift(fif(A),fif(B),{'nofft'}));

    kin{s} = {A,B,C};
    [~,~,N] = dpg_cal(size(C),kin{s},1:size(C,1),'kernel','2x5','acs',acs,'dks',R*Rseg,'r',0);

    kernels{s} = N;
end

clear k_calib k_pos k_neg

disp('DPG calibration: Done')

% -------------------------------------------------------------------------
%% synthesize polarity-free raw data (raw_dpg)
% -------------------------------------------------------------------------

disp('-------------------------------------------------------------------')
disp('DPG recon for polarity-free raw data: Start')
tic

k_dpg   = permute(raw_cc,[2,1,3,4,5]);
raw_dpg = zeros(size(raw_cc));

Ny_pf   = Ny-ky1+1;
Fins    = cell(1,Nslice);
res_dpg = zeros(Nx,Ny,Ncc,Nslice,Ndir,Rseg);

for seg = 1:Rseg

    disp(['DPG recon for seg ',int2str(seg),'...'])
    res = zeros(Ny_pf,Nx,Ncc,Nslice,Ndir);

    for s = 1:Nslice
        N = kernels{s};
        for dir = 1:Ndir
            Fins{s}{1} = zeros([Ny_pf,Nx,Ncc]); 
            Fins{s}{1}(1:2*R*Rseg:end,:,:) = ...
                sq(k_dpg(ky1+(seg-1)*R:2*R*Rseg:end,:,:,s,dir));
            Fins{s}{2} = zeros([Ny_pf,Nx,Ncc]);
            Fins{s}{2}(1+R*Rseg:2*R*Rseg:end,:,:) = ... 
                sq(k_dpg(ky1+(seg-1)*R+R*Rseg:2*R*Rseg:end,:,:,s,dir));
    
            res(:,:,:,s,dir) = dpg_recon_yc(Fins{s},N,R*Rseg,2);
        end
    end
    
    res = permute(res,[2,1,3,4,5]);
    res_dpg(:,ky1:end,:,:,:,seg) = res;
    % only select the acquired lines
    raw_dpg(:,ky1+(seg-1)*R:R*Rseg:end,:,:,:) = res(:,1:R*Rseg:end,:,:,:);   
end

% get a DPG mean result
% recover pf
if ky1>1
    res_dpg = POCS_PF_0710(res_dpg,Ny,ky1:Ny);
end
im_dpg_mean = rot90(mean(rsos(ifft2call(res_dpg),3),3));

clear k_dpg
disp('DPG recon for polarity-free raw data: Done')

% -------------------------------------------------------------------------
%% dps calibration
% -------------------------------------------------------------------------

disp('-------------------------------------------------------------------')
disp('DPS calibration: Start')

k_calib = calib_mean_cc;
calib_cat = cat(3,k_calib(:,:,:,:,1),k_calib(:,:,:,:,2));

Mlist = cell(1,10);
Wlist = cell(1,10);

n_acs = 30;
kernel_size = [7,7];
eigThresh_k = 0.03;
eigThresh_im = 0.6;

for s = 1:Nslice
    ksp = calib_cat(:,:,:,s);
    kcalib = crop(ksp,[n_acs,n_acs,Ncc*2]);

    disp(['DPS calibrating for slice ',int2str(s)])
    [kernel,S] = dat2Kernel(kcalib,kernel_size);
    idx = find(S >= S(1)*eigThresh_k, 1, 'last' );
    [M,W] = kernelEig(kernel(:,:,:,1:idx),[Nx,Ny]);

    Mlist{s} = M(:,:,:,end);
    Wlist{s} = W(:,:,end);
end

% calibration
receive_dps = zeros(Nx,Ny,Ncc*2,Nslice);

for s = 1:Nslice
    maps = Mlist{s}.*repmat(Wlist{s}>eigThresh_im,[1,1,Ncc*2]);
    mask = bwareaopen(abs(maps(:,:,1))~=0,100);
    receive_dps(:,:,:,s) = maps.*mask;
end

clear k_calib calib_cat
disp('DPS calibration: Done')


% -------------------------------------------------------------------------
%% DWI recon, LPC+MUSSELS
% -------------------------------------------------------------------------

disp('-------------------------------------------------------------------')
disp('LPC+MUSSELS for DWI recon: Start')

args.verbose  = 1;
args.vc       = 1;
args.num_iter = 200;
args.tol      = 0.05;
args.mussels  = 1;
args.winSize  = [5,5]; % local k-space window size
% hard threshold: effective num shots (rank constraint) default = 1.0
args.lambda   = 1*(1+args.vc);
args.im_hi    = 0.7e-4;

args.receive  = receive;

raw_lpc_seg     = split_to_seg(raw_lpc_cc,Rseg,R,ky1);
args.raw_seg    = raw_lpc_seg;
im_lpc_mussels  = mussels_sense(args);
im_lpc_mussels  = rot90(mean(abs(im_lpc_mussels),3));

disp('LPC+MUSSELS for DWI recon: Done')


% -------------------------------------------------------------------------
%% DWI recon, msDPG+MUSSELS
% -------------------------------------------------------------------------

disp('-------------------------------------------------------------------')
disp('msDPG+MUSSELS for DWI recon: Start')

args.verbose    = 1;
args.vc         = 1;
args.num_iter   = 200;
args.tol        = 0.05;
args.mussels    = 1;
args.winSize    = [5,5]; % local k-space window size
% hard threshold: effective num shots (rank constraint) default = 1.0
args.lambda     = 1*(1+args.vc);
args.im_hi      = 0.7e-4;

args.receive    = receive;

% dpg
raw_dpg_seg         = split_to_seg(raw_dpg,Rseg,R,ky1);
args.raw_seg        = raw_dpg_seg;
im_msdpg_mussels    = mussels_sense(args);
im_msdpg_mussels    = rot90(mean(abs(im_msdpg_mussels),3));

disp('msDPG+MUSSELS for DWI recon: Done')

% -------------------------------------------------------------------------
%% DWI recon, DPS+MUSSELS
% -------------------------------------------------------------------------

disp('-------------------------------------------------------------------')
disp('DPS+MUSSELS for DWI recon: Start')

% first, reorder dps kspace
raw_dps_seg = zeros(Nx,Ny,2*Ncc,Nslice,Rseg,Ndir);
raw_seg = split_to_seg(raw_cc,Rseg,R,ky1);
for seg = 1:Rseg
    for dir = 1:Ndir
    % RO+
      raw_dps_seg(:,ky1+R*(seg-1):2*R*Rseg:end,1:end/2,:,seg,dir) = ...
    raw_seg(:,ky1+R*(seg-1):2*R*Rseg:end,:      ,:,seg,dir);
    % RO-
      raw_dps_seg(:,ky1+R*(seg-1)+R*Rseg:2*R*Rseg:end,end/2+1:end,:,seg,dir) = ...
    raw_seg(:,ky1+R*(seg-1)+R*Rseg:2*R*Rseg:end,:          ,:,seg,dir);
    end
end

% then, mussels recon
args.verbose  = 1;
args.vc       = 1;
args.num_iter = 200;
args.tol      = 0.1;
args.mussels  = 1;
args.winSize  = [5,5]; % local k-space window size
% hard threshold: effective num shots (rank constraint) default = 1.0
args.lambda   = 1*(1+args.vc);
args.im_hi    = 0.7e-4;
args.receive  = receive_dps;

% dps
args.raw_seg   = raw_dps_seg;
im_dps_mussels = mussels_sense(args)/sqrt(2);
im_dps_mussels = rot90(mean(abs(im_dps_mussels),3));

disp('DPS+MUSSELS for DWI recon: Done')

%% show results

bright_side  = 'right';
scale_factor = 5;
show_lpc     = half_bright(im_lpc_mussels,scale_factor,bright_side);
show_msdpg   = half_bright(im_msdpg_mussels,scale_factor,bright_side);
show_dps     = half_bright(im_dps_mussels,scale_factor,bright_side);
show_dpm     = half_bright(im_dpg_mean,scale_factor,bright_side);

show_all = [show_lpc,show_msdpg,show_dps,show_dpm];
range = 1e-4;
imshow(show_all,[0,range]);

