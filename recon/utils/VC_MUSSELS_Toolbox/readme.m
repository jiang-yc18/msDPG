%%
%
% script_vc_mussels.m : loads 4-shot R=4 accelerated diffusion data from 
% Hu Y et al. "Motion-robust reconstruction of multishot diffusion-weighted
% images without phase estimation through locally low-rank regularization."
% MRM'18
% applies Sense recon for each shot separately
% and compares this against Virtual Coil MUSSELS reconstruction which is
% better able to estimate the missing 45% k-space due to partial Fourier
% sampling


