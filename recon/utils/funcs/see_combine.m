function calib_combine = see_combine(calib)
% simple GESTE combine for RO+ and RO- calib data

[Nx,cNy,Nch,Nslice,~] = size(calib);

k_calib = permute(calib,[2,1,3,4,5]);
calib_combine = zeros(cNy,Nx,Nch,Nslice);
for slice = 1:Nslice
    % disp(['Calib combining for slice ',int2str(slice)])
    A = k_calib(:,:,:,slice,1);
    B = k_calib(:,:,:,slice,2);
    calib_combine(:,:,:,slice) = ifi(phzshift(fif(A),fif(B),{'nofft'}));
end
calib_combine = permute(calib_combine,[2,1,3,4]);