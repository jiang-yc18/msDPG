function res_g = basic_grappa(raw,calib,R)

    [~,~,Nch,Nslice] = size(raw);
    cNx         = size(calib,1);
    acs_range   = [cNx,50];
    R_g         = [1,R];
    kernel_g    = [5,2];
    tol         = 1e-4;
    
    raw_g = permute(raw,[3,1,2,4]);
    calib_g = permute(calib,[3,1,2,4]);
    calib_g = crop(calib_g,[Nch,acs_range,Nslice]);
    res_g = zeros(size(raw_g));
    
    % grappa

    parfor slice = 1:Nslice
        disp(['GRAPPA recon for slice ',int2str(slice),'...'])
        calib_in = calib_g(:,:,:,slice);
        data_in = raw_g(:,:,:,slice);
        res_g(:,:,:,slice) = grappa_ox(data_in,calib_in,R_g,kernel_g,tol);
    end
    
    res_g = permute(res_g,[2,3,1,4]);
end

