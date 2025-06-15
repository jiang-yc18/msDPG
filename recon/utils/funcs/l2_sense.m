% the function for l2 sense
% the current version do not consider partial Fourier

function im_sense = l2_sense(args)

    % args
    raw         = args.raw;
    receive     = args.receive;
    lsqr_iter   = 100;
    lsqr_tol    = 1e-3;

    [Nx,Ny,~,Nslice,Ndir] = size(raw);
    im_sense = zeros(Nx,Ny,Nslice,Ndir);

    param = cell(1,Nslice);

    start_parpool(Nslice)
    parfor s = 1:Nslice
        for dir = 1:Ndir
        kspace_coils    = raw(:,:,:,s,dir);
        sens_coils      = receive(:,:,:,s);
        m2d             = kspace_coils~=0;
        % m2d = zeros(size(sens_coils));
        % m2d(:,ky1:R:end,:) = 1;
    
        param{s}.m2d         = m2d;
        param{s}.sens        = sens_coils;
        param{s}.N           = size(sens_coils(:,:,1));
        param{s}.num_chan    = size(sens_coils,3);
        param{s}.lambda      = 1e-3;        % L2 reg
    
        res = lsqr(@apply_sense_tikc,cat(1, kspace_coils(:), zeros(prod(param{s}.N),1)), lsqr_tol, lsqr_iter, [], [], [], param{s});  
        im_sense(:,:,s,dir) = reshape(res, param{s}.N);
        end
    end

end


