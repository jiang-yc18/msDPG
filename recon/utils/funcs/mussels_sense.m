function im_mussels = mussels_sense(args)

    verbose = args.verbose;

    [Nx,Ny,~,Nslice,Rseg,Ndir] = size(args.raw_seg);
    im_mussels = zeros(Nx,Ny,Rseg,Nslice,Ndir);

    if verbose
        for s = 1:Nslice
            im_mussels(:,:,:,s,:) = mussels_subfunc(args,s);
        end
    else
        start_parpool(Nslice)
        parfor s = 1:Nslice
            im_mussels(:,:,:,s,:) = mussels_subfunc(args,s);
            
        end
    end

end


function res = mussels_subfunc(args,s)

    % MUSSELS reconstruction for a single slice

    % ---------------------------------------------------------------------
    % read args
    % ---------------------------------------------------------------------

    % data
    raw_seg  = args.raw_seg;
    receive  = args.receive;

    vc       = args.vc;
    num_iter = args.num_iter;
    tol      = args.tol;
    mussels  = args.mussels;
    winSize  = args.winSize;
    lambda   = args.lambda;
    im_hi    = args.im_hi;

    [Nx,Ny,Ncc,~,Rseg,Ndir] = size(raw_seg);

    res = zeros(Nx,Ny,Rseg,Ndir);

    % ---------------------------------------------------------------------
    % algorithm
    % ---------------------------------------------------------------------

    for dir = 1:Ndir

        disp(['MUSSELS for slice ',num2str(s),', dir ',num2str(dir)])

        k_raw   =   sq(raw_seg(:,:,:,s,:,dir));
        mask    =   k_raw~=0;
        ssmap   =   receive(:,:,:,s);
        Sens    =   repmat(ssmap,[1,1,1,Rseg]);
        cSens   =   conj(Sens);
        Sens2   =   sum(abs(Sens).^2,3);
        y_k     =   zeros([Nx,Ny,1,Rseg]);

        for t = 1:num_iter

            % 1. pocs sense
            im_coils = repmat(y_k,[1,1,Ncc,1]).*Sens;
            im_coils = im_coils+ifft2call(k_raw-mask.*fft2call(im_coils));
            im_pocs  = sum(im_coils.*cSens,3)./(eps+Sens2);  
            
            % 2. mussels
            if mussels
                if vc
                    im_pocs = cat(4, im_pocs, conj(im_pocs));
                end
                
                A       =   Im2row(fft2call(sq(im_pocs(:,:,1,:))),winSize);
                [U,S,V] =   svd(A,'econ');
                keep    =   1:floor(lambda*prod(winSize));
                A       =   U(:,keep)*S(keep,keep)*V(:,keep)';
            
                k_pocs  =   Row2im(A,[Nx,Ny,Rseg*(1+vc)],winSize);
                x_k     =   ifft2call(permute(k_pocs,[1,2,4,3]));
                x_k     =   x_k(:,:,:,1:Rseg);
            else
                x_k     =   im_pocs;
            end
        
            % 3. update
            update  =   rmse(x_k,y_k);
            y_k     =   x_k;
    
            if args.verbose
                disp(['iteration:', num2str(t),' update: ',num2str(update),' %']);
                if ~mod(t,10)
                    mosaic(mean(abs(sq(x_k)),3),1,1,1,...
                        strcat('epi-',num2str(Rseg),'shots'),[0,im_hi],90) 
                end
            end
            
            if update < tol
                break
            end
        end

        res(:,:,:,dir) = sq(y_k); % do not do a complex mean
    end
    
    res = reshape(res,[Nx,Ny,Rseg,1,Ndir]);

end

