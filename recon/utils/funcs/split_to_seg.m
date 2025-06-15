function raw_seg = split_to_seg(raw,Rseg,R,ky1)

[Nx,Ny,Nch,Nslice,Ndir] = size(raw);
raw_seg     = zeros(Nx,Ny,Nch,Nslice,Rseg,Ndir);
    for seg = 1:Rseg
        for dir = 1:Ndir
            raw_seg(:,ky1+R*(seg-1):Rseg*R:end,:,:,seg,dir) = ... 
             raw(:,ky1+R*(seg-1):Rseg*R:end,:,:,dir);
        end
    end
    
end