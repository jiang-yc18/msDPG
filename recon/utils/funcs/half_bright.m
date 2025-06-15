function res = half_bright(im,scale_factor,bright_side)

    if ~exist("scale_factor",'var')
        scale_factor = 5;
    end
    if ~exist("bright_side",'var')
        bright_side = 'right';
    end

    dim = size(im);
    Ny  = dim(1);
    Nx  = dim(2);
    im  = reshape(im,[Ny,Nx,prod(dim(3:end))]);

    if strcmp(bright_side,'right')
        res = [im(:,1:Nx/2,:),im(:,Nx/2+1:end,:)*scale_factor];
    else
        res = [im(:,1:Nx/2,:)*scale_factor,im(:,Nx/2+1:end,:)];
    end

    res = reshape(res,dim);
end