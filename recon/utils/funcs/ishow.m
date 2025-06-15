function res = ishow(k,dim)
    if nargin == 1
        dim = 3;
    end
    i = ifft2call(k);
    res = rsos(i,dim);
    as(res)
end