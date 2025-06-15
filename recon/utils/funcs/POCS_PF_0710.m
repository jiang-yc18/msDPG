function res=POCS_PF_0710(ksp,ky,acqky,Niter)

%zhangzhe 2015.7.10
%input: kspace, zero filling with non acquired part, [kx,ky,..]
%       number of max ky, should be 2nd dim of input kspace
%       acqky: array of acquired ky lines, for example [32:128] when ky=128
%output:reconed kspace

% ksp=permute(ksp,[ 2 1 3:ndims(ksp)]); 

if ~exist('Niter','var')
    Niter = 10;
end
if max(acqky)>max(ky)
    	error('check input')
else
    [nX,nY,n1,n2,n3,n4]=size(ksp);
    if nY~=ky
        error('check input,k-space should be alined by [ky,ky,...]')
    else
        N=n1*n2*n3*n4;
        ksp=reshape(ksp,[nX,nY,N]);
        res=zeros(size(ksp));
        for n=1:N 
            hannwin=hann(18);
            win_width=2*length(acqky)-ky;
            filt0=ones(win_width,1);
            filt0(1:8)=hannwin(2:9);
            filt0(end-8+1:end)=hannwin(10:17);
            filt0=zpad(filt0,[nY,1]);
            filt0=repmat(filt0',[nX,1]);
            phi=ifft2c(ksp(:,:,n).*filt0);
            phi=phi./abs(phi);

            if acqky(1)~=1  %%011 PF style
                filt1=filt0;
                filt1(:,round(nY/2):nY)=1;
                I0=ifft2c(ksp(:,:,n).*filt1);

                for iter=1:Niter
                    I1=abs(I0).*phi;
                    k1=fft2c(I1);
                    k2=ksp(:,:,n);
                    k2(:,1:acqky(1)-1)=k1(:,1:acqky(1)-1);
                    I0=ifft2c(k2);
%                     myshow(db(abs(k2)))
                end
                
            else         %%110 PF style
                filt1=filt0;
                filt1(:,1:round(nY/2))=1;
                I0=ifft2c(ksp(:,:,n).*filt1);

                for iter=1:Niter
                    I1=abs(I0).*phi;
                    k1=fft2c(I1);
                    k2=ksp(:,:,n);
                    k2(:,acqky(end)+1:end)=k1(:,acqky(end)+1:end);
                    I0=ifft2c(k2);
            %         myshow(db(abs(k2)))
                end
            end
            
            res(:,:,n)=k2;
        end
        
        
    end
end
res = reshape(res,[nX,nY,n1,n2,n3,n4]);
% res=permute(res,[2 1 3:ndims(res)]);
end
