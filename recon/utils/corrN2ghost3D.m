function raw_out=corrN2ghost3D(raw_in,raw_phasecor,firstSeg,maxPhase)
% raw_in: [columns,lines,partitions,slices,channels]
% raw_phasecor: [columns,segments,partitions,slices,channels]
% firstSeg: denotes the segment index of the first echo
    if nargin<3
        firstSeg=1;
    end
    if nargin<4
        maxPhase=0.15;
    end
    [NCols,NLins,NPars,NSlcs,NChans]=size(raw_in);
    imageRO_in = sqrt(NCols)*fftshift(fft(ifftshift(raw_in,1),NCols,1),1);
    imageRO_phasecor = sqrt(NCols)*fftshift(fft(ifftshift(raw_phasecor,1),NCols,1),1);
    phasecor = imageRO_phasecor(:,1,:,:,:).*conj(imageRO_phasecor(:,2,:,:,:));
    weights=abs(phasecor);
    phasecor = phasecor./abs(phasecor);
    phasecor_fitted = zeros(size(phasecor));
    for npar=1:NPars
        for nslc=1:NSlcs
            y=exp(1i*linearFit1D_MultiChannel(angle(squeeze(phasecor(:,1,npar,nslc,:))),squeeze(weights(:,1,npar,nslc,:)),maxPhase));
            phasecor_fitted(:,1,npar,nslc,:)=reshape(y,[NCols,1,1,1,NChans]);
        end
    end
%     phasecor_fitted=exp(1i*linearFit1D(angle(phasecor),weights));
    figure,plot(cat(2,angle(phasecor(:,1,1,1,1)),angle(phasecor_fitted(:,1,1,1,1))))
    figure,plot(cat(2,squeeze(angle(phasecor(:,1,:,1,1))),squeeze(angle(phasecor_fitted(:,1,:,1,1)))))
    figure,plot(squeeze(angle(phasecor(:,1,1,1,:))))
    figure,plot(squeeze(angle(phasecor_fitted(:,1,1,1,:))))

%     if firstSeg==1
%        imageRO_in(:,2:2:NLins,:,:,:)=imageRO_in(:,2:2:NLins,:,:,:).*phasecor_fitted(:,1,:,:,:); 
%     else
%        imageRO_in(:,2:2:NLins,:,:,:)=imageRO_in(:,2:2:NLins,:,:,:)./phasecor_fitted(:,1,:,:,:); 
%     end

    if firstSeg==1
       imageRO_in(:,2:2:NLins,:,:,:)=imageRO_in(:,2:2:NLins,:,:,:).*phasecor_fitted(:,1,:,:,:); 
    else
       imageRO_in(:,1:2:NLins,:,:,:)=imageRO_in(:,1:2:NLins,:,:,:).*phasecor_fitted(:,1,:,:,:); 
    end

    raw_out=1/sqrt(NCols)*fftshift(ifft(ifftshift(imageRO_in,1),NCols,1),1);
end



function data_out=linearFit1D(data_in,weights)
% conducts linear fit along the 1st dimension, channel-by-channel fitting
    N1=size(data_in,1);
    N2=numel(data_in)/N1;
    data_in_matrix=double((reshape(data_in,[N1,N2])));
    weight_matrix=double((reshape(weights,[N1,N2])));
    options=fitoptions('poly1');
    data_out=[];
    for n2=1:N2
        options.Weights=weight_matrix(:,n2).';
        f = fit([1:N1].',data_in_matrix(:,n2),'poly1',options);
        data_out=cat(2,data_out,f((1:N1).'));
    end
    data_out=reshape(data_out,size(data_in));
end


function data_out=linearFit1D_MultiChannel(data_in,weights,maxPhase)
% data_in: [NCols,NChans]
% weights: [NCols,NChans]
% conducts linear fit along the 1st dimension, combines all channels together
    NCols=size(data_in,1);
    NChans=size(data_in,2);
    data_in_vector=double((reshape(data_in,[1,NCols*NChans])).');
    weight_vector=double((reshape(weights,[1,NCols*NChans])));
    options=fitoptions('poly1');
    options.Weights=weight_vector;
%     options.Robust='Bisquare';
    options.Exclude=abs(data_in_vector)>maxPhase;
    x=(reshape(repmat([1:NCols].',[1,NChans]),[1,NCols*NChans])).';
    f = fit(x,data_in_vector,'poly1',options);
    data_out = f((1:NCols).');
    data_out = repmat(data_out,[1,NChans]);
end