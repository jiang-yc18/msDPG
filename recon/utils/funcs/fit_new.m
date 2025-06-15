function phase_diff_fit = fit_new(phase_diff,args)
% phase_diff: 3d matrix: [Ncol,Nch,Nslice]
    show_range = args.show_range;
    maxPhase = args.maxPhase; % deprecated
    fitmc = args.fitmc; % if 1, fit a function for all chs; if 0, ch by ch fit
    fit_exclude = args.fit_exclude; % mask for exclude points: [1...1,0...0,1...1]'

    Nslice = size(phase_diff,3);
    weights = abs(phase_diff);
    phase_diff = phase_diff./abs(phase_diff);
    phase_diff_fit = zeros(size(phase_diff));

    if fitmc
        for slice = 1:Nslice
            y = fit_mc(angle(phase_diff(:,:,slice)),weights(:,:,slice),maxPhase,fit_exclude);
            phase_diff_fit(:,:,slice) = exp(1i*y);
            if slice >= show_range(1) && slice < show_range(2)
                figure
                plot(angle(phase_diff(:,:,slice)));
                hold on
                plot(y,'LineWidth',2,'Color','g')
            end
        end
    else
        phase_diff_fit = exp(1i*fit_sc(angle(phase_diff),weights,maxPhase,fit_exclude));
    end
end

function data_out = fit_mc(data_in,weights,maxPhase,fit_exclude)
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
%     options.Exclude=abs(data_in_vector)>maxPhase;
    ex
    options.Exclude = repmat(fit_exclude',[1,NChans]);
    x=(reshape(repmat((1:NCols).',[1,NChans]),[1,NCols*NChans])).';
    f = fit(x,data_in_vector,'poly1',options);
    data_out = f((1:NCols).');
    data_out = repmat(data_out,[1,NChans]);
end

function data_out = fit_sc(data_in,weights,maxPhase,fit_exclude)
% conducts linear fit along the 1st dimension, channel-by-channel fitting
    N1=size(data_in,1);
    N2=numel(data_in)/N1;
    data_in_matrix=double((reshape(data_in,[N1,N2])));
    weight_matrix=double((reshape(weights,[N1,N2])));
    options=fitoptions('poly1');
    data_out=[];
    for n2=1:N2
        options.Weights=weight_matrix(:,n2).';
        options.Exclude = fit_exclude;
        f = fit((1:N1).',data_in_matrix(:,n2),'poly1',options);
        data_out=cat(2,data_out,f((1:N1).'));
    end
    data_out=reshape(data_out,size(data_in));
end