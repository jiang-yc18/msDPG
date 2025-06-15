function phase_diff_fit = fit_phase_diff(phase_diff,show_range,maxPhase)
% phase_diff: 3d matrix: [Ncol,Nch,Nslice]
% show_range: [low,high]
    if nargin < 2
        show_range = [0,0];
    end
    if nargin < 3
        maxPhase = 1.5;
    end

    Nslice = size(phase_diff,3);
    weights = abs(phase_diff);
    phase_diff = phase_diff./abs(phase_diff);
    phase_diff_fit = zeros(size(phase_diff));

    for slice = 1:Nslice
        y = fit_mc(angle(phase_diff(:,:,slice)),weights(:,:,slice),maxPhase);
        phase_diff_fit(:,:,slice) = exp(1i*y);
        if slice >= show_range(1) && slice < show_range(2)
            figure
            plot(angle(phase_diff(:,:,slice)));
            hold on
            plot(y,'LineWidth',2,'Color','g')
        end
    end
end

function data_out = fit_mc(data_in,weights,maxPhase)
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
    x=(reshape(repmat((1:NCols).',[1,NChans]),[1,NCols*NChans])).';
    f = fit(x,data_in_vector,'poly1',options);
    data_out = f((1:NCols).');
    data_out = repmat(data_out,[1,NChans]);
end