function output = pos_neg_interleave(input,R)
% interleave for RO+ andRO- data
    if nargin < 2
        R = 1;
    end

    output = zeros(size(input));
    for i = 1:R
        output(:,i:2*R:end,:,:,1) = input(:,i:2*R:end,:,:,1);
        output(:,i+R:2*R:end,:,:,1) = input(:,i+R:2*R:end,:,:,2);
        output(:,i:2*R:end,:,:,2) = input(:,i:2*R:end,:,:,2);
        output(:,i+R:2*R:end,:,:,2) = input(:,i+R:2*R:end,:,:,1);
    end
end