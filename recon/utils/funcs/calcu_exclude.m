function res = calcu_exclude(FOV,ratio)
% ratio means center 1/ratio part would be taken to fit
    if nargin < 2
        ratio = 2;
    end
    res = (1:FOV<FOV/2-FOV/(2*ratio))+(1:FOV>FOV/2+FOV/(2*ratio));
    res = res';
end