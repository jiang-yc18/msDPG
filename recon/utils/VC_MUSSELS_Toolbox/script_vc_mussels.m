%--------------------------------------------------------------------------
%% load multi-shot diffusion data at R=4, partial Fourier=55%, apply coil compression
%--------------------------------------------------------------------------
clearvars
load test-4shot
%
num_chan = 16;

% estimate compression matrix
[sens_svd, cmp_mtx] = svd_compress2d(sens, num_chan, 1);



[N(1), N(2), ~, num_shot] = size(ktemp_cc);

ktemp_svd = zeros([N,num_chan,num_shot]);


% apply coil compression
for t = 1:num_shot
    ktemp_svd(:,:,:,t) = svd_apply2d( ktemp_cc(:,:,:,t), cmp_mtx );
end

img_accl = ifft2c(ktemp_svd);

mosaic(rsos(img_accl,3), 1, 1, 1, 'acquired images', [0,.25], -90)
 


%--------------------------------------------------------------------------
%% Sense for each shot separately
%--------------------------------------------------------------------------

fista = 0;

num_iter = 100;
tol = 0.1;
    

img_init = zeros([N, 1, num_shot]);

EPI_nshots = ktemp_svd;

y_k = img_init;
x_kneg1 = y_k;

mask = EPI_nshots~=0;
Sens = repmat(sens_svd, [1,1,1,num_shot]);

cSens = conj(Sens);
Sens2 = sum(abs(Sens).^2, 3);

fig_num = 2;

t_k = 1;

for t = 1:num_iter
    % k-space constraint
    im_coils = repmat(y_k, [1,1,num_chan,1]) .* Sens;

    im_coils = im_coils + ifft2c3( EPI_nshots - mask .* fft2c3(im_coils));

    % sense constraint
    im_pocs = sum(im_coils .* cSens, 3) ./ (eps + Sens2);

    x_k = im_pocs;
    
    if fista
        t_kplus1 = (1 + sqrt(1 + 4 * t_k^2)) / 2;
        coef_kneg1 = -(t_k - 1) / t_kplus1; 
        coef_k = (t_kplus1 + t_k - 1) / t_kplus1; 
    else
        coef_k = 1;
        coef_kneg1 = 0;
        t_kplus1 = 1;
    end
    
    
    update = rmse(x_k, x_kneg1);
    disp(['iteration: ', num2str(t), '  update: ', num2str(update), ' %   coef_k: ', num2str(coef_k), '   coef_k-1: ', num2str(coef_kneg1)])

    
    y_kplus1 = coef_k * x_k + coef_kneg1 * x_kneg1;    
    
    t_k = t_kplus1;
    
    y_k = y_kplus1;
    
    x_kneg1 = x_k;
    
    if ~mod(t,10)
       mosaic(mean(abs(sq(x_k)), 3), 1, 1, fig_num, 'sense', [0,.5], -90) 
    end
    
    if update < tol
        break
    end
end

    
mosaic( mean(abs(x_k),4), 1, 1, fig_num, 'sense', [0,.5], -90 ), drawnow
mosaic( rsos(fft2call(x_k),4), 1, 1, fig_num+10, 'sense k-space', [0,1], -90 ), colormap jet



%--------------------------------------------------------------------------
%% VC-MUSSELS + FISTA for joint virtual coil recon
%--------------------------------------------------------------------------

fista = 0;
vc = 1;                         % set to 1 to enable virtual coil

num_iter = 100;
tol = 0.1;
    
winSize = [5,5];                % local k-space window size  
lambda = 1.0 * (1+vc);          % hard threshold: effective num shots (rank constraint) default=1.0   


img_init = zeros([N, 1, num_shot]);
EPI_nshots = ktemp_svd;

y_k = img_init;
x_kneg1 = y_k;


mask = EPI_nshots~=0;
Sens = repmat(sens_svd, [1,1,1,num_shot * 1]);

cSens = conj(Sens);
Sens2 = sum(abs(Sens).^2, 3);

fig_num = 3;

t_k = 1;

for t = 1:num_iter
    % k-space constraint
    im_coils = repmat(y_k, [1,1,num_chan,1]) .* Sens;

    im_coils = im_coils + ifft2call( EPI_nshots - mask .* fft2c3(im_coils));

    % sense constraint
    im_pocs = sum(im_coils .* cSens, 3) ./ (eps + Sens2);

    % mussel constraint   
    if vc
        im_pocs = cat(4, im_pocs, conj(im_pocs));
    end
    
    A = Im2row( fft2c3(squeeze(im_pocs(:,:,1,:))), winSize );
    [U, S, V] = svd(A, 'econ');
    
    keep = 1:floor(lambda*prod(winSize));
    A = U(:,keep) * S(keep,keep) * V(:,keep)';
    
    k_pocs = Row2im(A, [N, num_shot * (1+vc)], winSize);
    
    x_k = ifft2call(permute(k_pocs, [1,2,4,3]));
    
    x_k = x_k(:,:,:,1:num_shot);

    
    if fista
        t_kplus1 = (1 + sqrt(1 + 4 * t_k^2)) / 2;
        coef_kneg1 = -(t_k - 1) / t_kplus1; 
        coef_k = (t_kplus1 + t_k - 1) / t_kplus1; 
    else
        coef_k = 1;
        coef_kneg1 = 0;
        t_kplus1 = 1;
    end
    
    
    update = rmse(x_k, x_kneg1);
    disp(['iteration: ', num2str(t), '  update: ', num2str(update), ' %   coef_k: ', num2str(coef_k), '   coef_k-1: ', num2str(coef_kneg1)])

    y_kplus1 = coef_k * x_k + coef_kneg1 * x_kneg1;    
    
    t_k = t_kplus1;
    
    y_k = y_kplus1;
    
    x_kneg1 = x_k;
    

    if ~mod(t,10)
       mosaic(mean(abs(sq(x_k)), 3), 1, 1, fig_num, strcat('vc-mussels-',num2str(num_shot),'shots'), [0,.5], -90) 
    end
    
    if update < tol
        break
    end
end



mosaic( mean(abs(x_k),4), 1, 1, fig_num, 'vc-mussels', [0,.5], -90 ), drawnow
mosaic( rsos(fft2call(x_k),4), 1, 1, 10+fig_num, 'vc-mussels k-space', [0,1], -90 ), colormap jet

 