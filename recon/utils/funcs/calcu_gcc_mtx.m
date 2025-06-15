function gccmtx_aligned = calcu_gcc_mtx(calib,Ncc,DIM,SLWIN)
% calculate gcc mtx
% calib: [cNx,cNy,Nch]
% NCC: number of virtual coils
% DIM: the DIM dimension of calib should be fully sampled
    
    N_CALIB = 30; % use N_CALIB lines for calibration
    if ~exist('SLWIN','var')
        SLWIN = 7; % sliding window size
    end

    [cNx,cNy,Nch] = size(calib);

    if DIM == 1
        kcalib = crop(calib,[cNx,N_CALIB,Nch]);
    elseif DIM == 2
        kcalib = crop(calib,[N_CALIB,cNy,Nch]);
    end

    gccmtx = calcGCCMtx(kcalib,DIM,SLWIN);
    gccmtx_aligned = alignCCMtx(gccmtx(:,1:Ncc,:));

end

