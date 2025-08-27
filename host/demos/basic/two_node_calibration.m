%% TWO-NODE CALIBRATIONS

% To perform calibration, first configure the hardware to operate
% at 58 GHz. The self-cal requires this frequency.

addpath('../../');
addpath('../../helper');
isDebug = true;		% print debug messages

ip = "10.1.1.43";	% IP Address
sdrRx = piradio.sdr.FullyDigital('ip', ip, 'isDebug', isDebug, ...
    'figNum', 100, 'name', 'lamarr-rev3.1-0001');

ip = "10.1.1.44";	% IP Address
sdrTx = piradio.sdr.FullyDigital('ip', ip, 'isDebug', isDebug, ...
    'figNum', 101, 'name', 'lamarr-rev3.1-0002');

sdrRx.fpga.configure('../../config/rfsoc.cfg');
sdrTx.fpga.configure('../../config/rfsoc.cfg');

sdrRx.lo.configure('../../config/lmx_pdn.txt');
sdrTx.lo.configure('../../config/lmx_pdn.txt');
sdrRx.lo.configure('../../config/lmx_hedy_lamarr_58ghz.txt');
sdrTx.lo.configure('../../config/lmx_hedy_lamarr_58ghz.txt');

% Power down all LTC5594 and HMC630x chips
sdrRx.ltc.configure(10, '../../config/ltc5594_pdn.txt');
sdrTx.ltc.configure(10, '../../config/ltc5594_pdn.txt');
sdrRx.rffeTx.configure(10, '../../config/hmc6300_pdn.txt');
sdrTx.rffeTx.configure(10, '../../config/hmc6300_pdn.txt');
sdrRx.rffeRx.configure(10, '../../config/hmc6301_pdn.txt');
sdrTx.rffeRx.configure(10, '../../config/hmc6301_pdn.txt');

sdrRx.set_switches('off');
sdrTx.set_switches('off');

% Bring up all required TX and RX channels on the RX and TX
sdrRx.rffeRx.configure(10, '../../config/hmc6301_registers.txt');
sdrTx.rffeTx.configure(10, '../../config/hmc6300_registers.txt');
sdrTx.ltc.configure(10, '../../config/ltc5594_pup.txt');

clear ip isDebug;

%% Calibrate of the RX array


nFFT = 1024;
nread = nFFT;
nskip = 1024*3;	% skip ADC data
ntimes = 100;	% num of batches to read

% Generate the TX waveform
scMin = -400;
scMax = 400;
niter =  1;
constellation = [1+1j 1-1j -1+1j -1-1j];

% expType = 1: Make initial measurements of the fractional timing offset
%
% expType = 2: Correct the fractional offsets and see if the residual
% errors are close to 0. Also measure the integer timing offsets. We do not
% expect integer timing offsets with ~2GHz sampling rate. So we just
% measure the integer timing offsets, make sure it's zero, but do not
% present code to correct it (this would be extremely simple to do). Also,
% measure the per-channel phase offset.
%
% expType = 3: Also correct the phase offsets, and make sure that the
% errors are now close to 0.

% How many unique fractional timing offsets are we going to search through?
nto = 31;
figure(3); clf;

pdpStore = zeros(sdrRx.nch, 3, niter, ntimes, nFFT);

for expType = 1:3
    expType
    
    maxPos = zeros(sdrRx.nch, niter, ntimes);
    maxVal = zeros(sdrRx.nch, niter, ntimes);
    intPos = zeros(sdrRx.nch, niter, ntimes);
    pk     = zeros(sdrRx.nch, niter, ntimes);
        
    for iter = 1:niter
        fprintf('\n');
        txfd = zeros(nFFT, 1);
        txtd = zeros(nFFT, sdrRx.nch);
        
        for scIndex = scMin:scMax
            if scIndex ~= 0
                txfd(nFFT/2 + 1 + scIndex, 1) = constellation(randi(4));
            end
        end

        txfd(:,1) = fftshift(txfd(:,1));
        txtd(:,1) = ifft(txfd(:,1));

        m = max(abs(txtd(:,1)));
       
        % Scale and send the signal
        txtd = txtd/m*15000;
        sdrTx.send(txtd); 
        
        % Receive the signal
        rxtd = sdrRx.recv(nread,nskip,ntimes, 1);
        size(rxtd);
        
        for rxIndex=1:sdrRx.nch
            fprintf('\n');
            tos = linspace(-0.5, 0.5, nto);
            for ito = 1:nto
                to = tos(ito);
                fprintf('.');
                for itimes=1:ntimes
                    if (expType == 1)
                        rxtdShifted = fracDelay(rxtd(:,itimes,rxIndex), to, nFFT);
                    elseif (expType == 2)
                        rxtdShifted = fracDelay(rxtd(:,itimes,rxIndex), to + sdrRx.calRxDelay(rxIndex), nFFT);
                    elseif (expType == 3)
                        rxtdShifted = fracDelay(rxtd(:,itimes,rxIndex), to + sdrRx.calRxDelay(rxIndex), nFFT);
                        rxtdShifted = rxtdShifted * exp(1i*sdrRx.calRxPhase(rxIndex));
                    end
                    rxfd = fft(rxtdShifted);
                    corrfd = rxfd .* conj(txfd);
                    corrtd = ifft(corrfd);
                    
                    [~, pos] = max(abs(corrtd));
                    val = corrtd(pos);
                    if abs(val) > abs(maxVal(rxIndex, iter, itimes))
                        % We have bound a "better" timing offset
                        maxVal(rxIndex, iter, itimes) = abs(val);
                        maxPos(rxIndex, iter, itimes) = tos(ito);
                        intPos(rxIndex, iter, itimes) = pos;
                        
                        % Measure the phase at the "best" to
                        pk(rxIndex, iter, itimes) = val;
                        pdpStore(rxIndex, expType, iter, itimes, :) = corrtd;
                        
                    end % if abs(val) > ...
                end % itimes
            end % ito
        end % rxIndex        
    end % iter
    
    % Calculate the fractional and integer timing offsets
    cols = 'mrgbcykm'; % Colors for the plots
    figure(3);
    for rxIndex=1:sdrRx.nch
        
        % Fractional
        l = maxPos(rxIndex, :, :) - maxPos(1,:,:);
        l = reshape(l, 1, []);
        l = (wrapToPi(l*2*pi))/(2*pi);
        if (expType == 1)
            figure(3);
            subplot(6,1,1);
            plot(l, cols(rxIndex));
            title('Pre-Cal: Fractional Timing Offsets');
            xlabel('Iteration (Unsorted)');
            hold on;
            ylim([-0.5 0.5]);
            c = sum(exp(1j*2*pi*l));
            c = angle(c);
            c = c /(2*pi);
            sdrRx.calRxDelay(rxIndex) = (1)*c;
        elseif (expType == 2)
            figure(3);
            subplot(6,1,2);
            plot(l, cols(rxIndex));
            title('Post-Cal: Fractional Timing Offsets')
            xlabel('Iteration (Unsorted)');
            hold on;
            ylim([-0.5 0.5]);
        end
        
        % Integer
        l = intPos(rxIndex, :, :) - intPos(1, :, :);
        l = reshape(l, 1, []);
        l = sort(l);
        if (expType == 2)
            figure(3);
            subplot(6,8,16+rxIndex);
            plot(l, cols(rxIndex));
            title('Pre-Cal: Integer Timing Off.');
            hold on;
            ylim([-10 10]); grid on;
            medianIndex = length(l) / 2;
            sdrRx.calRxDelay(rxIndex) = sdrRx.calRxDelay(rxIndex) + l(medianIndex);
        elseif (expType == 3)
            figure(3);
            subplot(6,8,32+rxIndex);
            plot(l, cols(rxIndex));
            title('Post-Cal: Integer Timing Off.');
            hold on;
            ylim([-10 10]); grid on;
        end
        
        % Phase
        lRef = pk(1, :, :);
        lRef = reshape(lRef, 1, []);
        lRx = pk(rxIndex, :, :);
        lRx = reshape(lRx, 1, []);
        
        if (expType == 2)
            subplot(6,1,4);
            ph = wrapToPi(angle(lRx) - angle(lRef));
            plot(ph, cols(rxIndex)); hold on;
            ylim([-pi pi]);
            title('Pre-Cal: LO Phase Offsets');
            l = angle(sum(exp(1j*ph)));
            sdrRx.calRxPhase(rxIndex) = (-1)*l;
        elseif (expType == 3)
            subplot(6,1,6);
            ph = wrapToPi(angle(lRx) - angle(lRef));
            plot(ph, cols(rxIndex)); hold on;
            ylim([-pi pi]);
            title('Post-Cal: LO Phase Offsets');
        end
        
    end % rxIndex
end % expType

% Stop the transmission and do a dummy read at the receiver
txtd = zeros(nFFT, sdrTx.nch);
sdrTx.send(txtd);
pause(1);
rxtd = sdrRx.recv(nread, nskip, ntimes, 1);

% Clear workspace variables
clear constellation expType iter maxPos maxVal nFFT niter rxtd scIndex;
clear scMin scMax txfd txIndex txtd m nread nskip nsamp ntimes;
clear ans corrfd corrtd diff iiter itimes ito nto pos rxfd rxtdShifted;
clear to tos val cols diffMatrix resTimingErrors toff vec medianIndex;
clear intPeakPos intpos c lRef lTx pk ar intPos l ph lRx rxIndex;
clear pdpStore txChId;


%% Figure out what scaling to use at the TX to cal the TX array
clc;
nFFT = 1024;
nread = nFFT; % read ADC data for 256 cc (4 samples per cc)
nskip = nFFT*3;   % skip ADC data for this many cc
ntimes = 60;    % Number of batches to receive
scMin = -400;
scMax = 400;
constellation = [1+1j 1-1j -1+1j -1-1j];
refRxIndex = 1;

sf = ones(sdrTx.nch, 1);
acc = zeros(sdrTx.nch, 1);
for expType = 1:2
    for txIndex = 1:sdrTx.nch
        txfd = zeros(nFFT, sdrTx.nch);
        txtd = zeros(nFFT, sdrTx.nch);
        for scIndex = scMin:scMax
            if scIndex ~= 0                  
                txfd(nFFT/2 + 1 + scIndex, txIndex) = constellation(randi(4));
            end
        end % scIndex
        txfd(:,txIndex) = fftshift(txfd(:,txIndex));
        txtd(:,txIndex) = ifft(txfd(:,txIndex));
    
        txtd = txtd * 10000 * sf(txIndex);
        sdrTx.send(txtd);
    
        rxtdOriginal = sdrRx.recv(nread, nskip, ntimes, 1);

        for itimes = 1:ntimes
            rxtd = rxtdOriginal(:, itimes, refRxIndex);
    
            rxfd = fft(rxtd);
            corr_fd = txfd(:, txIndex) .* conj(rxfd);
            corr_td = ifft(corr_fd);
            
            if itimes == 1
                figure(1);
                subplot(2, 8, txIndex + (expType-1)*sdrRx.nch);
                plot(mag2db(abs(corr_td))); grid on;
                ylim([80 120]);
                xlim([1 1024]);
            end

            if (expType == 1)
                [val, ~] = max(abs(corr_td));
                acc(txIndex) = acc(txIndex) + val;
    
                if (itimes == ntimes)
                    sf(txIndex) = 1/acc(txIndex);

                    if (txIndex == 8)
                        sf = 1 * sf / max(sf);
                    end
                end
    
            end % if expType == 1
        end

    end % txIndex
end % expType loop

% Stop the transmissions and do a dummy read
txtd = zeros(nFFT, sdrRx.nch);
sdrTx.send(txtd);
pause(1);
rxtd = sdrRx.recv(nread, nskip, ntimes, 1);

clear acc constellation corr_fd corr_td expType itimes nFFT nread nskip;
clear ntimes pdpStore rxfd rxtd rxtdOriginal scIndex;
clear scMin scMax txChId txfd txIndex txtd val;

%% Calibrate of the TX array
% This script calibrates the TX-side timing and phase offsets.

% Configure the RX number of samples, etc
nFFT = 1024;
nread = nFFT; % read ADC data for 256 cc (4 samples per cc)
nskip = nFFT*5;   % skip ADC data for this many cc
ntimes = 50;    % Number of batches to receive
% Generate the TX waveform
scMin = -400;
scMax = 400;
niter =  1;
constellation = [1+1j 1-1j -1+1j -1-1j];


% expType = 1: Make initial measurements of the fractional timing offset
%
% expType = 2: Correct the fractional offsets and see if the residual
% errors are close to 0. Also measure the integer timing offsets. We do not
% expect integer timing offsets with ~1GHz sampling rate. Also,
% measure the per-channel phase offset.
%
% expType = 3: Also correct the phase offsets, and make sure that the
% errors are now close to 0.

% How many unique fractional timing offsets are we going to search through?
nto = 31;
figure(3); clf;

pdpStore = zeros(sdrTx.nch, 3, niter, ntimes, nFFT);

for expType=1:3
    maxPos = zeros(sdrTx.nch, niter, ntimes);
    maxVal = zeros(sdrTx.nch, niter, ntimes);
    intPos = zeros(sdrTx.nch, niter, ntimes);
    pk     = zeros(sdrTx.nch, niter, ntimes);
    
    for iter=1:niter
        fprintf('\n');
        txfd = zeros(nFFT, sdrTx.nch);
        txtd = zeros(nFFT, sdrTx.nch);
        
        m = 0;
        for txIndex=1:sdrTx.nch
            for scIndex = scMin:scMax
                if scIndex ~= 0                  
                    txfd(nFFT/2 + 1 + scIndex, txIndex) = constellation(randi(4));
                end
            end % scIndex
            txfd(:,txIndex) = fftshift(txfd(:,txIndex));
            txtd(:,txIndex) = ifft(txfd(:,txIndex)) * sf(txIndex);
                       
            m = max(max(abs(txtd(:,txIndex))), m);
                        
            if (expType == 2)
                txtd(:,txIndex) = fracDelay(txtd(:,txIndex), sdrTx.calTxDelay(txIndex), nFFT);
            elseif (expType == 3)
                txtd(:,txIndex) = exp(1j*sdrTx.calTxPhase(txIndex)) * fracDelay(txtd(:,txIndex), sdrTx.calTxDelay(txIndex), nFFT);
            end
        end % txIndex
        
        % Scale and send the signal
        txtd = txtd/m*4000;
        sdrTx.send(txtd);
        
        % Receive the signal
        rxtd = sdrRx.recv(nread,nskip,ntimes,1);
        size(rxtd);
        
        for txIndex=1:sdrTx.nch
            fprintf('\n');
            tos = linspace(-0.5, 0.5, nto);
            for ito = 1:nto
                to = tos(ito);
                fprintf('.');
                for itimes=1:ntimes

                    rxtdShifted = fracDelay(rxtd(:,itimes,refRxIndex), to, nFFT);
                    
                    rxfd = fft(rxtdShifted);
                    corrfd = zeros(nFFT, sdrTx.nch);
                    corrtd = zeros(nFFT, sdrTx.nch);
                    
                    corrfd(:,txIndex) = conj(txfd(:,txIndex)) .* (rxfd);
                    corrtd(:,txIndex) = ifft(corrfd(:,txIndex));
                    
                    [~, pos] = max(abs(corrtd(:,txIndex)));
                    val = corrtd(pos, txIndex);
                    if abs(val) >= abs(maxVal(txIndex, iter, itimes))
                        % We have bound a "better" timing offset
                        maxVal(txIndex, iter, itimes) = abs(val);
                        maxPos(txIndex, iter, itimes) = tos(ito);
                        intPos(txIndex, iter, itimes) = pos;
                        
                        pdpStore(txIndex, expType, iter, itimes, :) = corrtd(:,txIndex);
                        
                        % Measure the phase at the "best" to
                        pk(txIndex, iter, itimes) = val;
                        
                    end % if abs(val) > ...
                end % itimes
            end % ito
        end % txIndex
    end % iter
    
    
    % Calculate the fractional and integer timing offsets
    cols = 'mrgbcykr'; % Colors for the plots
    figure(3);
    for txIndex=1:sdrTx.nch
        
        % Fractional
        l = maxPos(txIndex, :, :) - maxPos(1, :, :);
        l = reshape(l, 1, []);
        
        if (expType == 1)
            figure(3);
            subplot(6,1,1);
            plot(l, cols(txIndex));
            title('Pre-Cal: Fractional Timing Offsets');
            xlabel('Iteration (Unsorted)');
            hold on;
            ylim([-1 1]);
            c = sum(exp(1j*2*pi*l));
            c = angle(c);
            c = c /(2*pi);
            sdrTx.calTxDelay(txIndex) = c;
        elseif (expType == 2)
            figure(3);
            subplot(6,1,2);
            plot(l, cols(txIndex)); grid on;
            title('Post-Cal: Fractional Timing Offsets')
            xlabel('Iteration (Unsorted)');
            hold on;
            ylim([-1 1]);
        end
        
        % Integer
        l = intPos(txIndex, :, :) - intPos(1, :, :);
        l = reshape(l, 1, []);
        l = sort(l);
        if (expType == 2)
            figure(3);
            subplot(6,8,16+txIndex);
            plot(l, cols(txIndex)); grid on;
            title('Pre-Cal: Integer Timing Offsets');
            hold on;
            medianIndex = length(l)/2;
            sdrTx.calTxDelay(txIndex) = sdrTx.calTxDelay(txIndex) + l(medianIndex);
        elseif expType == 3
            figure(3);
            subplot(6,8,32+txIndex);
            plot(l, cols(txIndex)); grid on;
            title('Post-Cal: Integer Timing Offsets');
            hold on;
        end
        
        % Phase
        lRef = pk(1, :, :);
        lRef = reshape(lRef, 1, []);
        lTx = pk(txIndex, :, :);
        lTx = reshape(lTx, 1, []);
        
        if (expType == 2)
            subplot(6,1,4);
            ph = wrapToPi(angle(lTx) - angle(lRef));
            plot(ph, cols(txIndex)); hold on;
            ylim([-pi pi]);
            title('Pre-Cal: LO Phase Offsets');
            l = angle(sum(exp(1j*ph)));
            sdrTx.calTxPhase(txIndex) = (-1)*l;
        elseif (expType == 3)

            
            subplot(6,1,6);
            ph = wrapToPi(angle(lTx) - angle(lRef));
            plot(ph, cols(txIndex)); hold on;
            ylim([-pi pi]);
            title('Post-Cal: LO Phase Offsets');
        end
        
    end % txIndex
end % expType

% Stop the transmissions and do a dummy readS
txtd = zeros(nFFT, sdrTx.nch);
sdrTx.send(txtd);
pause(1);
rxtd = sdrRx.recv(nread, nskip, ntimes, 1);

% Clear workspace variables
clear constellation expType iter maxVal nFFT niter rxtd scIndex;
clear scMin scMax txfd txIndex txtd m nread nskip nsamp ntimes;
clear ans corrfd corrtd diff iiter itimes ito nto pos rxfd rxtdShifted;
clear to tos val cols diffMatrix resTimingErrors toff vec ;
clear intPeakPos intpos c lRef lTx pk ar intPos l ph medianIndex;




%% Stop transmitting and do a dummy read on both nodes
nFFT = 1024;
nread = nFFT;
nskip = nFFT * 3;
ntimes = 100;
txtd = zeros(nFFT, sdrRx.nch);
sdrRx.send(txtd);
sdrRx.recv(nread,nskip,ntimes);

clear nFFT nskip ntimes nread txtd;

%% Debug by looking at pdpStore
figure(1); clf; clc;
for txIndex = 8:8
    a = pdpStore(txIndex, 1, 1, 1, :);
    b = reshape(a, [1024 1]);
    c = mag2db(abs(b));
    subplot(2, 4, txIndex)
    plot(c); grid on; grid minor;
    [val, pos] = max(c);
    pos
end



