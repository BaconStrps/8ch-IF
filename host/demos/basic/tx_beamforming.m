% In this demo, we assume that sdrTx and sdrRx are open, and are fully
% calibrated. Look at the calibration demo to make sure this is done. In
% the minimum, the timing and phase offsets need to be calibrated.

nFFT = 1024;
nread = nFFT;
nskip = nFFT*5;
ntimes = 50;
txfd = zeros(nFFT, 1);
constellation = [1+1j 1-1j -1+1j -1-1j];

scMin = 100; scMax = 100;
for scIndex = scMin:scMax
    txfd(nFFT/2 + 1 + scIndex) = constellation(randi(4));
end
txfd = fftshift(txfd);
txtd = ifft(txfd);
m = max(abs(txtd));
txtd = txtd / m * 200;

naod = 101;
aods = linspace(-1, 1, naod);

pArray = zeros(1, naod);

for iaod = 1:naod
    p = 0;
    fprintf('.');
    txtdMod = zeros(nFFT, sdrTx.nch);
    aod = aods(iaod);
    rad2deg(aod)
    for txIndex=1:sdrTx.nch
        txtdMod(:, txIndex) = txtd * exp(1j*txIndex*pi*sin(aod)); % Apply BF
    end
    txtdMod = sdrTx.applyCalTxArray(txtdMod);
    sdrTx.send(txtdMod);

    rxtd = sdrRx.recv(nread, nskip, ntimes, 1);
        
    for itimes = 1:ntimes
        refRxIndex = 1;
        fd = fftshift(fft(rxtd(:, itimes, refRxIndex)));
        p = p + sum(abs(fd( nFFT/2 + 1 + scMin : nFFT/2 + 1 + scMax)));
    end %itimes
    pArray(iaod) = p;
end % iaoa

% Plot
pArray = pArray / max(pArray);
figure(3); clf;
plot(rad2deg(aods), mag2db(pArray));
xlabel('Angle of Departure (Deg)');
ylabel('Power (dB)');
grid on; grid minor;
ylim([-20 0])

% Stop transmitting and do a dummy read
txtd = zeros(nFFT, sdrTx.nch);
sdrTx.send(txtd);
sdrRx.recv(nread, nskip, ntimes, 1);


% Clear workspace variables
clear aoa aoas fd iaoa naoa p pArray refTxIndex td tdbf;
% clear txtdMod;
clear ans itimes m nFFT nread nskip ntimes rxIndex rxtd;
clear scIndex txfd; 
% clear txtd
clear constellation scMax scMin;
