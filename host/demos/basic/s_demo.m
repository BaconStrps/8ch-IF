nFFT = 1024;
nread = nFFT;
nskip = nFFT*3;
ntimes = 1;
txfd = zeros(nFFT, 1);
constellation = [1+1j 1-1j -1+1j -1-1j];

scMin = -400; scMax = 400;

for scIndex = scMin:scMax
    txfd(nFFT/2 + 1 + scIndex) = constellation(randi(4));
end

txfd = fftshift(txfd);
txtd = ifft(txfd);
m = max(abs(txtd));
txtd = txtd / m * 5000;

refTxIndex = 1;
txtdMod = zeros(nFFT, sdrTx.nch);
txtdMod(:, refTxIndex) = txtd;
sdrTx.send(txtdMod);

naoa = 101;
aoas = linspace(-1, 1, naoa);
pArray = zeros(1, naoa);

% Suppress outputs of all figures except for figure 3
originalDefault = get(0, 'DefaultFigureVisible');
set(0, 'DefaultFigureVisible', 'off');
% Restore previous setting upon program exit
cleanupObj = onCleanup(@() set (0, 'DefaultFigureVisible', originalDefault));
figure(3); clf;
set(gcf, 'Visible', 'on');

% Prepare plot
hPlot = plot(rad2deg(aoas), zeros(size(aoas)));
xlabel('Angle of Arrival (Deg)');
ylabel('Power (dB)');
grid on; grid minor;
ylim([-25 0])

disp('Press Ctrl+C to stop.');

while true

    rxtd = sdrRx.recv(nread, nskip, ntimes, 1);
    rxtd = sdrRx.applyCalRxArray(rxtd);

    for iaoa = 1:naoa
        p = 0;
        aoa = aoas(iaoa);
        for itimes = 1:ntimes
            tdbf = zeros(nFFT, 1);
            for rxIndex=1:sdrRx.nch
                td = rxtd(:,itimes,rxIndex);
                tdbf = tdbf + td * exp(1j*rxIndex*pi*sin(aoa)); % Apply BF Vec
            end % rxIndex
            fd = fftshift(fft(tdbf));
            p = p + sum(abs(fd( nFFT/2 + 1 + scMin : nFFT/2 + 1 + scMax)));
        end %itimes
        pArray(iaoa) = p;
    end % iaoa

    pArray = pArray / max(pArray);
    set(hPlot, 'YData', mag2db(pArray));
    delete(100);
    drawnow;

end

% Stop transmitting and do a dummy read
% txtd = zeros(nFFT, sdrTx.nch);
% sdrTx.send(txtd);
% sdrRx.recv(nread, nskip, ntimes, 1);
