clearvars -except maxPos pdpStore refRxIndex sdrRx sdrTx sf;
close all;
clc;
pause(1);

% params
M = 8;
lambda = 0.00516884;
d = lambda / 2;
Fs = 20e6;
snapshots = 100;
numFrames = 3;
SNR_dB = 10;

num_UEs = 2;
num_Radars = 2;

theta_UE_true = [40, -40];
theta_radar_true = [5, -5];

nFFT        = 1024;
nread       = nFFT;
nskip       = nFFT*3;
ntimes      = 100;
scMin       = -400;
scMax       = 400;

W = nullform_bfUE( ...
    M,lambda,d,num_UEs, num_Radars, Fs, snapshots, ...
    numFrames, SNR_dB, theta_UE_true, theta_radar_true ...
);

txfd = zeros(nFFT, 1);
constellation = [1+1j 1-1j -1+1j -1-1j];

scMin = 100; scMax = 100;
for scIndex = scMin:scMax
    txfd(nFFT/2 + 1 + scIndex) = constellation(randi(4));
end
txfd = fftshift(txfd);
txtd = ifft(txfd);

bf = W(:,2)';
txtdMod = txtd * bf;

m = max(max(abs(txtdMod)));
txtdMod = txtdMod / m * 200;

txtdMod = sdrTx.applyCalTxArray(txtdMod);
%% 
sdrTx.send(txtdMod);

naoa = 101;
aoas = linspace(-1, 1, naoa);
pArray = zeros(1, naoa);

% Suppress outputs of all figures except for figure 4
originalDefault = get(0, 'DefaultFigureVisible');
set(0, 'DefaultFigureVisible', 'off');
% Restore previous setting upon program exit
cleanupObj = onCleanup(@() set (0, 'DefaultFigureVisible', originalDefault));
figure(4); clf;
set(gcf, 'Visible', 'on');

% Prepare plot
hPlot = plot(rad2deg(aoas), zeros(size(aoas)));
xlabel('Angle of Arrival (Deg)');
ylabel('Power (dB)');
grid on; grid minor;
ylim([-25 0])

disp('Press Ctrl+C to stop.');

delete(101);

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
