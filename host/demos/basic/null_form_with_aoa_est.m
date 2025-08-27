% Detect 

clear all;
close all;
% params
M           = 16;            % No. of antenna elements
lambda      = 1;             % wavelength
d           = lambda /2;     % spacing
K           = 4;             % number of signal sources detected
L           = 2;             % number of desired directions (beamforming)
% Generate signal source angles
true_angles_deg = [-40, -10, 20, 60];   % Angles signals (desired & not) are coming from
assert(length(true_angles_deg) == K);
SNR_dB      = 10;                       % SNR for angle estimation
snapshots   = 100;                      % number of snapshots
SINGLE_W    = 0;                        % Flag to combine all beams into vector


% Simulate received signals at ULA
theta_rad = deg2rad(true_angles_deg);
steering_matrix = exp(1j*2*pi*d*(0:M-1).' * sin(theta_rad) / lambda);
S = randn(K, snapshots) + 1j*randn(K, snapshots);  % Random signals -- assume gaussian
noise_power = 10^(-SNR_dB/10);
X = steering_matrix * S + sqrt(noise_power/2)*(randn(M,snapshots) + 1j*randn(M,snapshots));

%%%%%%%%%%%%%   MUSIC for AoA estimation %%%%%%%%%%%%%%%%%%
R = (X * X') / snapshots;   % Covariance matrix
[EigVecs, EigVals] = eig(R);
[eigvals_sorted, idx] = sort(diag(EigVals), 'ascend');
noise_subspace = EigVecs(:, idx(1:M-K));  % Noise subspace

% MUSIC spectrum
angles_scan = -90:0.1:90;
P_music = zeros(size(angles_scan));
for ii = 1:length(angles_scan)
    a = exp(1j*2*pi*d*(0:M-1).' * sind(angles_scan(ii)) / lambda);
    P_music(ii) = 1 / (a' * (noise_subspace * noise_subspace') * a);
end
P_music_dB = 10*log10(abs(P_music));
[~, locs] = findpeaks(P_music_dB, 'SortStr', 'descend', 'NPeaks', K);
estimated_angles = sort(angles_scan(locs));

fprintf("Estimated AoAs (degrees):\n");
disp(estimated_angles);
% L angles are desired.
beamAngles_deg = estimated_angles(1:L);
nullAngles_deg = estimated_angles(L+1:end);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% steering‐vector handle
steer = @(theta) exp(1j*2*pi*d*(0:M-1)' * sin(theta*pi/180));

% margin around the angle to null to make nulling 
% more robust to errors.
% we're essentially nulling adjacent angles too.
margin = 1;
nullAngles_expanded = sort([nullAngles_deg, ...
                            nullAngles_deg + margin, ...
                            nullAngles_deg - margin]);

% null‐space matrix Un (MxL)
Un = zeros(M, numel(nullAngles_expanded));
for k = 1:numel(nullAngles_expanded)
    Un(:,k) = steer(nullAngles_expanded(k));
end

% null‐space projection with P = I – Un*(Un^H Un)^-1 Un^H
P = eye(M) - Un * ((Un' * Un) \ Un');

W = zeros(M, numel(beamAngles_deg));
win_cheb = chebwin(M,30);
% win_cheb = ones(M,1); % no windowing 

for k = 1:numel(beamAngles_deg)
    desiredVec = steer(beamAngles_deg(k));
    desVec_win = win_cheb .* desiredVec;
    w0 = P * desVec_win;
    W(:,k) = w0 / norm(w0); % enforce norm = 1
end
% if only one BF evctor:
if SINGLE_W == 1
    % Combine all beamforming directions into a single transmit vector
    w0 = sum(W, 2);       % Add all beamformers (column-wise sum)
    w = w0 / norm(w0);    % Normalize final vector
end

%% Plot results
angles = -90:0.1:90;
figure; hold on;
if SINGLE_W == 1
    AF = abs(w' * steer(angles));    % single combined array factor
    AF = AF / max(AF);               % normalize to 0 dB
    plot(angles, 20*log10(AF), 'k', 'LineWidth', 2, 'DisplayName', 'Combined Beam');

    for k = 1:numel(beamAngles_deg)
    xline(beamAngles_deg(k), '--', ...
        sprintf('Beam @ %d°', beamAngles_deg(k)), ...
        'LabelOrientation', 'horizontal', ...
        'LabelVerticalAlignment','bottom', ...
        'LineWidth', 1,...
        'HandleVisibility','on');
    end
else
    beamLines = gobjects(1,numel(beamAngles_deg));
    for k = 1:numel(beamAngles_deg)
        AF = abs(W(:,k)' * steer(angles));    % array factor
        AF = AF / max(AF);                    % normalize main lobe to 0 dB
        h = plot(angles, 20*log10( AF ), 'LineWidth',1.5, 'HandleVisibility','on');
        set(h,'DisplayName',sprintf('Beam at %d degrees',beamAngles_deg(k)));
         beamLines(k) = h;
    end
end

 nullLines = gobjects(1,numel(nullAngles_deg));
 for idx = 1:numel(nullAngles_deg)
     nang = nullAngles_deg(idx);
     h = xline(nang, '--', 'Label',sprintf('Null @ %d degrees',nang), ...
               'LabelOrientation','horizontal', ...
               'LineWidth', 1, ...
               'HandleVisibility','on');
     set(h,'DisplayName',sprintf('Null  %d deggrees',nang));
     nullLines(idx) = h;
 end

 if SINGLE_W == 0
    legend([beamLines, nullLines],'Location','northwest');
 end

% for k = 1:length(estimated_angles)
%     xline(estimated_angles(k), ':k', ...
%           sprintf('Est %d°', round(estimated_angles(k))), ...
%           'LabelOrientation','horizontal', 'LabelVerticalAlignment','top');
% end

xlabel('Angle (deg)');
ylabel('Gain (dB)');
title(sprintf('Null‐Space Projection Beamforming (M=%d)', M));
ylim([-60 0]);
grid on;




