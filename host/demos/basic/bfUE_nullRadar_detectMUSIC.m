clear; close all;

%% System Parameters
M = 16;
lambda = 1;
d = lambda / 2;
Fs = 20e6;
snapshots = 100;
numFrames = 3;
SNR_dB = 10;
noise_power = 10^(-SNR_dB / 10);

num_UEs = 2;
num_Radars = 2;
K_total = num_UEs + num_Radars;

theta_UE_true = [20, 50];
theta_radar_true = [-40, -10];

steer = @(theta_deg) exp(1j*2*pi*d*(0:M-1).' * sind(theta_deg) / lambda);

%% Loop Over Frames
for frameIdx = 1:numFrames
    fprintf('--- Frame %d ---\n', frameIdx);

    % ===  UE AoA Estimation ===
    % UEs omni.
    S_UE = randn(num_UEs, snapshots) + 1j * randn(num_UEs, snapshots);
    A_UE = steer(theta_UE_true);
    V_noise_UE    = sqrt(noise_power/2)*(randn(M,snapshots) + 1j*randn(M,snapshots));
    X_UE = A_UE * S_UE + V_noise_UE; % Signal + noise

    R_UE = (X_UE * X_UE') / snapshots;
    [V_UE, D_UE] = eig(R_UE);
    [~, idx] = sort(diag(D_UE), 'ascend');
    En_UE = V_UE(:, idx(1:M - num_UEs));

    scan_angles = -90:0.2:90;
    P_UE = zeros(size(scan_angles));
    for ii = 1:length(scan_angles)
        a = steer(scan_angles(ii));
        P_UE(ii) = 1 / abs(a' * (En_UE * En_UE') * a);
    end
    P_UE_dB = 10*log10(P_UE / max(P_UE));
    [~, locs_UE] = findpeaks(P_UE_dB, 'SortStr','descend','NPeaks',num_UEs);
    est_theta_UE = sort(scan_angles(locs_UE));
    fprintf('Estimated UE AoAs: ');
    disp(est_theta_UE);

    % === Radar AoA Estimation ===
    t = (0:snapshots-1) / Fs;
    radar1 = exp(1j*2*pi*5e6*t);
    radar2 = exp(1j*2*pi*5.5e6*t);
    burst_mask = zeros(1, snapshots);
    burst_mask(10:70) = 1;

    S_radar = zeros(num_Radars, snapshots);
    S_radar(1,:) = radar1 .* burst_mask;
    S_radar(2,:) = radar2 .* burst_mask;

    A_radar     = steer(theta_radar_true);
    V_noise_RAD = sqrt(noise_power/2)*(randn(M,snapshots) + 1j*randn(M,snapshots));
    X_radar     = A_radar * S_radar + V_noise_RAD;

    R_radar = (X_radar * X_radar') / snapshots;
    [V_radar, D_radar] = eig(R_radar);
    [~, idx] = sort(diag(D_radar), 'ascend');
    En_radar = V_radar(:, idx(1:M - num_Radars));

    P_radar = zeros(size(scan_angles));
    for ii = 1:length(scan_angles)
        a = steer(scan_angles(ii));
        P_radar(ii) = 1 / abs(a' * (En_radar * En_radar') * a);
    end
    P_radar_dB = 10*log10(P_radar / max(P_radar));
    [~, locs_radar] = findpeaks(P_radar_dB, 'SortStr','descend','NPeaks',num_Radars);
    est_theta_radar = sort(scan_angles(locs_radar));
    fprintf('Estimated Radar AoAs: ');
    disp(est_theta_radar);

    % null neighboring angles too for more robustness
    margin = 1;
    est_theta_radar_expanded = sort([est_theta_radar, ...
                            est_theta_radar + margin, ...
                            est_theta_radar - margin]);

    % === Beamforming with Nulling ===
    Un = [];
    for k = 1:numel(est_theta_radar_expanded)% num_Radars
        nullvec = steer(est_theta_radar_expanded(k));
        Un = [Un, nullvec];
    end
    Pnull = eye(M) - Un * ((Un' * Un) \ Un');

    W = zeros(M, num_UEs);
    win = chebwin(M, 30);
    for k = 1:num_UEs
        w0 = Pnull * (win .* steer(est_theta_UE(k)));
        W(:,k) = w0 / norm(w0);
    end

    %% Plot
    figure; hold on;
    for k = 1:num_UEs
        AF = abs(W(:,k)' * steer(scan_angles));
        AF = AF / max(AF);
        plot(scan_angles, 20*log10(AF), 'LineWidth', 1.5, 'DisplayName', sprintf('Beam at %.1f°', est_theta_UE(k)));
    end
    for k = 1:num_Radars
        xline(est_theta_radar(k), '--r', sprintf('Null at %.1f°', est_theta_radar(k)), ...
              'LabelOrientation','horizontal','LineWidth',1.5);
    end
    title(sprintf('Frame %d: 2-Step Detection & Nulling', frameIdx));
    xlabel('Angle (deg)'); ylabel('Gain (dB)');
    ylim([-60 0]); grid on; legend;
end
