% Beamforming while nulling into 2 desired and 2 undesired directions

clear all;
close all;
% params
M          = 16;                        % No. of antenna elements
d          = 0.5;                       % spacing
nullAngles_deg = [-30, 20];             % Directions to null (degrees)
beamAngles_deg = [-20, 50];             % Desired beam directions (degrees)

% steering‐vector handle
steer = @(theta) exp(1j*2*pi*d*(0:M-1)' * sin(theta*pi/180));

% null‐space matrix Un (M×2)
Un = zeros(M, numel(nullAngles_deg));
for k = 1:numel(nullAngles_deg)
    Un(:,k) = steer(nullAngles_deg(k));
end

% null‐space projection with P = I – Un*(Un^H Un)^-1 Un^H
P = eye(M) - Un * ((Un' * Un) \ Un');


% W = zeros(M, numel(beamAngles));
% for k = 1:numel(beamAngles)
%     desiredVec    = steer(beamAngles(k));
%     w0            = P * desiredVec;       % project into null‐space
%     W(:,k)        = w0 / norm(w0);         % normalize to unit gain
% end

% apply a –30 dB Chebychev window. 
% (not sure if Hardware can do this tho.)
W = zeros(M, numel(beamAngles_deg));
win_cheb = chebwin(M,30);
% win_cheb = ones(M,1); % no windowing 
for k = 1:numel(beamAngles_deg)
    desiredVec = steer(beamAngles_deg(k));
    desVec_win = win_cheb .* desiredVec;
    w0 = P * desVec_win;
    W(:,k) = w0 / norm(w0); % enforce norm = 1
end

%% Plot 
angles = -90:0.1:90;
figure; hold on;

 beamLines = gobjects(1,numel(beamAngles_deg));
 for k = 1:numel(beamAngles_deg)
     AF = abs(W(:,k)' * steer(angles));    % array factor magnitude
     AF = AF / max(AF);                    % normalize main lobe to 0 dB
     h = plot(angles, 20*log10( AF ), 'LineWidth',1.5, 'HandleVisibility','on');
     set(h,'DisplayName',sprintf('Beam at %d degrees',beamAngles_deg(k)));
     beamLines(k) = h;
 end
 
 nullLines = gobjects(1,numel(nullAngles_deg));
 for idx = 1:numel(nullAngles_deg)
     nang = nullAngles_deg(idx);
     h = xline(nang, '--', 'Label',sprintf('Null at %d degrees',nang), ...
               'LabelOrientation','horizontal', ...
               'HandleVisibility','on');
     set(h,'DisplayName',sprintf('Null  %d deggrees',nang));
     nullLines(idx) = h;
 end

 legend([beamLines, nullLines],'Location','best');



 %bf directions
%  for k = 1:size(W,size(W,2))
%      AF = abs(W(:,k)' * steer(angles));    % array factor
%      AF = AF / max(AF);                    % normalize main lobe to 0 dB
%      plot(angles, 20*log10(AF), 'DisplayName', sprintf('Beam at %d degrees', beamAngles_deg(k) ) );
%  end
%  % nulls
%  for nang = nullAngles_deg
%      xline(nang, '--', sprintf('Null ang: %d degrees', nang), 'LabelOrientation','horizontal');
%  end
% 
%  all_angles = [beamAngles_deg; nullAngles_deg]
% 

xlabel('Angle (deg)');
ylabel('Gain (dB)');
title(sprintf('Null‐Space Projection Beamforming (M=%d)', M));
ylim([-60 0]);
grid on;
