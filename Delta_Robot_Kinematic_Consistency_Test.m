%% ========================================================
%  Delta Robot Kinematic Consistency Test
%  1. Generate cylinder points
%  2. Compute Inverse Kinematics (IK)
%  3. Compute Direct Kinematics (DK)
%  4. Compare reconstruction errors
% =========================================================
clear; clc; close all;

%% --- Parameters (mm)
L = [0.2294, 0.1082, 0.287780011578225, 0.431670017367337]*1000;
Rb = L(1); Rp = L(2); L1 = L(3); L2 = L(4);
alpha = deg2rad([0, 120, 240]);

% --- Cylinder definition
r_cyl = 375/2;               % [mm]
dz = [-474.8175, -143.8900]; % [mm]
n = 10; % sampling resolution

%% --- Generate point cloud inside the cylinder
rVals = linspace(0, r_cyl, n);
thetaVals = linspace(0, 2*pi, n);
zVals = linspace(dz(1), dz(2), n);
Xc = rVals.*cos(thetaVals);
Yc = rVals.*sin(thetaVals);
Zc = zVals;
Pcloud = [Xc(:), Yc(:), Zc(:)];

fprintf('Generated %d test points in cylinder.\n', size(Pcloud,1));

%% --- Containers
P_reconstructed = zeros(size(Pcloud));
err_norm = zeros(size(Pcloud,1),1);

%% --- Loop over each point
for k = 1:size(Pcloud,1)
    P = Pcloud(k, :).';
    
    % 1️⃣ Inverse Kinematics
    theta_ik = InverseKinematic(L, alpha, P);
    theta_ik2 = InverseKinematic_Opt(L, alpha, P, theta_ik);
    % Skip invalid solutions
    if any(~isreal(theta_ik))
        err_norm(k) = NaN;
        continue;
    end
    
    % 2️⃣ Direct Kinematics (from computed angles)
    P_recon = DirectKinematic(L, alpha, theta_ik, P);
    % 3️⃣ Compute reconstruction error
    err = P - P_recon
    err_norm(k) = norm(err);
    P_reconstructed(k,:) = P_recon;
end

% %% --- Results
% valid_idx = ~isnan(err_norm);
% mean_err = mean(err_norm(valid_idx));
% max_err = max(err_norm(valid_idx));
% 
% fprintf('\nMean reconstruction error: %.6f mm\n', mean_err);
% fprintf('Max reconstruction error: %.6f mm\n', max_err);
% 
%% --- Visualization
figure; hold on; grid on; axis equal;
plot3(Pcloud(:,1), Pcloud(:,2), Pcloud(:,3), '.b', 'DisplayName', 'Original');
plot3(P_reconstructed(:,1), P_reconstructed(:,2), P_reconstructed(:,3), '.r', 'DisplayName', 'Reconstructed');
legend;
xlabel('X [mm]'); ylabel('Y [mm]'); zlabel('Z [mm]');
title('Delta Robot Kinematic Consistency Test');
