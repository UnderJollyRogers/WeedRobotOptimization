clear; clc;

%% Parameters
% L = [ 35, 40, 80, 185]; %valores minimos de cada variable
L = [0.2294,0.1082,0.261092704844679,0.301112862333953]*1000 %valores resultado GA

% Dimensions of DPR
Rb = L(1); % Radius Base
Rp = L(2); % Radius Platform
L1 = L(3); % Length L1
L2 = L(4); % Length L2

alpha = deg2rad([0,120,240]);
LA1 = abs(Rb - Rp)*sqrt(3);

%% Maximum Radius

[dZ, Rmax] = ConvexWorkspaceComputation(L);

%% Workspace
Z = linspace(dZ(2),dZ(1)+1,7);
t = linspace(0,360,360);

ti = linspace(0,360,180);
Ri = linspace(0,Rmax,10);
[Ri,ti] = meshgrid(Ri,ti);
Xn = Ri.*cosd(ti); Yn = Ri.*sind(ti);

Mr = zeros(numel(Xn),numel(Z)); % Manipulabilidad
Vm = zeros(numel(Xn),numel(Z)); % Velocidad mínima
Vi = zeros(numel(Xn),numel(Z)); % Velocidad isotrópica
Kj = zeros(numel(Xn),numel(Z)); % Destreza

for ii = 1:numel(Z)
    for jj = 1:numel(Xn)
        P = [Xn(jj);Yn(jj);Z(ii)];
        [theta, Si] = InverseKinematic(L,alpha,P);
        J = JacobianDPR(L,alpha,theta,Si);
    end
end


%% Result plot
figure(1);
[Xw, Yw] = WorkspaceinZlevel(L1, L2, LA1, Z(1), t);
plot3(Xw,Yw,Z(1)*ones(size(Xw)),'k','Linewidth',1.5);
title('Cilindros en cada espacio de trabajo');
hold on;
surf(Xn,Yn,Z(1)*ones(size(Xn)));

for ii = 1:numel(Z)
    [Xw, Yw] = WorkspaceinZlevel(L1, L2, LA1, Z(ii), t);
    plot3(Xw,Yw,Z(ii)*ones(size(Xw)),'k','Linewidth',1.5);
    surf(Xn,Yn,Z(ii)*ones(size(Xn)),'EdgeColor',[0,1,0]);
end

hold off; shading interp;
xlabel('x (mm)'); ylabel('y (mm)'); zlabel('z (mm)');
axis tight
grid on
% view(0,90);
view(-40,14);
