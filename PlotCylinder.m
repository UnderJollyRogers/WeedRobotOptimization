clear; clc;

%% Parameters
% L = [ 35, 40, 80, 185]; %valores minimos de cada variable
L = [0.229400000000000 0.108200000000000 0.287780011578225 0.431670017367337]*1000;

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
%% plot delta
%% Parameters
alp = [0, 120, 240];

%% Efector Path
m = 15;
[P1, V1, A1] = LinearPath([0,0,dZ(2)], [0,0,dZ(1)], 2, m); 
P = P1(:,1);
%% Inverse Kinematic
thetas = zeros(3,1);
Si = zeros(3);

for ii = 1:3
    Pi = rotZ(alp(ii)).'*P;
    
    Coefs = [ (Pi(1) - Rb + Rp)^2 + 2*L1*(Pi(1) - Rb + Rp) + L1^2 - L2^2 + Pi(2)^2 + Pi(3)^2;
           4*L1*Pi(3);
           (Pi(1) - Rb + Rp)^2 - 2*L1*(Pi(1) - Rb + Rp) + L1^2 - L2^2 + Pi(2)^2 + Pi(3)^2];
       
    u = roots( Coefs );
    if length(u) > 1
        u = u(2);
    end
    
    thetas(ii) = 2*atand( u );
    
    OA = L1*rotZ(alp(ii))*rotY(thetas(ii))*[1,0,0].' + Rb*rotZ(alp(ii))*[1,0,0].';
    PC = P + Rp*rotZ(alp(ii))*[1,0,0].';
    AC = PC - OA;
    Si(:,ii) = AC / norm(AC);
end

%% Graphic Representation
plot3(0,0,0,'k*');
hold on;
% base plot
OO = reshape( Rb*[ rotZ(alp(1));rotZ(alp(2));rotZ(alp(3)) ]*[1,0,0].', [3,3]);
plot3(OO(1,:),OO(2,:),OO(3,:),'r^');
Ps = [OO,OO(:,1)];
plot3(Ps(1,:),Ps(2,:),Ps(3,:),'-.k');

% L1 plot
OA = reshape( L1*[ rotZ(alp(1))*rotY(thetas(1));rotZ(alp(2))*rotY(thetas(2)); rotZ(alp(3))*rotY(thetas(3)); ]*[1,0,0].', [3,3]) + OO;
plot3(OA(1,:),OA(2,:),OA(3,:),'ro');
Ps = [OO(:,1), OA(:,1),nan(3,1),OO(:,2), OA(:,2),nan(3,1),OO(:,3), OA(:,3)];
plot3(Ps(1,:),Ps(2,:),Ps(3,:),'-b');

% L2 plot
AC = L2*Si + OA;
plot3(AC(1,:),AC(2,:),AC(3,:),'r+');
Ps = [AC(:,1), OA(:,1),nan(3,1),AC(:,2), OA(:,2),nan(3,1),AC(:,3), OA(:,3),];
plot3(Ps(1,:),Ps(2,:),Ps(3,:),'-b');

% platform plot
plot3(P(1,:),P(2,:),P(3,:),'b*');
PC = P*[1,1,1] + reshape( Rp*[ rotZ(alp(1));rotZ(alp(2));rotZ(alp(3)) ]*[1,0,0].', [3,3]);
plot3(PC(1,:),PC(2,:),PC(3,:),'ro');
Ps = [PC,PC(:,1)];
plot3(Ps(1,:),Ps(2,:),Ps(3,:),'-b');


%% Result plot
figure(1);
[Xw, Yw] = WorkspaceinZlevel(L1, L2, LA1, Z(1), t);
plot3(Xw,Yw,Z(1)*ones(size(Xw)),'k','Linewidth',1.5);
title('Circles in each section of the workspace');
hold on;
fill3(Xn,Yn,Z(1)*ones(size(Xn)), [1 0 0]);

for ii = 1:numel(Z)
    [Xw, Yw] = WorkspaceinZlevel(L1, L2, LA1, Z(ii), t);
    plot3(Xw,Yw,Z(ii)*ones(size(Xw)),'k','Linewidth',1.5);
    fill3(Xn,Yn,Z(ii)*ones(size(Xn)), [1 0 0]);
end

hold off;
xlabel('x (mm)'); ylabel('y (mm)'); zlabel('z (mm)');
axis tight
grid on
% view(0,90);
view(-40,14);
print("projections","-dpng")

function [ Pi, Vi, Ai ] = LinearPath(StartPoint, EndPoint, timeMove, m)
    SP = reshape(StartPoint,3,1);
    EP = reshape(EndPoint,3,1);
    tm = timeMove;
    n = floor(tm*m);
    
    dS = EP - SP;
    dR = norm(dS); dS = dS/dR;
    e = 1/3;
    [X, V, A] = TrapezoidalPath(dR, e, tm, m);
%     plot(V); 
    Pi = (ones(n,1)*SP' + X*dS')';
    Vi = (V*dS')';
    Ai = (A*dS')';
end

function [Pi, Vi, Ai] = SpiralZaxisPath(StartPoint, EndPoint, timeMove, m)
    SP = reshape(StartPoint,3,1);
    EP = reshape(EndPoint,3,1);
    tm = timeMove;
    n = floor(tm*m);
    
    if  ( SP(3)  - EP(3) ) > 1E-2
        Pi = zeros(3,n);
        Vi = zeros(3,n);
        Ai = zeros(3,n);
    else
        TS = atan2(SP(2),SP(1));
        TE = atan2(EP(2),EP(1));
        dR = norm(EP(1:2)) - norm(SP(1:2));
        dT = TE - TS;
        if dT < 1E-2
            dT = 2*pi;
        end
        e = 1/3;
        [R, VR, AR] = TrapezoidalPath(dR, e, tm, m);
        [T, VT, AT] = TrapezoidalPath(dT, e, tm, m);
        T = T + TS;
%         plot(VR);
        Pi = ( R.*[cos(T), sin(T),0*T] + [0*T,0*T,ones(n,1)*SP(3)] )';
        Vi = ( VR.*[cos(T), sin(T),0*T] + R.*VT.*[-sin(T), cos(T),0*T] )';
        Ai = ( AR.*[cos(T), sin(T),0*T] + 2.*VR.*VT.*[-sin(T), cos(T),0*T] - R.*VT.^2.*[cos(T), sin(T),0*T] + R.*AT.*[-sin(T), cos(T),0*T] )';
    end
end

function [Pi, Vi, Ai] = CylinderZaxisPath(StartPoint, EndPoint, timeMove, m)
    SP = reshape(StartPoint,3,1);
    EP = reshape(EndPoint,3,1);
    tm = timeMove;
    n = floor(tm*m);
    
    if  ( norm(SP(1:2)) - norm(EP(1:2) ) ) > 1E-2
        Pi = zeros(3,n);
        Vi = zeros(3,n);
        Ai = zeros(3,n);
    else
        TS = atan2(SP(2),SP(1));
        TE = atan2(EP(2),EP(1));
        R = norm(EP(1:2));
        dZ = EP(3) - SP(3);
        dT = TE - TS;
        if dT < 1E-2
            dT = 2*pi;
        end
        e = 1/3;
        [Z, VZ, AZ] = TrapezoidalPath(dZ, e, tm, m);
        [T, VT, AT] = TrapezoidalPath(dT, e, tm, m);
        T = T + TS;
        Z = Z + SP(3);
        Pi = ( R.*[cos(T), sin(T),0*T] + [0*T,0*T,Z] )';
        Vi = ( R.*VT.*[-sin(T), cos(T),0*T] + [0*T,0*T,VZ] )';
        Ai = ( - R.*VT.^2.*[cos(T), sin(T),0*T] + R.*AT.*[-sin(T), cos(T),0*T] + [0*T,0*T,AZ] )';
    end
end

function [X, V, A] = TrapezoidalPath(dR, e, tm, m)
    % Characteristic Path
    Vmax = 2*dR/((1+e)*tm);
    Amax = 4*dR/((1-e^2)*tm^2);
    n = floor(tm*m); nc = floor(e*n); na = (n-nc)/2;
%     disp([n,nc,na]);
    X = zeros(n,1); V = X; A = X;
    
    % Acceleration Part
    t = linspace(0,(1-e)/2*tm,na);
    for ii = 0:na-1
        X(ii+1) = Amax/2*t(ii+1)^2;
        V(ii+1) = Amax*t(ii+1);
        A(ii+1) = Amax;
    end
    
    % Constant Velocity Part
    t = linspace(0,e*tm,nc);
    for ii = 0:nc-1
        X(ii + na+1) = X(na) + Vmax*t(ii+1);
        V(ii + na+1) = Vmax;
    end
    
    % Desacceleration Part
    t = linspace(0,(1-e)/2*tm,na);
    for ii = 0:na-1
        X(ii + na + nc+1) = X(na+nc) + Vmax*t(ii+1) - Amax/2*t(ii+1)^2;
        V(ii + na + nc+1) = Vmax - Amax*t(ii+1);
        A(ii + na + nc+1) = - Amax;
    end
    X(n) = dR;
end