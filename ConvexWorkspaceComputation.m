function [dZ, Rm] = ConvexWorkspaceComputation(L)
% ConvexWorkspaceComputation calculates the dimensions of an inscribed cylinder
% within the convex workspace of a delta robot.
%
% Inputs:
%   L - A vector containing the dimensions of the delta robot:
%       L(1) = Rb  (Radius of the Base)
%       L(2) = Rp  (Radius of the Platform)
%       L(3) = L1  (Length of the first link)
%       L(4) = L2  (Length of the second link)
%
% This function computes the maximum possible inscribed cylinder (both height and radius)
% within the robot's convex workspace. It utilizes geometric relations to define the
% operational sections and applies an optimization technique (interval halving) to
% determine the height at which the volume of the inscribed cylinder is maximized.
% The computation considers the robot's arm lengths and the difference between the
% radii of the base and platform.
%
% Outputs:
%   dZ - A vector containing:
%        Zm  - The minimum possible height at which the maximum cylinder radius is obtained.
%        dZm - The height of the inscribed cylinder at this optimal radius.
%   Rm - The radius of the cylinder at the optimal height Zm, providing key dimensions
%        for workspace planning and utilization.
try
    Rb = L(1);
    Rp = L(2);
    L1 = L(3);
    L2 = L(4);

    % Sections
    LA1 = abs(Rb - Rp)*sqrt(3);
    S = SeccionesLite(L1,L2,LA1);

    % Radius vs Z
    Z = linspace(max(S(:,1)),min(S(:,2)));
    NS = zeros(size(Z));
    R = zeros(size(Z));
    for ii = 1:length(Z)
        NS(ii) = EnQueSeccionLite(L1,L2,LA1,Z(ii));
        R(ii) = MaximunRadiusinZ(L1, L2, LA1, Z(ii), NS(ii));
    end

    % Critic Radius
    Zc = Z( R(1) > R );

    Zc = Zc(1);

    % Maximum Volume (Interval halving)
    [~, b ] = max(R); tol = abs( Z(2) - Z(1) );
    Zb = Z(b); Za = Z(end);
    L = (Zb - Za);
    Zm = ( Za + Zb )/2;
    [ Vm, dZm ] = VolumeFunction(Zm,Z,R,Zc);
    ii = 0;
    while ( L >= tol ) && ( ii < 100 )
        Z1 = Zm - L/4;
        Z2 = Zm + L/4;

        % Volume compute
        [ V1, dZ1 ] = VolumeFunction(Z1,Z,R,Zc);
        [ V2, dZ2 ] = VolumeFunction(Z2,Z,R,Zc);

        % Halving
        if V1 > Vm
            Zb = Zm;
            Zm = Z1;
            Vm = V1;
            dZm = dZ1;
        elseif V2 > Vm
            Za = Zm;
            Zm = Z2;
            Vm = V2;
            dZm = dZ2;
        elseif ( Vm > V1 ) && ( Vm > V2 )
            Za = Z1;
            Zb = Z2;
        else
            fprintf('Algo Peto en Interval Halving\n'); break;
        end
        L = (Zb - Za);
        ii = ii + 1;
        %     fprintf('%1.0f, Vm = %2.4f\n',ii,Vm);
    end
    %     disp(Vm);
    dZ = [Zm, dZm];
    Rm = interp1(Z,R,Zm);
catch
    % If an error occurs, set values that violate the constraints
    disp('Error encountered: setting dZ and Rm to values that violate constraints.');
    dZ = [0, 0];  % Set height to zero
    Rm = 0;  % Set radius to zero, both violating the constraints of R > 300 and dZ(2) > 300
end
end

function [ V, dZ ] = VolumeFunction(Zi,Z,R,Zc)
Ri = interp1(Z,R,Zi);
if Zi <= Zc % zona 2
    dZ = Z(1);
else % zona 1
    Zr = Z(Ri <= R);
    dZ = Zr(1);
end
h = abs(Zi - dZ);
V = pi*Ri^2*h;
end

function S = SeccionesLite(L1,L2,LA1)
% Calculates the reachable workspace sections of a delta robot.
% This call to SeccionesLite uses the given arm lengths and the geometric difference
% between the robot's base and platform to determine where the robot can effectively operate.
%
% Inputs:
%   L1 - Length of the shorter arm (Short Arm), affecting the robot's reach and precision.
%   L2 - Length of the longer arm (Long Arm), crucial for defining the outer limits of the workspace.
%   LA1 - Length of the side of the base triangle formed by the revolute joints, essential for
%         calculating the spatial configuration and operational zones.
%
% Output:
%   S - A matrix containing the limits of the different workspace sections, where:
%       The first row corresponds to the third section, indicating the furthest operational zone.
%       The second row to the second section, representing an intermediate zone.
%       The third row to the first section, detailing the closest operational zone to the robot's base.
%       If there is no workspace available due to configuration limits, S = [0 0].
%
% This matrix S is used to define key operational areas within which the robot can move and perform tasks.

Entro = 1;
if LA1==0
    Zf = ZdelFinalLite(L1,L2,LA1);
    [Zper1,Zper2] = ZperpendicularLite(L1,L2,LA1);
    ZnoS = -abs(L1-L2);
    Entro = 0;
    %Sde queda en la sección 1.
    S = [0 0; 0 0;ZnoS Zf];
else
    ZnoS = -abs(L1-L2);
    [Zper1,Zper2] = ZperpendicularLite(L1,L2,LA1);
    ZBaM = ZdeBuenoaMaloLite(L1,L2,LA1);
    Zf = ZdelFinalLite(L1,L2,LA1);
end


if (Zf==0 && Entro==1) || ((L1+L2-LA1/sqrt(3)<=0) && Entro==1)
    S = [0 0];
    Entro=0;
end

%Si LA1<L1*aqrt(3), la vaina es mas complicada, Hay que calcular los
%diferentes Z
if (ZnoS < Zper1) && (L1<L2) && (Entro==1)
    %Puede comenzar de raro bien en adelante
    if (ZnoS < ZBaM)
        %Entonces el espacio puede comenzar de raro mal2 en adelante
        if (ZnoS < Zper2) || ((Zper2 == ZnoS) && (Entro==1))
            %Rl espacio comienza en triangular
            Zonas = ["No hay espacio utilizable";"Triangular"];
            Limites = [0 ZnoS; ZnoS Zf];
            S = [ZnoS Zf];
            Rango = [abs(0-ZnoS); abs(ZnoS-Zf)];
            T = table(Zonas, Limites, Rango);
            Entro = 0;

        elseif (Zper2 < ZnoS) && (Entro==1)
            %El espacio comienza en raro mal2
            Zonas = ["No hay espacio utilizable";"Raro Bien 2";"Triangular"];
            Limites = [0 ZnoS; ZnoS Zper2; Zper2 Zf];
            S = [Zper2 Zf; ZnoS Zper2];
            Rango = [abs(0-ZnoS); abs(ZnoS-Zper2); abs(Zper2-Zf)];
            T = table(Zonas, Limites, Rango);
            Entro = 0;

        end
    elseif (ZBaM < ZnoS) && (Entro==1)
        %El espacio comienza desde raro bien
        Zonas = ["No hay espacio utilizable";"Raro Bien";"Raro Bien 2";"Triangular"];
        Limites = [0 ZnoS; ZnoS ZBaM; ZBaM Zper2; Zper2 Zf];
        S = [Zper2 Zf; ZBaM Zper2; ZnoS ZBaM];
        Rango = [abs(0-ZnoS); abs(ZnoS-ZBaM); abs(ZBaM-Zper2); abs(Zper2-Zf)];
        T = table(Zonas, Limites, Rango);
        Entro = 0;

    elseif (ZBaM == ZnoS) && (Entro==1)
        %El espacio comienza en el limite de raro mal2 y raro bien en adelante
        Zonas = ["No hay espacio utilizable";"Raro Bien 2";"Triangular"];
        Limites = [0 ZnoS; ZnoS Zper2; Zper2 Zf];
        S = [Zper2 Zf; ZnoS Zper2];
        Rango = [abs(0-ZnoS); abs(ZnoS-Zper2); abs(Zper2-Zf)];
        T = table(Zonas, Limites, Rango);
        Entro = 0;

    end
elseif ((Zper1 < ZnoS) && (L1<L2) && (Entro==1)) || ((Zper1==ZnoS) && (L1<L2) && (Entro==1))
    %El espacio comienza desde raro mal 1
    Zonas = ["No hay espacio utilizable";"Raro Bien";"Raro Bien 2";"Triangular"];
    Limites = [0 Zper1; Zper1 ZBaM; ZBaM Zper2; Zper2 Zf];
    S = [Zper2 Zf; ZBaM Zper2; Zper1 ZBaM];
    Rango = [abs(0-Zper1); abs(Zper1-ZBaM); abs(ZBaM-Zper2); abs(Zper2-Zf)];
    T = table(Zonas, Limites, Rango);
    Entro = 0;

end

end

function Zf = ZdelFinalLite(L1,L2,LA1)
% ZdelFinalLite calculates the z-coordinate at which the delta robot's workspace vanishes.
%
% Input:
%   L1 - Length of the short arm of the delta robot.
%   L2 - Length of the long arm of the delta robot.
%   LA1 - Length of the side of the base triangle formed by the revolute joints,
%         which is a key factor in the robot's geometry.
%
% Output:
%   Zf - The smallest real z-coordinate at which the workspace no longer exists.
%        If all calculated z-coordinates are complex (i.e., the workspace does not vanish at any real z),
%        Zf is set to 0, indicating that the workspace extends beyond the calculated range.
Z = [
    -(3*((4*L1^2)/9 - (8*L1*L2)/9 + (4*L2^2)/9 - (4*LA1^2)/27)^(1/2))/2
    (3*((4*L1^2)/9 - (8*L1*L2)/9 + (4*L2^2)/9 - (4*LA1^2)/27)^(1/2))/2
    -(3*((4*L1^2)/9 + (8*L1*L2)/9 + (4*L2^2)/9 - (4*LA1^2)/27)^(1/2))/2
    (3*((4*L1^2)/9 + (8*L1*L2)/9 + (4*L2^2)/9 - (4*LA1^2)/27)^(1/2))/2
    ];
Zf = min(Z(imag(Z)==0));
if isempty(Zf)
    Zf = 0;
end
end

function [Zper1, Zper2] = ZperpendicularLite(L1,L2,LA1)
% ZperpendicularLite calculates specific z-coordinates that define important transition points in the workspace of a delta robot.
%
% Input:
%   L1 - Length of the short arm of the delta robot. This length influences the reach and mechanics of the robot within its workspace.
%   L2 - Length of the long arm of the delta robot. This length is crucial for determining the maximum extent of the operational workspace.
%   LA1 - Length of the side of the base triangle formed by the revolute joints. This geometric measure affects the robot's kinematics and its ability to access different workspace sections.
%
% Output:
%   Zper1 - The z-coordinate at which Section 1 of the workspace begins.
%   Zper2 - The z-coordinate that defines the frontier between Section 2 and Section 3 of the workspace.
Theta = 30*pi/180+pi;
Zper1 = [   -(3^(1/2)*(LA1 + 3^(1/2)*L1)^(1/2)*(3^(1/2)*L1 - LA1)^(1/2)*(9*L1^4*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) + 3*LA1^4*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) + 54*L1^5*L2 - 2*LA1^4*cos(2*Theta)*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) + 18*L1*L2*LA1^4 + 9*L1^2*L2^2*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) - 9*L2^2*LA1^2*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) + 4*LA1^4*sin(Theta)*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) + 36*L1^3*L2*LA1^2*cos(2*Theta) + 24*L1*L2*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta)*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) - 12*L2^2*LA1^2*sin(Theta)*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) - 12*L1*L2*LA1^4*cos(2*Theta) - 72*L1^3*L2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta)*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) + 6*L2^2*LA1^2*cos(2*Theta)*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2))^(1/2))/(3*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(3/4))
    (3^(1/2)*(LA1 + 3^(1/2)*L1)^(1/2)*(3^(1/2)*L1 - LA1)^(1/2)*(9*L1^4*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) + 3*LA1^4*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) + 54*L1^5*L2 - 2*LA1^4*cos(2*Theta)*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) + 18*L1*L2*LA1^4 + 9*L1^2*L2^2*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) - 9*L2^2*LA1^2*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) + 4*LA1^4*sin(Theta)*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) + 36*L1^3*L2*LA1^2*cos(2*Theta) + 24*L1*L2*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta)*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) - 12*L2^2*LA1^2*sin(Theta)*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) - 12*L1*L2*LA1^4*cos(2*Theta) - 72*L1^3*L2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta)*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) + 6*L2^2*LA1^2*cos(2*Theta)*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2))^(1/2))/(3*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(3/4))
    ];
Zper2 = [   -(3^(1/2)*(- LA1 - 3^(1/2)*L1)^(1/2)*(3^(1/2)*L1 - LA1)^(1/2)*(54*L1^5*L2 - 3*LA1^4*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) - 9*L1^4*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) + 2*LA1^4*cos(2*Theta)*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) + 18*L1*L2*LA1^4 - 9*L1^2*L2^2*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) + 9*L2^2*LA1^2*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) - 4*LA1^4*sin(Theta)*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) + 36*L1^3*L2*LA1^2*cos(2*Theta) + 24*L1*L2*LA1^4*sin(Theta) + 12*L1^2*LA1^2*sin(Theta)*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) + 12*L2^2*LA1^2*sin(Theta)*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) - 12*L1*L2*LA1^4*cos(2*Theta) - 72*L1^3*L2*LA1^2*sin(Theta) - 6*L1^2*LA1^2*cos(2*Theta)*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) - 6*L2^2*LA1^2*cos(2*Theta)*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2))^(1/2))/(3*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(3/4))
    (3^(1/2)*(- LA1 - 3^(1/2)*L1)^(1/2)*(3^(1/2)*L1 - LA1)^(1/2)*(54*L1^5*L2 - 3*LA1^4*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) - 9*L1^4*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) + 2*LA1^4*cos(2*Theta)*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) + 18*L1*L2*LA1^4 - 9*L1^2*L2^2*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) + 9*L2^2*LA1^2*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) - 4*LA1^4*sin(Theta)*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) + 36*L1^3*L2*LA1^2*cos(2*Theta) + 24*L1*L2*LA1^4*sin(Theta) + 12*L1^2*LA1^2*sin(Theta)*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) + 12*L2^2*LA1^2*sin(Theta)*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) - 12*L1*L2*LA1^4*cos(2*Theta) - 72*L1^3*L2*LA1^2*sin(Theta) - 6*L1^2*LA1^2*cos(2*Theta)*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2) - 6*L2^2*LA1^2*cos(2*Theta)*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(1/2))^(1/2))/(3*(9*L1^4 - 2*LA1^4*cos(2*Theta) + 3*LA1^4 + 4*LA1^4*sin(Theta) - 12*L1^2*LA1^2*sin(Theta) + 6*L1^2*LA1^2*cos(2*Theta))^(3/4))
    ];
Zper1 = Zper1(Zper1<0);
Zper2 = Zper2(Zper2<0);
if isempty(Zper1)
    Zper1 = 0;
end
if isempty(Zper2)
    Zper2 = 0;
end
Z = [Zper1, Zper2];
Zper1 = max(Z);
Zper2 = min(Z);
end

function Z = ZdeBuenoaMaloLite(L1,L2,LA1)
% ZdeBuenoaMaloLite calculates the boundary z-coordinate between Section 1 and Section 2
% of a delta robot's workspace.
%
% This function determines the critical z-height where the workspace transitions from
% Section 1 to Section 2. This transition point is crucial for operational planning and
% optimization of the robot's movements in different workspace zones.
%
% Inputs:
%   L1 - Length of the short arm of the delta robot, affecting the inner reach and
%        operational flexibility within the closer sections of the workspace.
%   L2 - Length of the long arm, influencing the outer limits and the extent of
%        the workspace sections.
%   LA1 - Length of the side of the equilateral triangle formed by the difference in
%         size between the base and the platform of the delta robot. This geometric
%         measurement is key to defining the workspace zones and their boundaries.
%
% Output:
%   Z - The z-coordinate that marks the frontier between Section 1 and Section 2.
%       This value is essential for segmenting the workspace into distinct operational
%       areas based on the robot’s geometric and kinematic constraints.
Y = [	0
    -(4*3^(1/2)*L1*L2*LA1)/(3*(L1^2 + LA1^2))
    (4*3^(1/2)*L1*L2*LA1)/(3*(L1^2 + LA1^2))];
y = Y(real(Y)>0&imag(Y)==0);
Z = [
    -((6^(1/2)*(18*L1^6*L2^2 - 9*L1^6*y^2 + 36*L1^4*L2^2*LA1^2 - 24*3^(1/2)*L1^4*L2^2*LA1*y - 21*L1^4*LA1^2*y^2 + 18*L1^2*L2^2*LA1^4 + 8*3^(1/2)*L1^2*L2^2*LA1^3*y + 24*L1^2*L2^2*LA1^2*y^2 - 15*L1^2*LA1^4*y^2 - 3*LA1^6*y^2)^(1/2) + 3*3^(1/2)*L1^4 - 3^(1/2)*LA1^4 + 3*3^(1/2)*L1^2*L2^2 + 2*3^(1/2)*L1^2*LA1^2 + 3*3^(1/2)*L2^2*LA1^2)/(3*3^(1/2)*L1^2 + 3*3^(1/2)*LA1^2))^(1/2)
    -((3*3^(1/2)*L1^4 - 6^(1/2)*(18*L1^6*L2^2 - 9*L1^6*y^2 + 36*L1^4*L2^2*LA1^2 - 24*3^(1/2)*L1^4*L2^2*LA1*y - 21*L1^4*LA1^2*y^2 + 18*L1^2*L2^2*LA1^4 + 8*3^(1/2)*L1^2*L2^2*LA1^3*y + 24*L1^2*L2^2*LA1^2*y^2 - 15*L1^2*LA1^4*y^2 - 3*LA1^6*y^2)^(1/2) - 3^(1/2)*LA1^4 + 3*3^(1/2)*L1^2*L2^2 + 2*3^(1/2)*L1^2*LA1^2 + 3*3^(1/2)*L2^2*LA1^2)/(3*3^(1/2)*L1^2 + 3*3^(1/2)*LA1^2))^(1/2)
    ((6^(1/2)*(18*L1^6*L2^2 - 9*L1^6*y^2 + 36*L1^4*L2^2*LA1^2 - 24*3^(1/2)*L1^4*L2^2*LA1*y - 21*L1^4*LA1^2*y^2 + 18*L1^2*L2^2*LA1^4 + 8*3^(1/2)*L1^2*L2^2*LA1^3*y + 24*L1^2*L2^2*LA1^2*y^2 - 15*L1^2*LA1^4*y^2 - 3*LA1^6*y^2)^(1/2) + 3*3^(1/2)*L1^4 - 3^(1/2)*LA1^4 + 3*3^(1/2)*L1^2*L2^2 + 2*3^(1/2)*L1^2*LA1^2 + 3*3^(1/2)*L2^2*LA1^2)/(3*(3^(1/2)*L1^2 + 3^(1/2)*LA1^2)))^(1/2)
    ((3*3^(1/2)*L1^4 - 6^(1/2)*(18*L1^6*L2^2 - 9*L1^6*y^2 + 36*L1^4*L2^2*LA1^2 - 24*3^(1/2)*L1^4*L2^2*LA1*y - 21*L1^4*LA1^2*y^2 + 18*L1^2*L2^2*LA1^4 + 8*3^(1/2)*L1^2*L2^2*LA1^3*y + 24*L1^2*L2^2*LA1^2*y^2 - 15*L1^2*LA1^4*y^2 - 3*LA1^6*y^2)^(1/2) - 3^(1/2)*LA1^4 + 3*3^(1/2)*L1^2*L2^2 + 2*3^(1/2)*L1^2*LA1^2 + 3*3^(1/2)*L2^2*LA1^2)/(3*(3^(1/2)*L1^2 + 3^(1/2)*LA1^2)))^(1/2)
    ];
Z = Z(real(Z)<0&imag(Z)==0);
Z1 = max(Z);
Z2 = min(Z);
Prov1 = -4*L1^2*(LA1/sqrt(3) - y/2)^2 - 4*L1^2*Z1^2 + (L1^2 - L2^2 + (LA1/sqrt(3) - y/2)^2 + 3*y^2/4 + Z1^2)^2;
Prov2 = -4*L1^2*(LA1/sqrt(3) + y)^2 - 4*L1^2*Z2^2 + (L1^2 - L2^2 + (LA1/sqrt(3) + y)^2 + Z2^2)^2;

if abs(Prov1)<0.001
    Z = Z1;
elseif abs(Prov2)<0.001
    Z = Z2;
end

end

function NS = EnQueSeccionLite(L1,L2,LA1,z)
% EnQueSeccionLite determines the workspace section in which a specified z-coordinate falls in a delta robot.
%
% Inputs:
%   L1 - Length of the short arm of the delta robot. This parameter affects the robot's reach and defines the workspace geometry.
%   L2 - Length of the long arm of the delta robot. Along with L1, this defines the limits and characteristics of the robot’s operational workspace.
%   LA1 - Length of the side of the base triangle formed by the revolute joints. This geometric factor influences how the workspace is segmented.
%   z - The z-coordinate of interest within the robot's workspace. This is the point whose sectional location is to be determined.
%
% Output:
%   NS - The section number where the point z is located within the robot's workspace.
%        The possible values are:
%        1 - Indicates that z is in the first section (closest to the base).
%        2 - Indicates that z is in the second section.
%        3 - Indicates that z is in the third section (furthest from the base).
%        0 - Indicates that z does not fall within any defined section of the workspace.
S = SeccionesLite(L1,L2,LA1);
si = size(S);
DONE = 0;

if LA1 == 0
    if (z<=S(3,1)) && (z>S(3,2)) && (DONE==0)
        NS = 1;
        DONE = 1;
    else
        NS = 0;
        DONE = 1;
    end
end

if si(1) > 1
    for i=1:length(S)
        if (z<=S(i,1)) && (z>S(i,2)) && (DONE==0)
            if i==1
                NS = 3;
                DONE = 1;
            elseif i==2
                NS = 2;
                DONE = 1;
            elseif i==3
                NS = 1;
                DONE = 1;
            end
        end
    end

else
    if (z<=S(1)) && (z>=S(2))
        NS = 3;
        DONE = 1;
    end
end

if DONE==0
    NS = 0;
end

end

function [ r ] = MaximunRadiusinZ(L1, L2, LA1, z, NS)
% MaximunRadiusinZ computes the maximum radius at a specific z-coordinate within the workspace of a delta robot.
% It utilizes an optimization technique to determine the maximum reachable radius at the specified height, considering the robot's configuration.
%
% Inputs:
%   L1 - Length of the actuated link (arm) of the delta robot. This length is crucial for determining the reach and mechanical capabilities at various heights.
%   L2 - Length of the coupled link. This parameter, in conjunction with L1, defines the kinematic limits and performance of the robot.
%   LA1 - Length of the side of the equilateral triangle that is formed by the base and the platform of the delta robot. This geometric parameter is pivotal in defining the overall workspace geometry.
%   z - The z-coordinate of interest. This is the height at which the maximum radius is to be calculated.
%   NS - The section number where z is located within the robot's workspace. Values are 1, 2, or 3, corresponding to specific sections. If z is not within any defined section, NS is 0.
%
% Output:
%   r - The maximum radius possible at the given z level. If z is outside of any defined sections (NS = 0), then r will be set to a default or error value indicating non-reachability at that height.
Ta = 30; Tb = 90; tol = 1e-2; jj = 0; error = 2*tol;

switch NS
    case 1
        R30 = radius_toro_rotado(L1, L2, LA1, z, 30);
        R90 = radius_toro_rotado(L1, L2, LA1, z, 90);
        Ra = R30; Rb = R90; Tc = 0;
        while abs(error) > tol && jj < 100
            error = Tc;
            Tc = (Ta + Tb)/2;
            Rc = radius_toro_rotado(L1, L2, LA1, z, Tc);
            [Ta, Tb, Ra, Rb, error] = CheckFunction(Ta, Tb, Tc, Ra, Rb, Rc, error, tol);
            jj = jj + 1;
        end
        r = min([R30, R90, Rc]);
    case 2
        R30 = radius_toro_rotado(L1, L2, LA1, z, 30);
        R90 = radius_toro_vertical(L1, L2, LA1, z, 90);
        Theta_interception = Theta_interception_section2(L1, L2, LA1, z);
        Ra = R30; Rb = R90; Tc = 0;
        while abs(error) > tol && jj < 100
            error = Tc;
            Tc = (Ta + Tb)/2;
            if Tc <= Theta_interception
                Rc = radius_toro_rotado(L1, L2, LA1, z, Tc);
            else
                Rc = radius_toro_vertical(L1, L2, LA1, z, Tc);
            end
            [Ta, Tb, Ra, Rb, error] = CheckFunction(Ta, Tb, Tc, Ra, Rb, Rc, error, tol);
            jj = jj + 1;
        end
        r = min([R30, R90, Rc]);
    case 3
        R30 = radius_toro_vertical(L1, L2, LA1, z, 30);
        R90 = radius_toro_vertical(L1, L2, LA1, z, 90);
        Ra = R30; Rb = R90; Tc = 0;
        while abs(error) > tol && jj < 100
            error = Tc;
            Tc = (Ta + Tb)/2;
            Rc = radius_toro_vertical(L1, L2, LA1, z, Tc);
            [Ta, Tb, Ra, Rb, error] = CheckFunction(Ta, Tb, Tc, Ra, Rb, Rc, error, tol);
            jj = jj + 1;
        end
        r = min([R30, R90, Rc]);
    otherwise
        r = 0;
end
%     disp([R30, R90, Rc]);
end

function [Ta, Tb, Ra, Rb, error] = CheckFunction(Ta, Tb, Tc, Ra, Rb, Rc, error, tol)
if abs(Tc - Ta) < tol || abs(Tc - Tb) < tol
    error = tol;
else
    error = Tc - error;
    if abs( (Rc - Ra)/(Tc - Ta) ) < abs( (Rb - Rc)/(Tb - Tc) )
        Rb = Rc;
        Tb = Tc;
    else
        Ra = Rc;
        Ta = Tc;
    end
end
end

function r = radius_toro_rotado(L1, L2, LA1, z, Theta)
% radius_toro_rotado computes the radius in the Theta direction for a section of a torus
% rotated 120 degrees. The torus section corresponds to the workspace of a delta robot,
% and the function calculates this using polar coordinates based on robot dimensions and
% a given z-coordinate.
%
% Inputs:
%   L1 - Length of the actuated link of the delta robot. This link is crucial for determining the robot's
%        reach and impacts the geometry of the torus section.
%   L2 - Length of the coupled link. This length, in conjunction with L1, influences the curvature and
%        size of the torus section within the robot's workspace.
%   LA1 - Length of the side of the equilateral triangle formed by the difference in size between
%         the triangle formed by the base and the platform of the delta robot. This length helps define
%         the spatial configuration and mechanical reach of the robot.
%   z - The z-coordinate of the section. This height determines the slice of the torus being considered.
%   Theta - The angle of interest in degrees, at which the radius is to be computed.
%
% Output:
%   r - The positive radius in the Theta direction at the given z height. This radius forms part of the torus
%       geometry representing the delta robot's workspace at that particular section and angle.
P0_2 = L1^2 - L2^2 + LA1^2/3 + z^2;
P1_2 = LA1*cosd(Theta) - LA1*sind(Theta)/sqrt(3);
P3_2 = 4*L1^2*LA1^2/3 + 4*L1^2*z^2;
P4_2 = 4*L1^2*LA1*cosd(Theta) - 4*L1^2*LA1*sind(Theta)/sqrt(3);
P5_2 = L1^2*(2+cosd(Theta)^2 - sind(Theta)^2 - sqrt(3)*2*sind(Theta)*cosd(Theta));
f0_2 = P0_2^2 - P3_2;
f1_2 = 2*P0_2*P1_2 - P4_2;
f2_2 = 2*P0_2 + P1_2^2 - P5_2;
f3_2 = 2*P1_2;
R = roots([1 f3_2 f2_2 f1_2 f0_2]);
K1 = imag(R);
K2 = R(K1 == 0);
r = K2(K2>0);
end

% This function computes the radius of the section of a torus in the
% vertical position for a given theta. Note that the function of the torus is
% expressed in polar coordinates.
% inputs: z, the z coordinate of the section
%     Theta, the angle of interest
%        L1, the length of the actuated link
%        L2, the length of the coupled link
%       LA1, the length of the equilateral triangle formed by the difference
%       between on the size of the triangle formed by the base and the
%       platform of the delta robot.
%
% outputs: r, the positive radius in the Theta direction.
function r = radius_toro_vertical(L1, L2, LA1, z, Theta)
P0_1 = L1^2 - L2^2 + LA1^2/3 + z^2;
P1_1 = 2*LA1*sind(Theta)/sqrt(3);
P3_1 = 4*L1^2*LA1^2/3 + 4*L1^2*z^2;
P4_1 = 8*L1^2*LA1*sind(Theta)/sqrt(3);
P5_1 = 4*L1^2*sind(Theta)^2;
f0_1 = P0_1^2 - P3_1;
f1_1 = 2*P0_1*P1_1 - P4_1;
f2_1 = 2*P0_1 + P1_1^2 - P5_1;
f3_1 = 2*P1_1;
R = roots([1 f3_1 f2_1 f1_1 f0_1]);
K1 = imag(R);
K2 = R(K1 == 0);
r = K2(K2>0);
end

% This function computes the interception angle bewteen two torus for
% section 2.
% inputs: z, the z coordinate of the section
%        L1, the length of the actuated link
%        L2, the length of the coupled link
%       LA1, the length of the equilateral triangle formed by the difference
%       between on the size of the triangle formed by the base and the
%       platform of the delta robot.
%
% outputs: Theta, the theta in which the interception of the two torus ocurred.
function [Theta] = Theta_interception_section2(L1, L2, LA1, z)
C1 = 6561*L1^16 - 26244*L1^14*L2^2 + 5832*L1^14*LA1^2 - 26244*L1^14*z^2 + 39366*L1^12*L2^4 - 26244*L1^12*L2^2*LA1^2 + 26244*L1^12*L2^2*z^2 - 5508*L1^12*LA1^4 - 32076*L1^12*LA1^2*z^2 + 39366*L1^12*z^4 - 26244*L1^10*L2^6 + 26244*L1^10*L2^4*LA1^2 + 26244*L1^10*L2^4*z^2 + 2268*L1^10*L2^2*LA1^4 + 52488*L1^10*L2^2*LA1^2*z^2 + 26244*L1^10*L2^2*z^4 - 2376*L1^10*LA1^6 + 11340*L1^10*LA1^4*z^2 + 61236*L1^10*LA1^2*z^4 - 26244*L1^10*z^6 + 6561*L1^8*L2^8 + 2916*L1^8*L2^6*LA1^2 - 26244*L1^8*L2^6*z^2 + 8586*L1^8*L2^4*LA1^4 + 37908*L1^8*L2^4*LA1^2*z^2 + 39366*L1^8*L2^4*z^4 + 3132*L1^8*L2^2*LA1^6 + 26892*L1^8*L2^2*LA1^4*z^2 + 8748*L1^8*L2^2*LA1^2*z^4 - 26244*L1^8*L2^2*z^6 + 2214*L1^8*LA1^8 + 13284*L1^8*LA1^6*z^2 + 3402*L1^8*LA1^4*z^4 - 49572*L1^8*LA1^2*z^6 + 6561*L1^8*z^8 - 8748*L1^6*L2^8*LA1^2 + 1944*L1^6*L2^6*LA1^4 + 11664*L1^6*L2^6*LA1^2*z^2 - 14472*L1^6*L2^4*LA1^6 - 43416*L1^6*L2^4*LA1^4*z^2 + 17496*L1^6*L2^4*LA1^2*z^4 + 1044*L1^6*L2^2*LA1^8 + 432*L1^6*L2^2*LA1^6*z^2 - 22680*L1^6*L2^2*LA1^4*z^4 - 34992*L1^6*L2^2*LA1^2*z^6 - 264*L1^6*LA1^10 - 4428*L1^6*LA1^8*z^2 - 18792*L1^6*LA1^6*z^4 - 18792*L1^6*LA1^4*z^6 + 14580*L1^6*LA1^2*z^8 + 4374*L1^4*L2^8*LA1^4 + 648*L1^4*L2^6*LA1^6 - 1944*L1^4*L2^6*LA1^4*z^2 + 954*L1^4*L2^4*LA1^8 + 1512*L1^4*L2^4*LA1^6*z^2 + 324*L1^4*L2^4*LA1^4*z^4 + 84*L1^4*L2^2*LA1^10 - 1188*L1^4*L2^2*LA1^8*z^2 - 8424*L1^4*L2^2*LA1^6*z^4 - 12312*L1^4*L2^2*LA1^4*z^6 - 68*L1^4*LA1^12 - 420*L1^4*LA1^10*z^2 + 378*L1^4*LA1^8*z^4 + 6264*L1^4*LA1^6*z^6 + 9558*L1^4*LA1^4*z^8 - 972*L1^2*L2^8*LA1^6 + 108*L1^2*L2^6*LA1^8 + 1296*L1^2*L2^6*LA1^6*z^2 + 324*L1^2*L2^4*LA1^10 + 1620*L1^2*L2^4*LA1^8*z^2 + 1944*L1^2*L2^4*LA1^6*z^4 - 108*L1^2*L2^2*LA1^12 - 1080*L1^2*L2^2*LA1^10*z^2 - 3564*L1^2*L2^2*LA1^8*z^4 - 3888*L1^2*L2^2*LA1^6*z^6 + 8*L1^2*LA1^14 + 132*L1^2*LA1^12*z^2 + 756*L1^2*LA1^10*z^4 + 1836*L1^2*LA1^8*z^6 + 1620*L1^2*LA1^6*z^8 + 81*L2^8*LA1^8 - 108*L2^6*LA1^10 - 324*L2^6*LA1^8*z^2 + 54*L2^4*LA1^12 + 324*L2^4*LA1^10*z^2 + 486*L2^4*LA1^8*z^4 - 12*L2^2*LA1^14 - 108*L2^2*LA1^12*z^2 - 324*L2^2*LA1^10*z^4 - 324*L2^2*LA1^8*z^6 + LA1^16 + 12*LA1^14*z^2 + 54*LA1^12*z^4 + 108*LA1^10*z^6 + 81*LA1^8*z^8;
C2 = 34992*3^(1/2)*L1^16 - 139968*3^(1/2)*L1^14*L2^2 + 38880*3^(1/2)*L1^14*LA1^2 - 139968*3^(1/2)*L1^14*z^2 + 209952*3^(1/2)*L1^12*L2^4 - 186624*3^(1/2)*L1^12*L2^2*LA1^2 + 139968*3^(1/2)*L1^12*L2^2*z^2 - 23328*3^(1/2)*L1^12*LA1^4 - 202176*3^(1/2)*L1^12*LA1^2*z^2 + 209952*3^(1/2)*L1^12*z^4 - 139968*3^(1/2)*L1^10*L2^6 + 186624*3^(1/2)*L1^10*L2^4*LA1^2 + 139968*3^(1/2)*L1^10*L2^4*z^2 - 10368*3^(1/2)*L1^10*L2^2*LA1^4 + 373248*3^(1/2)*L1^10*L2^2*LA1^2*z^2 + 139968*3^(1/2)*L1^10*L2^2*z^4 - 19872*3^(1/2)*L1^10*LA1^6 + 25920*3^(1/2)*L1^10*LA1^4*z^2 + 373248*3^(1/2)*L1^10*LA1^2*z^4 - 139968*3^(1/2)*L1^10*z^6 + 34992*3^(1/2)*L1^8*L2^8 + 31104*3^(1/2)*L1^8*L2^6*LA1^2 - 139968*3^(1/2)*L1^8*L2^6*z^2 + 147744*3^(1/2)*L1^8*L2^4*LA1^4 + 264384*3^(1/2)*L1^8*L2^4*LA1^2*z^2 + 209952*3^(1/2)*L1^8*L2^4*z^4 + 32832*3^(1/2)*L1^8*L2^2*LA1^6 + 202176*3^(1/2)*L1^8*L2^2*LA1^4*z^2 - 139968*3^(1/2)*L1^8*L2^2*z^6 + 9792*3^(1/2)*L1^8*LA1^8 + 88128*3^(1/2)*L1^8*LA1^6*z^2 + 85536*3^(1/2)*L1^8*LA1^4*z^4 - 295488*3^(1/2)*L1^8*LA1^2*z^6 + 34992*3^(1/2)*L1^8*z^8 - 69984*3^(1/2)*L1^6*L2^8*LA1^2 - 36288*3^(1/2)*L1^6*L2^6*LA1^4 + 124416*3^(1/2)*L1^6*L2^6*LA1^2*z^2 - 124416*3^(1/2)*L1^6*L2^4*LA1^6 - 331776*3^(1/2)*L1^6*L2^4*LA1^4*z^2 + 46656*3^(1/2)*L1^6*L2^4*LA1^2*z^4 + 576*3^(1/2)*L1^6*L2^2*LA1^8 - 13824*3^(1/2)*L1^6*L2^2*LA1^6*z^2 - 139968*3^(1/2)*L1^6*L2^2*LA1^4*z^4 - 186624*3^(1/2)*L1^6*L2^2*LA1^2*z^6 + 1440*3^(1/2)*L1^6*LA1^10 - 9792*3^(1/2)*L1^6*LA1^8*z^2 - 103680*3^(1/2)*L1^6*LA1^6*z^4 - 155520*3^(1/2)*L1^6*LA1^4*z^6 + 85536*3^(1/2)*L1^6*LA1^2*z^8 + 46656*3^(1/2)*L1^4*L2^8*LA1^4 + 19008*3^(1/2)*L1^4*L2^6*LA1^6 - 41472*3^(1/2)*L1^4*L2^6*LA1^4*z^2 + 864*3^(1/2)*L1^4*L2^4*LA1^8 - 6912*3^(1/2)*L1^4*L2^4*LA1^6*z^2 + 10368*3^(1/2)*L1^4*L2^4*LA1^4*z^4 + 3456*3^(1/2)*L1^4*L2^2*LA1^10 + 9792*3^(1/2)*L1^4*L2^2*LA1^8*z^2 - 29376*3^(1/2)*L1^4*L2^2*LA1^6*z^4 - 82944*3^(1/2)*L1^4*L2^2*LA1^4*z^6 - 992*3^(1/2)*L1^4*LA1^12 - 9024*3^(1/2)*L1^4*LA1^10*z^2 - 19872*3^(1/2)*L1^4*LA1^8*z^4 + 17280*3^(1/2)*L1^4*LA1^6*z^6 + 67392*3^(1/2)*L1^4*LA1^4*z^8 - 12960*3^(1/2)*L1^2*L2^8*LA1^6 + 3456*3^(1/2)*L1^2*L2^6*LA1^8 + 20736*3^(1/2)*L1^2*L2^6*LA1^6*z^2 + 2304*3^(1/2)*L1^2*L2^4*LA1^10 + 12096*3^(1/2)*L1^2*L2^4*LA1^8*z^2 + 15552*3^(1/2)*L1^2*L2^4*LA1^6*z^4 - 768*3^(1/2)*L1^2*L2^2*LA1^12 - 9216*3^(1/2)*L1^2*L2^2*LA1^10*z^2 - 34560*3^(1/2)*L1^2*L2^2*LA1^8*z^4 - 41472*3^(1/2)*L1^2*L2^2*LA1^6*z^6 + 32*3^(1/2)*L1^2*LA1^14 + 960*3^(1/2)*L1^2*LA1^12*z^2 + 6912*3^(1/2)*L1^2*LA1^10*z^4 + 19008*3^(1/2)*L1^2*LA1^8*z^6 + 18144*3^(1/2)*L1^2*LA1^6*z^8 + 1296*3^(1/2)*L2^8*LA1^8 - 1728*3^(1/2)*L2^6*LA1^10 - 5184*3^(1/2)*L2^6*LA1^8*z^2 + 864*3^(1/2)*L2^4*LA1^12 + 5184*3^(1/2)*L2^4*LA1^10*z^2 + 7776*3^(1/2)*L2^4*LA1^8*z^4 - 192*3^(1/2)*L2^2*LA1^14 - 1728*3^(1/2)*L2^2*LA1^12*z^2 - 5184*3^(1/2)*L2^2*LA1^10*z^4 - 5184*3^(1/2)*L2^2*LA1^8*z^6 + 16*3^(1/2)*LA1^16 + 192*3^(1/2)*LA1^14*z^2 + 864*3^(1/2)*LA1^12*z^4 + 1728*3^(1/2)*LA1^10*z^6 + 1296*3^(1/2)*LA1^8*z^8;
C3 = 52488*L1^16 - 209952*L1^14*L2^2 + 217728*L1^14*LA1^2 - 209952*L1^14*z^2 + 314928*L1^12*L2^4 - 1236384*L1^12*L2^2*LA1^2 + 209952*L1^12*L2^2*z^2 + 95904*L1^12*LA1^4 - 940896*L1^12*LA1^2*z^2 + 314928*L1^12*z^4 - 209952*L1^10*L2^6 + 1236384*L1^10*L2^4*LA1^2 + 209952*L1^10*L2^4*z^2 - 531360*L1^10*L2^2*LA1^4 + 2472768*L1^10*L2^2*LA1^2*z^2 + 209952*L1^10*L2^2*z^4 - 172800*L1^10*LA1^6 - 697248*L1^10*LA1^4*z^2 + 1516320*L1^10*LA1^2*z^4 - 209952*L1^10*z^6 + 52488*L1^8*L2^8 + 365472*L1^8*L2^6*LA1^2 - 209952*L1^8*L2^6*z^2 + 2463696*L1^8*L2^4*LA1^4 + 1671840*L1^8*L2^4*LA1^2*z^2 + 314928*L1^8*L2^4*z^4 + 370656*L1^8*L2^2*LA1^6 + 1645920*L1^8*L2^2*LA1^4*z^2 - 956448*L1^8*L2^2*LA1^2*z^4 - 209952*L1^8*L2^2*z^6 - 33552*L1^8*LA1^8 + 458784*L1^8*LA1^6*z^2 + 1551312*L1^8*LA1^4*z^4 - 1080864*L1^8*LA1^2*z^6 + 52488*L1^8*z^8 - 583200*L1^6*L2^8*LA1^2 - 1176768*L1^6*L2^6*LA1^4 + 1461888*L1^6*L2^6*LA1^2*z^2 - 1173312*L1^6*L2^4*LA1^6 - 2690496*L1^6*L2^4*LA1^4*z^2 - 886464*L1^6*L2^4*LA1^2*z^4 - 76896*L1^6*L2^2*LA1^8 - 314496*L1^6*L2^2*LA1^6*z^2 - 710208*L1^6*L2^2*LA1^4*z^4 - 279936*L1^6*L2^2*LA1^2*z^6 + 59520*L1^6*LA1^10 + 287136*L1^6*LA1^8*z^2 - 171072*L1^6*LA1^6*z^4 - 1394496*L1^6*LA1^4*z^6 + 287712*L1^6*LA1^2*z^8 + 610416*L1^4*L2^8*LA1^4 + 374976*L1^4*L2^6*LA1^6 - 782784*L1^4*L2^6*LA1^4*z^2 - 82224*L1^4*L2^4*LA1^8 - 271296*L1^4*L2^4*LA1^6*z^2 + 178848*L1^4*L2^4*LA1^4*z^4 + 52512*L1^4*L2^2*LA1^10 + 290016*L1^4*L2^2*LA1^8*z^2 + 247104*L1^4*L2^2*LA1^6*z^4 - 451008*L1^4*L2^2*LA1^4*z^6 - 11744*L1^4*LA1^12 - 142368*L1^4*LA1^10*z^2 - 487728*L1^4*LA1^8*z^4 - 350784*L1^4*LA1^6*z^6 + 444528*L1^4*LA1^4*z^8 - 220320*L1^2*L2^8*LA1^6 + 101088*L1^2*L2^6*LA1^8 + 425088*L1^2*L2^6*LA1^6*z^2 - 3168*L1^2*L2^4*LA1^10 + 6048*L1^2*L2^4*LA1^8*z^2 + 46656*L1^2*L2^4*LA1^6*z^4 + 1056*L1^2*L2^2*LA1^12 - 47808*L1^2*L2^2*LA1^10*z^2 - 315360*L1^2*L2^2*LA1^8*z^4 - 487296*L1^2*L2^2*LA1^6*z^6 - 1024*L1^2*LA1^14 - 480*L1^2*LA1^12*z^2 + 50976*L1^2*LA1^10*z^4 + 208224*L1^2*LA1^8*z^6 + 235872*L1^2*LA1^6*z^8 + 26568*L2^8*LA1^8 - 35424*L2^6*LA1^10 - 106272*L2^6*LA1^8*z^2 + 17712*L2^4*LA1^12 + 106272*L2^4*LA1^10*z^2 + 159408*L2^4*LA1^8*z^4 - 3936*L2^2*LA1^14 - 35424*L2^2*LA1^12*z^2 - 106272*L2^2*LA1^10*z^4 - 106272*L2^2*LA1^8*z^6 + 328*LA1^16 + 3936*LA1^14*z^2 + 17712*LA1^12*z^4 + 35424*LA1^10*z^6 + 26568*LA1^8*z^8;
C4 = 1912896*3^(1/2)*L1^14*L2^2 - 478224*3^(1/2)*L1^16 - 54432*3^(1/2)*L1^14*LA1^2 + 1912896*3^(1/2)*L1^14*z^2 - 2869344*3^(1/2)*L1^12*L2^4 - 311040*3^(1/2)*L1^12*L2^2*LA1^2 - 1912896*3^(1/2)*L1^12*L2^2*z^2 + 754272*3^(1/2)*L1^12*LA1^4 + 855360*3^(1/2)*L1^12*LA1^2*z^2 - 2869344*3^(1/2)*L1^12*z^4 + 1912896*3^(1/2)*L1^10*L2^6 + 311040*3^(1/2)*L1^10*L2^4*LA1^2 - 1912896*3^(1/2)*L1^10*L2^4*z^2 - 1752192*3^(1/2)*L1^10*L2^2*LA1^4 + 622080*3^(1/2)*L1^10*L2^2*LA1^2*z^2 - 1912896*3^(1/2)*L1^10*L2^2*z^4 - 127008*3^(1/2)*L1^10*LA1^6 - 2731968*3^(1/2)*L1^10*LA1^4*z^2 - 2239488*3^(1/2)*L1^10*LA1^2*z^4 + 1912896*3^(1/2)*L1^10*z^6 - 478224*3^(1/2)*L1^8*L2^8 + 528768*3^(1/2)*L1^8*L2^6*LA1^2 + 1912896*3^(1/2)*L1^8*L2^6*z^2 + 5653152*3^(1/2)*L1^8*L2^4*LA1^4 + 202176*3^(1/2)*L1^8*L2^4*LA1^2*z^2 - 2869344*3^(1/2)*L1^8*L2^4*z^4 + 454464*3^(1/2)*L1^8*L2^2*LA1^6 + 2130624*3^(1/2)*L1^8*L2^2*LA1^4*z^2 - 2861568*3^(1/2)*L1^8*L2^2*LA1^2*z^4 + 1912896*3^(1/2)*L1^8*L2^2*z^6 - 321984*3^(1/2)*L1^8*LA1^8 - 402624*3^(1/2)*L1^8*LA1^6*z^2 + 3351456*3^(1/2)*L1^8*LA1^4*z^4 + 2130624*3^(1/2)*L1^8*LA1^2*z^6 - 478224*3^(1/2)*L1^8*z^8 - 474336*3^(1/2)*L1^6*L2^8*LA1^2 - 3913920*3^(1/2)*L1^6*L2^6*LA1^4 + 2115072*3^(1/2)*L1^6*L2^6*LA1^2*z^2 - 1368576*3^(1/2)*L1^6*L2^4*LA1^6 - 2903040*3^(1/2)*L1^6*L2^4*LA1^4*z^2 - 3499200*3^(1/2)*L1^6*L2^4*LA1^2*z^4 - 84672*3^(1/2)*L1^6*L2^2*LA1^8 - 456192*3^(1/2)*L1^6*L2^2*LA1^6*z^2 - 285120*3^(1/2)*L1^6*L2^2*LA1^4*z^4 + 2550528*3^(1/2)*L1^6*L2^2*LA1^2*z^6 + 145440*3^(1/2)*L1^6*LA1^10 + 1153728*3^(1/2)*L1^6*LA1^8*z^2 + 1721088*3^(1/2)*L1^6*LA1^6*z^4 - 1524096*3^(1/2)*L1^6*LA1^4*z^6 - 692064*3^(1/2)*L1^6*LA1^2*z^8 + 1373760*3^(1/2)*L1^4*L2^8*LA1^4 + 952128*3^(1/2)*L1^4*L2^6*LA1^6 - 2115072*3^(1/2)*L1^4*L2^6*LA1^4*z^2 - 242208*3^(1/2)*L1^4*L2^4*LA1^8 - 393984*3^(1/2)*L1^4*L2^4*LA1^6*z^2 + 259200*3^(1/2)*L1^4*L2^4*LA1^4*z^4 + 3456*3^(1/2)*L1^4*L2^2*LA1^10 + 339264*3^(1/2)*L1^4*L2^2*LA1^8*z^2 + 1097280*3^(1/2)*L1^4*L2^2*LA1^6*z^4 + 331776*3^(1/2)*L1^4*L2^2*LA1^4*z^6 - 352*3^(1/2)*L1^4*LA1^12 - 197184*3^(1/2)*L1^4*LA1^10*z^2 - 1156896*3^(1/2)*L1^4*LA1^8*z^4 - 1655424*3^(1/2)*L1^4*LA1^6*z^6 + 150336*3^(1/2)*L1^4*LA1^4*z^8 - 686880*3^(1/2)*L1^2*L2^8*LA1^6 + 473472*3^(1/2)*L1^2*L2^6*LA1^8 + 1596672*3^(1/2)*L1^2*L2^6*LA1^6*z^2 - 168192*3^(1/2)*L1^2*L2^4*LA1^10 - 727488*3^(1/2)*L1^2*L2^4*LA1^8*z^2 - 668736*3^(1/2)*L1^2*L2^4*LA1^6*z^4 + 56064*3^(1/2)*L1^2*L2^2*LA1^12 + 258048*3^(1/2)*L1^2*L2^2*LA1^10*z^2 + 34560*3^(1/2)*L1^2*L2^2*LA1^8*z^4 - 705024*3^(1/2)*L1^2*L2^2*LA1^6*z^6 - 9056*3^(1/2)*L1^2*LA1^14 - 64320*3^(1/2)*L1^2*LA1^12*z^2 - 89856*3^(1/2)*L1^2*LA1^10*z^4 + 219456*3^(1/2)*L1^2*LA1^8*z^6 + 463968*3^(1/2)*L1^2*LA1^6*z^8 + 99792*3^(1/2)*L2^8*LA1^8 - 133056*3^(1/2)*L2^6*LA1^10 - 399168*3^(1/2)*L2^6*LA1^8*z^2 + 66528*3^(1/2)*L2^4*LA1^12 + 399168*3^(1/2)*L2^4*LA1^10*z^2 + 598752*3^(1/2)*L2^4*LA1^8*z^4 - 14784*3^(1/2)*L2^2*LA1^14 - 133056*3^(1/2)*L2^2*LA1^12*z^2 - 399168*3^(1/2)*L2^2*LA1^10*z^4 - 399168*3^(1/2)*L2^2*LA1^8*z^6 + 1232*3^(1/2)*LA1^16 + 14784*3^(1/2)*LA1^14*z^2 + 66528*3^(1/2)*LA1^12*z^4 + 133056*3^(1/2)*LA1^10*z^6 + 99792*3^(1/2)*LA1^8*z^8;
C5 = 5237136*L1^14*L2^2 - 1309284*L1^16 - 1298592*L1^14*LA1^2 + 5237136*L1^14*z^2 - 7855704*L1^12*L2^4 + 6045840*L1^12*L2^2*LA1^2 - 5237136*L1^12*L2^2*z^2 + 1680912*L1^12*LA1^4 + 6940080*L1^12*LA1^2*z^2 - 7855704*L1^12*z^4 + 5237136*L1^10*L2^6 - 6045840*L1^10*L2^4*LA1^2 - 5237136*L1^10*L2^4*z^2 - 5555952*L1^10*L2^2*LA1^4 - 12091680*L1^10*L2^2*LA1^2*z^2 - 5237136*L1^10*L2^2*z^4 + 1056672*L1^10*LA1^6 - 4410288*L1^10*LA1^4*z^2 - 13028688*L1^10*LA1^2*z^4 + 5237136*L1^10*z^6 - 1309284*L1^8*L2^8 - 851472*L1^8*L2^6*LA1^2 + 5237136*L1^8*L2^6*z^2 + 11624472*L1^8*L2^4*LA1^4 - 8643024*L1^8*L2^4*LA1^2*z^2 - 7855704*L1^8*L2^4*z^4 - 1820016*L1^8*L2^2*LA1^6 + 7347024*L1^8*L2^2*LA1^4*z^2 - 937008*L1^8*L2^2*LA1^2*z^4 + 5237136*L1^8*L2^2*z^6 - 1093464*L1^8*LA1^8 - 5696784*L1^8*LA1^6*z^2 + 2272536*L1^8*LA1^4*z^4 + 10431504*L1^8*LA1^2*z^6 - 1309284*L1^8*z^8 + 2150064*L1^6*L2^8*LA1^2 - 16057440*L1^6*L2^6*LA1^4 - 3405888*L1^6*L2^6*LA1^2*z^2 + 1875744*L1^6*L2^4*LA1^6 - 3330720*L1^6*L2^4*LA1^4*z^2 - 2682720*L1^6*L2^4*LA1^2*z^4 + 2319408*L1^6*L2^2*LA1^8 + 3855168*L1^6*L2^2*LA1^6*z^2 - 6130080*L1^6*L2^2*LA1^4*z^4 + 6982848*L1^6*L2^2*LA1^2*z^6 - 98400*L1^6*LA1^10 + 2474928*L1^6*LA1^8*z^2 + 9302688*L1^6*LA1^6*z^4 + 1962144*L1^6*LA1^4*z^6 - 3044304*L1^6*LA1^2*z^8 + 4902120*L1^4*L2^8*LA1^4 + 2347488*L1^4*L2^6*LA1^6 - 7312032*L1^4*L2^6*LA1^4*z^2 + 187992*L1^4*L2^4*LA1^8 + 4535136*L1^4*L2^4*LA1^6*z^2 - 1587600*L1^4*L2^4*LA1^4*z^4 - 1492944*L1^4*L2^2*LA1^10 - 5535216*L1^4*L2^2*LA1^8*z^2 - 1334880*L1^4*L2^2*LA1^6*z^4 + 5502816*L1^4*L2^2*LA1^4*z^6 + 287248*L1^4*LA1^12 + 1218576*L1^4*LA1^10*z^2 - 611496*L1^4*LA1^8*z^4 - 5547744*L1^4*LA1^6*z^6 - 1505304*L1^4*LA1^4*z^8 - 3790800*L1^2*L2^8*LA1^6 + 3590352*L1^2*L2^6*LA1^8 + 10487232*L1^2*L2^6*LA1^6*z^2 - 1905552*L1^2*L2^4*LA1^10 - 8622288*L1^2*L2^4*LA1^8*z^2 - 8716896*L1^2*L2^4*LA1^6*z^4 + 635184*L1^2*L2^2*LA1^12 + 3937248*L1^2*L2^2*LA1^10*z^2 + 6473520*L1^2*L2^2*LA1^8*z^4 + 1135296*L1^2*L2^2*LA1^6*z^6 - 86176*L1^2*LA1^14 - 742800*L1^2*LA1^12*z^2 - 2031696*L1^2*LA1^10*z^4 - 1441584*L1^2*LA1^8*z^6 + 885168*L1^2*LA1^6*z^8 + 655452*L2^8*LA1^8 - 873936*L2^6*LA1^10 - 2621808*L2^6*LA1^8*z^2 + 436968*L2^4*LA1^12 + 2621808*L2^4*LA1^10*z^2 + 3932712*L2^4*LA1^8*z^4 - 97104*L2^2*LA1^14 - 873936*L2^2*LA1^12*z^2 - 2621808*L2^2*LA1^10*z^4 - 2621808*L2^2*LA1^8*z^6 + 8092*LA1^16 + 97104*LA1^14*z^2 + 436968*LA1^12*z^4 + 873936*LA1^10*z^6 + 655452*LA1^8*z^8;
C6 = 2834352*3^(1/2)*L1^16 - 11337408*3^(1/2)*L1^14*L2^2 - 396576*3^(1/2)*L1^14*LA1^2 - 11337408*3^(1/2)*L1^14*z^2 + 17006112*3^(1/2)*L1^12*L2^4 + 6158592*3^(1/2)*L1^12*L2^2*LA1^2 + 11337408*3^(1/2)*L1^12*L2^2*z^2 - 3569184*3^(1/2)*L1^12*LA1^4 - 2192832*3^(1/2)*L1^12*LA1^2*z^2 + 17006112*3^(1/2)*L1^12*z^4 - 11337408*3^(1/2)*L1^10*L2^6 - 6158592*3^(1/2)*L1^10*L2^4*LA1^2 + 11337408*3^(1/2)*L1^10*L2^4*z^2 + 777600*3^(1/2)*L1^10*L2^2*LA1^4 - 12317184*3^(1/2)*L1^10*L2^2*LA1^2*z^2 + 11337408*3^(1/2)*L1^10*L2^2*z^4 + 2392416*3^(1/2)*L1^10*LA1^6 + 13545792*3^(1/2)*L1^10*LA1^4*z^2 + 8957952*3^(1/2)*L1^10*LA1^2*z^4 - 11337408*3^(1/2)*L1^10*z^6 + 2834352*3^(1/2)*L1^8*L2^8 - 4572288*3^(1/2)*L1^8*L2^6*LA1^2 - 11337408*3^(1/2)*L1^8*L2^6*z^2 - 10800864*3^(1/2)*L1^8*L2^4*LA1^4 - 6951744*3^(1/2)*L1^8*L2^4*LA1^2*z^2 + 17006112*3^(1/2)*L1^8*L2^4*z^4 - 6132672*3^(1/2)*L1^8*L2^2*LA1^6 + 11150784*3^(1/2)*L1^8*L2^2*LA1^4*z^2 + 21275136*3^(1/2)*L1^8*L2^2*LA1^2*z^4 - 11337408*3^(1/2)*L1^8*L2^2*z^6 + 634176*3^(1/2)*L1^8*LA1^8 - 5054400*3^(1/2)*L1^8*LA1^6*z^2 - 17332704*3^(1/2)*L1^8*LA1^4*z^4 - 9751104*3^(1/2)*L1^8*LA1^2*z^6 + 2834352*3^(1/2)*L1^8*z^8 + 4968864*3^(1/2)*L1^6*L2^8*LA1^2 - 7542720*3^(1/2)*L1^6*L2^6*LA1^4 - 18289152*3^(1/2)*L1^6*L2^6*LA1^2*z^2 + 8584704*3^(1/2)*L1^6*L2^4*LA1^6 - 2737152*3^(1/2)*L1^6*L2^4*LA1^4*z^2 + 25054272*3^(1/2)*L1^6*L2^4*LA1^2*z^4 + 6156864*3^(1/2)*L1^6*L2^2*LA1^8 + 11985408*3^(1/2)*L1^6*L2^2*LA1^6*z^2 - 19922112*3^(1/2)*L1^6*L2^2*LA1^4*z^4 - 15116544*3^(1/2)*L1^6*L2^2*LA1^2*z^6 - 1341792*3^(1/2)*L1^6*LA1^10 - 4221504*3^(1/2)*L1^6*LA1^8*z^2 + 1804032*3^(1/2)*L1^6*LA1^6*z^4 + 8304768*3^(1/2)*L1^6*LA1^4*z^6 + 3382560*3^(1/2)*L1^6*LA1^2*z^8 + 2846016*3^(1/2)*L1^4*L2^8*LA1^4 - 1238976*3^(1/2)*L1^4*L2^6*LA1^6 - 2115072*3^(1/2)*L1^4*L2^6*LA1^4*z^2 + 2475360*3^(1/2)*L1^4*L2^4*LA1^8 + 13457664*3^(1/2)*L1^4*L2^4*LA1^6*z^2 - 5256576*3^(1/2)*L1^4*L2^4*LA1^4*z^4 - 3328128*3^(1/2)*L1^4*L2^2*LA1^10 - 15187392*3^(1/2)*L1^4*L2^2*LA1^8*z^2 - 13784256*3^(1/2)*L1^4*L2^2*LA1^6*z^4 + 5474304*3^(1/2)*L1^4*L2^2*LA1^4*z^6 + 619296*3^(1/2)*L1^4*LA1^12 + 3960000*3^(1/2)*L1^4*LA1^10*z^2 + 6933600*3^(1/2)*L1^4*LA1^8*z^4 + 1565568*3^(1/2)*L1^4*LA1^6*z^6 - 948672*3^(1/2)*L1^4*LA1^4*z^8 - 3973536*3^(1/2)*L1^2*L2^8*LA1^6 + 4717440*3^(1/2)*L1^2*L2^6*LA1^8 + 12628224*3^(1/2)*L1^2*L2^6*LA1^6*z^2 - 2951424*3^(1/2)*L1^2*L2^4*LA1^10 - 13535424*3^(1/2)*L1^2*L2^4*LA1^8*z^2 - 14043456*3^(1/2)*L1^2*L2^4*LA1^6*z^4 + 983808*3^(1/2)*L1^2*L2^2*LA1^12 + 6580224*3^(1/2)*L1^2*L2^2*LA1^10*z^2 + 12918528*3^(1/2)*L1^2*L2^2*LA1^8*z^4 + 6096384*3^(1/2)*L1^2*L2^2*LA1^6*z^6 - 125664*3^(1/2)*L1^2*LA1^14 - 1157184*3^(1/2)*L1^2*LA1^12*z^2 - 3628800*3^(1/2)*L1^2*LA1^10*z^4 - 4100544*3^(1/2)*L1^2*LA1^8*z^6 - 707616*3^(1/2)*L1^2*LA1^6*z^8 + 789264*3^(1/2)*L2^8*LA1^8 - 1052352*3^(1/2)*L2^6*LA1^10 - 3157056*3^(1/2)*L2^6*LA1^8*z^2 + 526176*3^(1/2)*L2^4*LA1^12 + 3157056*3^(1/2)*L2^4*LA1^10*z^2 + 4735584*3^(1/2)*L2^4*LA1^8*z^4 - 116928*3^(1/2)*L2^2*LA1^14 - 1052352*3^(1/2)*L2^2*LA1^12*z^2 - 3157056*3^(1/2)*L2^2*LA1^10*z^4 - 3157056*3^(1/2)*L2^2*LA1^8*z^6 + 9744*3^(1/2)*LA1^16 + 116928*3^(1/2)*LA1^14*z^2 + 526176*3^(1/2)*LA1^12*z^4 + 1052352*3^(1/2)*LA1^10*z^6 + 789264*3^(1/2)*LA1^8*z^8;
C7 = 6339384*L1^16 - 25357536*L1^14*L2^2 + 902016*L1^14*LA1^2 - 25357536*L1^14*z^2 + 38036304*L1^12*L2^4 + 3040416*L1^12*L2^2*LA1^2 + 25357536*L1^12*L2^2*z^2 - 7498656*L1^12*LA1^4 - 12060576*L1^12*LA1^2*z^2 + 38036304*L1^12*z^4 - 25357536*L1^10*L2^6 - 3040416*L1^10*L2^4*LA1^2 + 25357536*L1^10*L2^4*z^2 + 3828384*L1^10*L2^2*LA1^4 - 6080832*L1^10*L2^2*LA1^2*z^2 + 25357536*L1^10*L2^2*z^4 + 3089664*L1^10*LA1^6 + 25974432*L1^10*LA1^4*z^2 + 30769632*L1^10*LA1^2*z^4 - 25357536*L1^10*z^6 + 6339384*L1^8*L2^8 - 6648480*L1^8*L2^6*LA1^2 - 25357536*L1^8*L2^6*z^2 - 20659536*L1^8*L2^4*LA1^4 - 1236384*L1^8*L2^4*LA1^2*z^2 + 38036304*L1^8*L2^4*z^4 - 8796384*L1^8*L2^2*LA1^6 + 20313504*L1^8*L2^2*LA1^4*z^2 + 36850464*L1^8*L2^2*LA1^2*z^4 - 25357536*L1^8*L2^2*z^6 + 1861776*L1^8*LA1^8 - 3700512*L1^8*LA1^6*z^2 - 28705104*L1^8*LA1^4*z^4 - 28965600*L1^8*LA1^2*z^6 + 6339384*L1^8*z^8 + 5746464*L1^6*L2^8*LA1^2 - 5832000*L1^6*L2^6*LA1^4 - 26593920*L1^6*L2^6*LA1^2*z^2 + 10753344*L1^6*L2^4*LA1^6 - 11036736*L1^6*L2^4*LA1^4*z^2 + 45302976*L1^6*L2^4*LA1^2*z^4 + 9396576*L1^6*L2^2*LA1^8 + 18258048*L1^6*L2^2*LA1^6*z^2 - 34416576*L1^6*L2^2*LA1^4*z^4 - 33810048*L1^6*L2^2*LA1^2*z^6 - 2211456*L1^6*LA1^10 - 8680608*L1^6*LA1^8*z^2 - 4017600*L1^6*LA1^6*z^4 + 9481536*L1^6*LA1^4*z^6 + 9354528*L1^6*LA1^2*z^8 + 3567888*L1^4*L2^8*LA1^4 - 2821824*L1^4*L2^6*LA1^6 - 1000512*L1^4*L2^6*LA1^4*z^2 + 4161456*L1^4*L2^4*LA1^8 + 20606400*L1^4*L2^4*LA1^6*z^2 - 7954848*L1^4*L2^4*LA1^4*z^4 - 4870176*L1^4*L2^2*LA1^10 - 23000544*L1^4*L2^2*LA1^8*z^2 - 23623488*L1^4*L2^2*LA1^6*z^4 + 4639680*L1^4*L2^2*LA1^4*z^6 + 893152*L1^4*LA1^12 + 5952288*L1^4*LA1^10*z^2 + 11681712*L1^4*LA1^8*z^4 + 5838912*L1^4*LA1^6*z^6 + 747792*L1^4*LA1^4*z^8 - 5233248*L1^2*L2^8*LA1^6 + 6375456*L1^2*L2^6*LA1^8 + 16910208*L1^2*L2^6*LA1^6*z^2 - 4049568*L1^2*L2^4*LA1^10 - 18592416*L1^2*L2^4*LA1^8*z^2 - 19331136*L1^2*L2^4*LA1^6*z^4 + 1349856*L1^2*L2^2*LA1^12 + 9084096*L1^2*L2^2*LA1^10*z^2 + 18058464*L1^2*L2^2*LA1^8*z^4 + 8864640*L1^2*L2^2*LA1^6*z^6 - 171520*L1^2*LA1^14 - 1588512*L1^2*LA1^12*z^2 - 5034528*L1^2*LA1^10*z^4 - 5841504*L1^2*LA1^8*z^6 - 1210464*L1^2*LA1^6*z^8 + 1056888*L2^8*LA1^8 - 1409184*L2^6*LA1^10 - 4227552*L2^6*LA1^8*z^2 + 704592*L2^4*LA1^12 + 4227552*L2^4*LA1^10*z^2 + 6341328*L2^4*LA1^8*z^4 - 156576*L2^2*LA1^14 - 1409184*L2^2*LA1^12*z^2 - 4227552*L2^2*LA1^10*z^4 - 4227552*L2^2*LA1^8*z^6 + 13048*LA1^16 + 156576*LA1^14*z^2 + 704592*LA1^12*z^4 + 1409184*LA1^10*z^6 + 1056888*LA1^8*z^8;
C8 = 34385472*3^(1/2)*L1^14*L2^2 - 8596368*3^(1/2)*L1^16 - 303264*3^(1/2)*L1^14*LA1^2 + 34385472*3^(1/2)*L1^14*z^2 - 51578208*3^(1/2)*L1^12*L2^4 - 9642240*3^(1/2)*L1^12*L2^2*LA1^2 - 34385472*3^(1/2)*L1^12*L2^2*z^2 + 11578464*3^(1/2)*L1^12*LA1^4 + 12674880*3^(1/2)*L1^12*LA1^2*z^2 - 51578208*3^(1/2)*L1^12*z^4 + 34385472*3^(1/2)*L1^10*L2^6 + 9642240*3^(1/2)*L1^10*L2^4*LA1^2 - 34385472*3^(1/2)*L1^10*L2^4*z^2 - 13405824*3^(1/2)*L1^10*L2^2*LA1^4 + 19284480*3^(1/2)*L1^10*L2^2*LA1^2*z^2 - 34385472*3^(1/2)*L1^10*L2^2*z^4 - 4578336*3^(1/2)*L1^10*LA1^6 - 42088896*3^(1/2)*L1^10*LA1^4*z^2 - 36205056*3^(1/2)*L1^10*LA1^2*z^4 + 34385472*3^(1/2)*L1^10*z^6 - 8596368*3^(1/2)*L1^8*L2^8 + 10855296*3^(1/2)*L1^8*L2^6*LA1^2 + 34385472*3^(1/2)*L1^8*L2^6*z^2 + 55357344*3^(1/2)*L1^8*L2^4*LA1^4 + 9035712*3^(1/2)*L1^8*L2^4*LA1^2*z^2 - 51578208*3^(1/2)*L1^8*L2^4*z^4 + 12909888*3^(1/2)*L1^8*L2^2*LA1^6 - 6702912*3^(1/2)*L1^8*L2^2*LA1^4*z^2 - 55489536*3^(1/2)*L1^8*L2^2*LA1^2*z^4 + 34385472*3^(1/2)*L1^8*L2^2*z^6 - 3457728*3^(1/2)*L1^8*LA1^8 + 4283712*3^(1/2)*L1^8*LA1^6*z^2 + 51064992*3^(1/2)*L1^8*LA1^4*z^4 + 35598528*3^(1/2)*L1^8*LA1^2*z^6 - 8596368*3^(1/2)*L1^8*z^8 - 10552032*3^(1/2)*L1^6*L2^8*LA1^2 - 14281920*3^(1/2)*L1^6*L2^6*LA1^4 + 43421184*3^(1/2)*L1^6*L2^6*LA1^2*z^2 - 22021632*3^(1/2)*L1^6*L2^4*LA1^6 - 10782720*3^(1/2)*L1^6*L2^4*LA1^4*z^2 - 66951360*3^(1/2)*L1^6*L2^4*LA1^2*z^4 - 10862784*3^(1/2)*L1^6*L2^2*LA1^8 - 22961664*3^(1/2)*L1^6*L2^2*LA1^6*z^2 + 33307200*3^(1/2)*L1^6*L2^2*LA1^4*z^4 + 45847296*3^(1/2)*L1^6*L2^2*LA1^2*z^6 + 3232800*3^(1/2)*L1^6*LA1^10 + 15258816*3^(1/2)*L1^6*LA1^8*z^2 + 10596096*3^(1/2)*L1^6*LA1^6*z^4 - 22177152*3^(1/2)*L1^6*LA1^4*z^6 - 11765088*3^(1/2)*L1^6*LA1^2*z^8 + 4173120*3^(1/2)*L1^4*L2^8*LA1^4 + 8444736*3^(1/2)*L1^4*L2^6*LA1^6 - 10658304*3^(1/2)*L1^4*L2^6*LA1^4*z^2 - 5834016*3^(1/2)*L1^4*L2^4*LA1^8 - 25083648*3^(1/2)*L1^4*L2^4*LA1^6*z^2 + 10419840*3^(1/2)*L1^4*L2^4*LA1^4*z^4 + 5519232*3^(1/2)*L1^4*L2^2*LA1^10 + 27540288*3^(1/2)*L1^4*L2^2*LA1^8*z^2 + 31095360*3^(1/2)*L1^4*L2^2*LA1^6*z^4 - 5557248*3^(1/2)*L1^4*L2^2*LA1^4*z^6 - 1019744*3^(1/2)*L1^4*LA1^12 - 7844928*3^(1/2)*L1^4*LA1^10*z^2 - 19356192*3^(1/2)*L1^4*LA1^8*z^4 - 14456448*3^(1/2)*L1^4*LA1^6*z^6 + 1622592*3^(1/2)*L1^4*LA1^4*z^8 + 2008800*3^(1/2)*L1^2*L2^8*LA1^6 - 4599936*3^(1/2)*L1^2*L2^6*LA1^8 - 10181376*3^(1/2)*L1^2*L2^6*LA1^6*z^2 + 3707136*3^(1/2)*L1^2*L2^4*LA1^10 + 17285184*3^(1/2)*L1^2*L2^4*LA1^8*z^2 + 18491328*3^(1/2)*L1^2*L2^4*LA1^6*z^4 - 1235712*3^(1/2)*L1^2*L2^2*LA1^12 - 9022464*3^(1/2)*L1^2*L2^2*LA1^10*z^2 - 20770560*3^(1/2)*L1^2*L2^2*LA1^8*z^4 - 14473728*3^(1/2)*L1^2*L2^2*LA1^6*z^6 + 145568*3^(1/2)*L1^2*LA1^14 + 1464000*3^(1/2)*L1^2*LA1^12*z^2 + 5315328*3^(1/2)*L1^2*LA1^10*z^4 + 8085312*3^(1/2)*L1^2*LA1^8*z^6 + 4154976*3^(1/2)*L1^2*LA1^6*z^8 - 636336*3^(1/2)*L2^8*LA1^8 + 848448*3^(1/2)*L2^6*LA1^10 + 2545344*3^(1/2)*L2^6*LA1^8*z^2 - 424224*3^(1/2)*L2^4*LA1^12 - 2545344*3^(1/2)*L2^4*LA1^10*z^2 - 3818016*3^(1/2)*L2^4*LA1^8*z^4 + 94272*3^(1/2)*L2^2*LA1^14 + 848448*3^(1/2)*L2^2*LA1^12*z^2 + 2545344*3^(1/2)*L2^2*LA1^10*z^4 + 2545344*3^(1/2)*L2^2*LA1^8*z^6 - 7856*3^(1/2)*LA1^16 - 94272*3^(1/2)*LA1^14*z^2 - 424224*3^(1/2)*LA1^12*z^4 - 848448*3^(1/2)*LA1^10*z^6 - 636336*3^(1/2)*LA1^8*z^8;
C9 = 33994728*L1^14*L2^2 - 8498682*L1^16 + 4825008*L1^14*LA1^2 + 33994728*L1^14*z^2 - 50992092*L1^12*L2^4 - 40281624*L1^12*L2^2*LA1^2 - 33994728*L1^12*L2^2*z^2 + 13694184*L1^12*LA1^4 - 7968456*L1^12*LA1^2*z^2 - 50992092*L1^12*z^4 + 33994728*L1^10*L2^6 + 40281624*L1^10*L2^4*LA1^2 - 33994728*L1^10*L2^4*z^2 - 14149080*L1^10*L2^2*LA1^4 + 80563248*L1^10*L2^2*LA1^2*z^2 - 33994728*L1^10*L2^2*z^4 - 10430640*L1^10*LA1^6 - 57432888*L1^10*LA1^4*z^2 - 5044680*L1^10*LA1^2*z^4 + 33994728*L1^10*z^6 - 8498682*L1^8*L2^8 + 20981592*L1^8*L2^6*LA1^2 + 33994728*L1^8*L2^6*z^2 + 83669436*L1^8*L2^4*LA1^4 + 49931640*L1^8*L2^4*LA1^2*z^2 - 50992092*L1^8*L2^4*z^4 + 25710696*L1^8*L2^2*LA1^6 - 2679480*L1^8*L2^2*LA1^4*z^2 - 85607928*L1^8*L2^2*LA1^2*z^4 + 33994728*L1^8*L2^2*z^6 - 3008412*L1^8*LA1^8 + 22578264*L1^8*LA1^6*z^2 + 84467772*L1^8*LA1^4*z^4 + 14694696*L1^8*LA1^2*z^6 - 8498682*L1^8*z^8 - 25806600*L1^6*L2^8*LA1^2 - 3140208*L1^6*L2^6*LA1^4 + 83926368*L1^6*L2^6*LA1^2*z^2 - 48263472*L1^6*L2^4*LA1^6 - 41939856*L1^6*L2^4*LA1^4*z^2 - 96939504*L1^6*L2^4*LA1^2*z^4 - 20211336*L1^6*L2^2*LA1^8 - 42602976*L1^6*L2^2*LA1^6*z^2 + 48220272*L1^6*L2^2*LA1^4*z^4 + 45326304*L1^6*L2^2*LA1^2*z^6 + 5330640*L1^6*LA1^10 + 19559736*L1^6*LA1^8*z^2 - 5711472*L1^6*LA1^6*z^4 - 51413616*L1^6*LA1^4*z^6 - 6506568*L1^6*LA1^2*z^8 + 3852036*L1^4*L2^8*LA1^4 + 11643696*L1^4*L2^6*LA1^6 - 10172304*L1^4*L2^6*LA1^4*z^2 - 9324324*L1^4*L2^4*LA1^8 - 46259856*L1^4*L2^4*LA1^6*z^2 + 19473048*L1^4*L2^4*LA1^4*z^4 + 11045112*L1^4*L2^2*LA1^10 + 51766056*L1^4*L2^2*LA1^8*z^2 + 47946384*L1^4*L2^2*LA1^6*z^4 - 23837328*L1^4*L2^2*LA1^4*z^6 - 2088344*L1^4*LA1^12 - 14802648*L1^4*LA1^10*z^2 - 31243428*L1^4*LA1^8*z^4 - 13330224*L1^4*LA1^6*z^6 + 10684548*L1^4*LA1^4*z^8 + 7293240*L1^2*L2^8*LA1^6 - 11922552*L1^2*L2^6*LA1^8 - 28773792*L1^2*L2^6*LA1^6*z^2 + 8681112*L1^2*L2^4*LA1^10 + 40230648*L1^2*L2^4*LA1^8*z^2 + 42561936*L1^2*L2^4*LA1^6*z^4 - 2893704*L1^2*L2^2*LA1^12 - 20470608*L1^2*L2^2*LA1^10*z^2 - 44693640*L1^2*L2^2*LA1^8*z^4 - 27975456*L1^2*L2^2*LA1^6*z^6 + 351536*L1^2*LA1^14 + 3419160*L1^2*LA1^12*z^2 + 11789496*L1^2*LA1^10*z^4 + 16385544*L1^2*LA1^8*z^6 + 6894072*L1^2*LA1^6*z^8 - 1798362*L2^8*LA1^8 + 2397816*L2^6*LA1^10 + 7193448*L2^6*LA1^8*z^2 - 1198908*L2^4*LA1^12 - 7193448*L2^4*LA1^10*z^2 - 10790172*L2^4*LA1^8*z^4 + 266424*L2^2*LA1^14 + 2397816*L2^2*LA1^12*z^2 + 7193448*L2^2*LA1^10*z^4 + 7193448*L2^2*LA1^8*z^6 - 22202*LA1^16 - 266424*LA1^14*z^2 - 1198908*LA1^12*z^4 - 2397816*LA1^10*z^6 - 1798362*LA1^8*z^8;
C10 = 8596368*3^(1/2)*L1^16 - 34385472*3^(1/2)*L1^14*L2^2 + 303264*3^(1/2)*L1^14*LA1^2 - 34385472*3^(1/2)*L1^14*z^2 + 51578208*3^(1/2)*L1^12*L2^4 + 9642240*3^(1/2)*L1^12*L2^2*LA1^2 + 34385472*3^(1/2)*L1^12*L2^2*z^2 - 11578464*3^(1/2)*L1^12*LA1^4 - 12674880*3^(1/2)*L1^12*LA1^2*z^2 + 51578208*3^(1/2)*L1^12*z^4 - 34385472*3^(1/2)*L1^10*L2^6 - 9642240*3^(1/2)*L1^10*L2^4*LA1^2 + 34385472*3^(1/2)*L1^10*L2^4*z^2 + 13405824*3^(1/2)*L1^10*L2^2*LA1^4 - 19284480*3^(1/2)*L1^10*L2^2*LA1^2*z^2 + 34385472*3^(1/2)*L1^10*L2^2*z^4 + 4578336*3^(1/2)*L1^10*LA1^6 + 42088896*3^(1/2)*L1^10*LA1^4*z^2 + 36205056*3^(1/2)*L1^10*LA1^2*z^4 - 34385472*3^(1/2)*L1^10*z^6 + 8596368*3^(1/2)*L1^8*L2^8 - 10855296*3^(1/2)*L1^8*L2^6*LA1^2 - 34385472*3^(1/2)*L1^8*L2^6*z^2 - 55357344*3^(1/2)*L1^8*L2^4*LA1^4 - 9035712*3^(1/2)*L1^8*L2^4*LA1^2*z^2 + 51578208*3^(1/2)*L1^8*L2^4*z^4 - 12909888*3^(1/2)*L1^8*L2^2*LA1^6 + 6702912*3^(1/2)*L1^8*L2^2*LA1^4*z^2 + 55489536*3^(1/2)*L1^8*L2^2*LA1^2*z^4 - 34385472*3^(1/2)*L1^8*L2^2*z^6 + 3457728*3^(1/2)*L1^8*LA1^8 - 4283712*3^(1/2)*L1^8*LA1^6*z^2 - 51064992*3^(1/2)*L1^8*LA1^4*z^4 - 35598528*3^(1/2)*L1^8*LA1^2*z^6 + 8596368*3^(1/2)*L1^8*z^8 + 10552032*3^(1/2)*L1^6*L2^8*LA1^2 + 14281920*3^(1/2)*L1^6*L2^6*LA1^4 - 43421184*3^(1/2)*L1^6*L2^6*LA1^2*z^2 + 22021632*3^(1/2)*L1^6*L2^4*LA1^6 + 10782720*3^(1/2)*L1^6*L2^4*LA1^4*z^2 + 66951360*3^(1/2)*L1^6*L2^4*LA1^2*z^4 + 10862784*3^(1/2)*L1^6*L2^2*LA1^8 + 22961664*3^(1/2)*L1^6*L2^2*LA1^6*z^2 - 33307200*3^(1/2)*L1^6*L2^2*LA1^4*z^4 - 45847296*3^(1/2)*L1^6*L2^2*LA1^2*z^6 - 3232800*3^(1/2)*L1^6*LA1^10 - 15258816*3^(1/2)*L1^6*LA1^8*z^2 - 10596096*3^(1/2)*L1^6*LA1^6*z^4 + 22177152*3^(1/2)*L1^6*LA1^4*z^6 + 11765088*3^(1/2)*L1^6*LA1^2*z^8 - 4173120*3^(1/2)*L1^4*L2^8*LA1^4 - 8444736*3^(1/2)*L1^4*L2^6*LA1^6 + 10658304*3^(1/2)*L1^4*L2^6*LA1^4*z^2 + 5834016*3^(1/2)*L1^4*L2^4*LA1^8 + 25083648*3^(1/2)*L1^4*L2^4*LA1^6*z^2 - 10419840*3^(1/2)*L1^4*L2^4*LA1^4*z^4 - 5519232*3^(1/2)*L1^4*L2^2*LA1^10 - 27540288*3^(1/2)*L1^4*L2^2*LA1^8*z^2 - 31095360*3^(1/2)*L1^4*L2^2*LA1^6*z^4 + 5557248*3^(1/2)*L1^4*L2^2*LA1^4*z^6 + 1019744*3^(1/2)*L1^4*LA1^12 + 7844928*3^(1/2)*L1^4*LA1^10*z^2 + 19356192*3^(1/2)*L1^4*LA1^8*z^4 + 14456448*3^(1/2)*L1^4*LA1^6*z^6 - 1622592*3^(1/2)*L1^4*LA1^4*z^8 - 2008800*3^(1/2)*L1^2*L2^8*LA1^6 + 4599936*3^(1/2)*L1^2*L2^6*LA1^8 + 10181376*3^(1/2)*L1^2*L2^6*LA1^6*z^2 - 3707136*3^(1/2)*L1^2*L2^4*LA1^10 - 17285184*3^(1/2)*L1^2*L2^4*LA1^8*z^2 - 18491328*3^(1/2)*L1^2*L2^4*LA1^6*z^4 + 1235712*3^(1/2)*L1^2*L2^2*LA1^12 + 9022464*3^(1/2)*L1^2*L2^2*LA1^10*z^2 + 20770560*3^(1/2)*L1^2*L2^2*LA1^8*z^4 + 14473728*3^(1/2)*L1^2*L2^2*LA1^6*z^6 - 145568*3^(1/2)*L1^2*LA1^14 - 1464000*3^(1/2)*L1^2*LA1^12*z^2 - 5315328*3^(1/2)*L1^2*LA1^10*z^4 - 8085312*3^(1/2)*L1^2*LA1^8*z^6 - 4154976*3^(1/2)*L1^2*LA1^6*z^8 + 636336*3^(1/2)*L2^8*LA1^8 - 848448*3^(1/2)*L2^6*LA1^10 - 2545344*3^(1/2)*L2^6*LA1^8*z^2 + 424224*3^(1/2)*L2^4*LA1^12 + 2545344*3^(1/2)*L2^4*LA1^10*z^2 + 3818016*3^(1/2)*L2^4*LA1^8*z^4 - 94272*3^(1/2)*L2^2*LA1^14 - 848448*3^(1/2)*L2^2*LA1^12*z^2 - 2545344*3^(1/2)*L2^2*LA1^10*z^4 - 2545344*3^(1/2)*L2^2*LA1^8*z^6 + 7856*3^(1/2)*LA1^16 + 94272*3^(1/2)*LA1^14*z^2 + 424224*3^(1/2)*LA1^12*z^4 + 848448*3^(1/2)*LA1^10*z^6 + 636336*3^(1/2)*LA1^8*z^8;
C11 = 6339384*L1^16 - 25357536*L1^14*L2^2 + 902016*L1^14*LA1^2 - 25357536*L1^14*z^2 + 38036304*L1^12*L2^4 + 3040416*L1^12*L2^2*LA1^2 + 25357536*L1^12*L2^2*z^2 - 7498656*L1^12*LA1^4 - 12060576*L1^12*LA1^2*z^2 + 38036304*L1^12*z^4 - 25357536*L1^10*L2^6 - 3040416*L1^10*L2^4*LA1^2 + 25357536*L1^10*L2^4*z^2 + 3828384*L1^10*L2^2*LA1^4 - 6080832*L1^10*L2^2*LA1^2*z^2 + 25357536*L1^10*L2^2*z^4 + 3089664*L1^10*LA1^6 + 25974432*L1^10*LA1^4*z^2 + 30769632*L1^10*LA1^2*z^4 - 25357536*L1^10*z^6 + 6339384*L1^8*L2^8 - 6648480*L1^8*L2^6*LA1^2 - 25357536*L1^8*L2^6*z^2 - 20659536*L1^8*L2^4*LA1^4 - 1236384*L1^8*L2^4*LA1^2*z^2 + 38036304*L1^8*L2^4*z^4 - 8796384*L1^8*L2^2*LA1^6 + 20313504*L1^8*L2^2*LA1^4*z^2 + 36850464*L1^8*L2^2*LA1^2*z^4 - 25357536*L1^8*L2^2*z^6 + 1861776*L1^8*LA1^8 - 3700512*L1^8*LA1^6*z^2 - 28705104*L1^8*LA1^4*z^4 - 28965600*L1^8*LA1^2*z^6 + 6339384*L1^8*z^8 + 5746464*L1^6*L2^8*LA1^2 - 5832000*L1^6*L2^6*LA1^4 - 26593920*L1^6*L2^6*LA1^2*z^2 + 10753344*L1^6*L2^4*LA1^6 - 11036736*L1^6*L2^4*LA1^4*z^2 + 45302976*L1^6*L2^4*LA1^2*z^4 + 9396576*L1^6*L2^2*LA1^8 + 18258048*L1^6*L2^2*LA1^6*z^2 - 34416576*L1^6*L2^2*LA1^4*z^4 - 33810048*L1^6*L2^2*LA1^2*z^6 - 2211456*L1^6*LA1^10 - 8680608*L1^6*LA1^8*z^2 - 4017600*L1^6*LA1^6*z^4 + 9481536*L1^6*LA1^4*z^6 + 9354528*L1^6*LA1^2*z^8 + 3567888*L1^4*L2^8*LA1^4 - 2821824*L1^4*L2^6*LA1^6 - 1000512*L1^4*L2^6*LA1^4*z^2 + 4161456*L1^4*L2^4*LA1^8 + 20606400*L1^4*L2^4*LA1^6*z^2 - 7954848*L1^4*L2^4*LA1^4*z^4 - 4870176*L1^4*L2^2*LA1^10 - 23000544*L1^4*L2^2*LA1^8*z^2 - 23623488*L1^4*L2^2*LA1^6*z^4 + 4639680*L1^4*L2^2*LA1^4*z^6 + 893152*L1^4*LA1^12 + 5952288*L1^4*LA1^10*z^2 + 11681712*L1^4*LA1^8*z^4 + 5838912*L1^4*LA1^6*z^6 + 747792*L1^4*LA1^4*z^8 - 5233248*L1^2*L2^8*LA1^6 + 6375456*L1^2*L2^6*LA1^8 + 16910208*L1^2*L2^6*LA1^6*z^2 - 4049568*L1^2*L2^4*LA1^10 - 18592416*L1^2*L2^4*LA1^8*z^2 - 19331136*L1^2*L2^4*LA1^6*z^4 + 1349856*L1^2*L2^2*LA1^12 + 9084096*L1^2*L2^2*LA1^10*z^2 + 18058464*L1^2*L2^2*LA1^8*z^4 + 8864640*L1^2*L2^2*LA1^6*z^6 - 171520*L1^2*LA1^14 - 1588512*L1^2*LA1^12*z^2 - 5034528*L1^2*LA1^10*z^4 - 5841504*L1^2*LA1^8*z^6 - 1210464*L1^2*LA1^6*z^8 + 1056888*L2^8*LA1^8 - 1409184*L2^6*LA1^10 - 4227552*L2^6*LA1^8*z^2 + 704592*L2^4*LA1^12 + 4227552*L2^4*LA1^10*z^2 + 6341328*L2^4*LA1^8*z^4 - 156576*L2^2*LA1^14 - 1409184*L2^2*LA1^12*z^2 - 4227552*L2^2*LA1^10*z^4 - 4227552*L2^2*LA1^8*z^6 + 13048*LA1^16 + 156576*LA1^14*z^2 + 704592*LA1^12*z^4 + 1409184*LA1^10*z^6 + 1056888*LA1^8*z^8;
C12 = 11337408*3^(1/2)*L1^14*L2^2 - 2834352*3^(1/2)*L1^16 + 396576*3^(1/2)*L1^14*LA1^2 + 11337408*3^(1/2)*L1^14*z^2 - 17006112*3^(1/2)*L1^12*L2^4 - 6158592*3^(1/2)*L1^12*L2^2*LA1^2 - 11337408*3^(1/2)*L1^12*L2^2*z^2 + 3569184*3^(1/2)*L1^12*LA1^4 + 2192832*3^(1/2)*L1^12*LA1^2*z^2 - 17006112*3^(1/2)*L1^12*z^4 + 11337408*3^(1/2)*L1^10*L2^6 + 6158592*3^(1/2)*L1^10*L2^4*LA1^2 - 11337408*3^(1/2)*L1^10*L2^4*z^2 - 777600*3^(1/2)*L1^10*L2^2*LA1^4 + 12317184*3^(1/2)*L1^10*L2^2*LA1^2*z^2 - 11337408*3^(1/2)*L1^10*L2^2*z^4 - 2392416*3^(1/2)*L1^10*LA1^6 - 13545792*3^(1/2)*L1^10*LA1^4*z^2 - 8957952*3^(1/2)*L1^10*LA1^2*z^4 + 11337408*3^(1/2)*L1^10*z^6 - 2834352*3^(1/2)*L1^8*L2^8 + 4572288*3^(1/2)*L1^8*L2^6*LA1^2 + 11337408*3^(1/2)*L1^8*L2^6*z^2 + 10800864*3^(1/2)*L1^8*L2^4*LA1^4 + 6951744*3^(1/2)*L1^8*L2^4*LA1^2*z^2 - 17006112*3^(1/2)*L1^8*L2^4*z^4 + 6132672*3^(1/2)*L1^8*L2^2*LA1^6 - 11150784*3^(1/2)*L1^8*L2^2*LA1^4*z^2 - 21275136*3^(1/2)*L1^8*L2^2*LA1^2*z^4 + 11337408*3^(1/2)*L1^8*L2^2*z^6 - 634176*3^(1/2)*L1^8*LA1^8 + 5054400*3^(1/2)*L1^8*LA1^6*z^2 + 17332704*3^(1/2)*L1^8*LA1^4*z^4 + 9751104*3^(1/2)*L1^8*LA1^2*z^6 - 2834352*3^(1/2)*L1^8*z^8 - 4968864*3^(1/2)*L1^6*L2^8*LA1^2 + 7542720*3^(1/2)*L1^6*L2^6*LA1^4 + 18289152*3^(1/2)*L1^6*L2^6*LA1^2*z^2 - 8584704*3^(1/2)*L1^6*L2^4*LA1^6 + 2737152*3^(1/2)*L1^6*L2^4*LA1^4*z^2 - 25054272*3^(1/2)*L1^6*L2^4*LA1^2*z^4 - 6156864*3^(1/2)*L1^6*L2^2*LA1^8 - 11985408*3^(1/2)*L1^6*L2^2*LA1^6*z^2 + 19922112*3^(1/2)*L1^6*L2^2*LA1^4*z^4 + 15116544*3^(1/2)*L1^6*L2^2*LA1^2*z^6 + 1341792*3^(1/2)*L1^6*LA1^10 + 4221504*3^(1/2)*L1^6*LA1^8*z^2 - 1804032*3^(1/2)*L1^6*LA1^6*z^4 - 8304768*3^(1/2)*L1^6*LA1^4*z^6 - 3382560*3^(1/2)*L1^6*LA1^2*z^8 - 2846016*3^(1/2)*L1^4*L2^8*LA1^4 + 1238976*3^(1/2)*L1^4*L2^6*LA1^6 + 2115072*3^(1/2)*L1^4*L2^6*LA1^4*z^2 - 2475360*3^(1/2)*L1^4*L2^4*LA1^8 - 13457664*3^(1/2)*L1^4*L2^4*LA1^6*z^2 + 5256576*3^(1/2)*L1^4*L2^4*LA1^4*z^4 + 3328128*3^(1/2)*L1^4*L2^2*LA1^10 + 15187392*3^(1/2)*L1^4*L2^2*LA1^8*z^2 + 13784256*3^(1/2)*L1^4*L2^2*LA1^6*z^4 - 5474304*3^(1/2)*L1^4*L2^2*LA1^4*z^6 - 619296*3^(1/2)*L1^4*LA1^12 - 3960000*3^(1/2)*L1^4*LA1^10*z^2 - 6933600*3^(1/2)*L1^4*LA1^8*z^4 - 1565568*3^(1/2)*L1^4*LA1^6*z^6 + 948672*3^(1/2)*L1^4*LA1^4*z^8 + 3973536*3^(1/2)*L1^2*L2^8*LA1^6 - 4717440*3^(1/2)*L1^2*L2^6*LA1^8 - 12628224*3^(1/2)*L1^2*L2^6*LA1^6*z^2 + 2951424*3^(1/2)*L1^2*L2^4*LA1^10 + 13535424*3^(1/2)*L1^2*L2^4*LA1^8*z^2 + 14043456*3^(1/2)*L1^2*L2^4*LA1^6*z^4 - 983808*3^(1/2)*L1^2*L2^2*LA1^12 - 6580224*3^(1/2)*L1^2*L2^2*LA1^10*z^2 - 12918528*3^(1/2)*L1^2*L2^2*LA1^8*z^4 - 6096384*3^(1/2)*L1^2*L2^2*LA1^6*z^6 + 125664*3^(1/2)*L1^2*LA1^14 + 1157184*3^(1/2)*L1^2*LA1^12*z^2 + 3628800*3^(1/2)*L1^2*LA1^10*z^4 + 4100544*3^(1/2)*L1^2*LA1^8*z^6 + 707616*3^(1/2)*L1^2*LA1^6*z^8 - 789264*3^(1/2)*L2^8*LA1^8 + 1052352*3^(1/2)*L2^6*LA1^10 + 3157056*3^(1/2)*L2^6*LA1^8*z^2 - 526176*3^(1/2)*L2^4*LA1^12 - 3157056*3^(1/2)*L2^4*LA1^10*z^2 - 4735584*3^(1/2)*L2^4*LA1^8*z^4 + 116928*3^(1/2)*L2^2*LA1^14 + 1052352*3^(1/2)*L2^2*LA1^12*z^2 + 3157056*3^(1/2)*L2^2*LA1^10*z^4 + 3157056*3^(1/2)*L2^2*LA1^8*z^6 - 9744*3^(1/2)*LA1^16 - 116928*3^(1/2)*LA1^14*z^2 - 526176*3^(1/2)*LA1^12*z^4 - 1052352*3^(1/2)*LA1^10*z^6 - 789264*3^(1/2)*LA1^8*z^8;
C13 = 5237136*L1^14*L2^2 - 1309284*L1^16 - 1298592*L1^14*LA1^2 + 5237136*L1^14*z^2 - 7855704*L1^12*L2^4 + 6045840*L1^12*L2^2*LA1^2 - 5237136*L1^12*L2^2*z^2 + 1680912*L1^12*LA1^4 + 6940080*L1^12*LA1^2*z^2 - 7855704*L1^12*z^4 + 5237136*L1^10*L2^6 - 6045840*L1^10*L2^4*LA1^2 - 5237136*L1^10*L2^4*z^2 - 5555952*L1^10*L2^2*LA1^4 - 12091680*L1^10*L2^2*LA1^2*z^2 - 5237136*L1^10*L2^2*z^4 + 1056672*L1^10*LA1^6 - 4410288*L1^10*LA1^4*z^2 - 13028688*L1^10*LA1^2*z^4 + 5237136*L1^10*z^6 - 1309284*L1^8*L2^8 - 851472*L1^8*L2^6*LA1^2 + 5237136*L1^8*L2^6*z^2 + 11624472*L1^8*L2^4*LA1^4 - 8643024*L1^8*L2^4*LA1^2*z^2 - 7855704*L1^8*L2^4*z^4 - 1820016*L1^8*L2^2*LA1^6 + 7347024*L1^8*L2^2*LA1^4*z^2 - 937008*L1^8*L2^2*LA1^2*z^4 + 5237136*L1^8*L2^2*z^6 - 1093464*L1^8*LA1^8 - 5696784*L1^8*LA1^6*z^2 + 2272536*L1^8*LA1^4*z^4 + 10431504*L1^8*LA1^2*z^6 - 1309284*L1^8*z^8 + 2150064*L1^6*L2^8*LA1^2 - 16057440*L1^6*L2^6*LA1^4 - 3405888*L1^6*L2^6*LA1^2*z^2 + 1875744*L1^6*L2^4*LA1^6 - 3330720*L1^6*L2^4*LA1^4*z^2 - 2682720*L1^6*L2^4*LA1^2*z^4 + 2319408*L1^6*L2^2*LA1^8 + 3855168*L1^6*L2^2*LA1^6*z^2 - 6130080*L1^6*L2^2*LA1^4*z^4 + 6982848*L1^6*L2^2*LA1^2*z^6 - 98400*L1^6*LA1^10 + 2474928*L1^6*LA1^8*z^2 + 9302688*L1^6*LA1^6*z^4 + 1962144*L1^6*LA1^4*z^6 - 3044304*L1^6*LA1^2*z^8 + 4902120*L1^4*L2^8*LA1^4 + 2347488*L1^4*L2^6*LA1^6 - 7312032*L1^4*L2^6*LA1^4*z^2 + 187992*L1^4*L2^4*LA1^8 + 4535136*L1^4*L2^4*LA1^6*z^2 - 1587600*L1^4*L2^4*LA1^4*z^4 - 1492944*L1^4*L2^2*LA1^10 - 5535216*L1^4*L2^2*LA1^8*z^2 - 1334880*L1^4*L2^2*LA1^6*z^4 + 5502816*L1^4*L2^2*LA1^4*z^6 + 287248*L1^4*LA1^12 + 1218576*L1^4*LA1^10*z^2 - 611496*L1^4*LA1^8*z^4 - 5547744*L1^4*LA1^6*z^6 - 1505304*L1^4*LA1^4*z^8 - 3790800*L1^2*L2^8*LA1^6 + 3590352*L1^2*L2^6*LA1^8 + 10487232*L1^2*L2^6*LA1^6*z^2 - 1905552*L1^2*L2^4*LA1^10 - 8622288*L1^2*L2^4*LA1^8*z^2 - 8716896*L1^2*L2^4*LA1^6*z^4 + 635184*L1^2*L2^2*LA1^12 + 3937248*L1^2*L2^2*LA1^10*z^2 + 6473520*L1^2*L2^2*LA1^8*z^4 + 1135296*L1^2*L2^2*LA1^6*z^6 - 86176*L1^2*LA1^14 - 742800*L1^2*LA1^12*z^2 - 2031696*L1^2*LA1^10*z^4 - 1441584*L1^2*LA1^8*z^6 + 885168*L1^2*LA1^6*z^8 + 655452*L2^8*LA1^8 - 873936*L2^6*LA1^10 - 2621808*L2^6*LA1^8*z^2 + 436968*L2^4*LA1^12 + 2621808*L2^4*LA1^10*z^2 + 3932712*L2^4*LA1^8*z^4 - 97104*L2^2*LA1^14 - 873936*L2^2*LA1^12*z^2 - 2621808*L2^2*LA1^10*z^4 - 2621808*L2^2*LA1^8*z^6 + 8092*LA1^16 + 97104*LA1^14*z^2 + 436968*LA1^12*z^4 + 873936*LA1^10*z^6 + 655452*LA1^8*z^8;
C14 = 478224*3^(1/2)*L1^16 - 1912896*3^(1/2)*L1^14*L2^2 + 54432*3^(1/2)*L1^14*LA1^2 - 1912896*3^(1/2)*L1^14*z^2 + 2869344*3^(1/2)*L1^12*L2^4 + 311040*3^(1/2)*L1^12*L2^2*LA1^2 + 1912896*3^(1/2)*L1^12*L2^2*z^2 - 754272*3^(1/2)*L1^12*LA1^4 - 855360*3^(1/2)*L1^12*LA1^2*z^2 + 2869344*3^(1/2)*L1^12*z^4 - 1912896*3^(1/2)*L1^10*L2^6 - 311040*3^(1/2)*L1^10*L2^4*LA1^2 + 1912896*3^(1/2)*L1^10*L2^4*z^2 + 1752192*3^(1/2)*L1^10*L2^2*LA1^4 - 622080*3^(1/2)*L1^10*L2^2*LA1^2*z^2 + 1912896*3^(1/2)*L1^10*L2^2*z^4 + 127008*3^(1/2)*L1^10*LA1^6 + 2731968*3^(1/2)*L1^10*LA1^4*z^2 + 2239488*3^(1/2)*L1^10*LA1^2*z^4 - 1912896*3^(1/2)*L1^10*z^6 + 478224*3^(1/2)*L1^8*L2^8 - 528768*3^(1/2)*L1^8*L2^6*LA1^2 - 1912896*3^(1/2)*L1^8*L2^6*z^2 - 5653152*3^(1/2)*L1^8*L2^4*LA1^4 - 202176*3^(1/2)*L1^8*L2^4*LA1^2*z^2 + 2869344*3^(1/2)*L1^8*L2^4*z^4 - 454464*3^(1/2)*L1^8*L2^2*LA1^6 - 2130624*3^(1/2)*L1^8*L2^2*LA1^4*z^2 + 2861568*3^(1/2)*L1^8*L2^2*LA1^2*z^4 - 1912896*3^(1/2)*L1^8*L2^2*z^6 + 321984*3^(1/2)*L1^8*LA1^8 + 402624*3^(1/2)*L1^8*LA1^6*z^2 - 3351456*3^(1/2)*L1^8*LA1^4*z^4 - 2130624*3^(1/2)*L1^8*LA1^2*z^6 + 478224*3^(1/2)*L1^8*z^8 + 474336*3^(1/2)*L1^6*L2^8*LA1^2 + 3913920*3^(1/2)*L1^6*L2^6*LA1^4 - 2115072*3^(1/2)*L1^6*L2^6*LA1^2*z^2 + 1368576*3^(1/2)*L1^6*L2^4*LA1^6 + 2903040*3^(1/2)*L1^6*L2^4*LA1^4*z^2 + 3499200*3^(1/2)*L1^6*L2^4*LA1^2*z^4 + 84672*3^(1/2)*L1^6*L2^2*LA1^8 + 456192*3^(1/2)*L1^6*L2^2*LA1^6*z^2 + 285120*3^(1/2)*L1^6*L2^2*LA1^4*z^4 - 2550528*3^(1/2)*L1^6*L2^2*LA1^2*z^6 - 145440*3^(1/2)*L1^6*LA1^10 - 1153728*3^(1/2)*L1^6*LA1^8*z^2 - 1721088*3^(1/2)*L1^6*LA1^6*z^4 + 1524096*3^(1/2)*L1^6*LA1^4*z^6 + 692064*3^(1/2)*L1^6*LA1^2*z^8 - 1373760*3^(1/2)*L1^4*L2^8*LA1^4 - 952128*3^(1/2)*L1^4*L2^6*LA1^6 + 2115072*3^(1/2)*L1^4*L2^6*LA1^4*z^2 + 242208*3^(1/2)*L1^4*L2^4*LA1^8 + 393984*3^(1/2)*L1^4*L2^4*LA1^6*z^2 - 259200*3^(1/2)*L1^4*L2^4*LA1^4*z^4 - 3456*3^(1/2)*L1^4*L2^2*LA1^10 - 339264*3^(1/2)*L1^4*L2^2*LA1^8*z^2 - 1097280*3^(1/2)*L1^4*L2^2*LA1^6*z^4 - 331776*3^(1/2)*L1^4*L2^2*LA1^4*z^6 + 352*3^(1/2)*L1^4*LA1^12 + 197184*3^(1/2)*L1^4*LA1^10*z^2 + 1156896*3^(1/2)*L1^4*LA1^8*z^4 + 1655424*3^(1/2)*L1^4*LA1^6*z^6 - 150336*3^(1/2)*L1^4*LA1^4*z^8 + 686880*3^(1/2)*L1^2*L2^8*LA1^6 - 473472*3^(1/2)*L1^2*L2^6*LA1^8 - 1596672*3^(1/2)*L1^2*L2^6*LA1^6*z^2 + 168192*3^(1/2)*L1^2*L2^4*LA1^10 + 727488*3^(1/2)*L1^2*L2^4*LA1^8*z^2 + 668736*3^(1/2)*L1^2*L2^4*LA1^6*z^4 - 56064*3^(1/2)*L1^2*L2^2*LA1^12 - 258048*3^(1/2)*L1^2*L2^2*LA1^10*z^2 - 34560*3^(1/2)*L1^2*L2^2*LA1^8*z^4 + 705024*3^(1/2)*L1^2*L2^2*LA1^6*z^6 + 9056*3^(1/2)*L1^2*LA1^14 + 64320*3^(1/2)*L1^2*LA1^12*z^2 + 89856*3^(1/2)*L1^2*LA1^10*z^4 - 219456*3^(1/2)*L1^2*LA1^8*z^6 - 463968*3^(1/2)*L1^2*LA1^6*z^8 - 99792*3^(1/2)*L2^8*LA1^8 + 133056*3^(1/2)*L2^6*LA1^10 + 399168*3^(1/2)*L2^6*LA1^8*z^2 - 66528*3^(1/2)*L2^4*LA1^12 - 399168*3^(1/2)*L2^4*LA1^10*z^2 - 598752*3^(1/2)*L2^4*LA1^8*z^4 + 14784*3^(1/2)*L2^2*LA1^14 + 133056*3^(1/2)*L2^2*LA1^12*z^2 + 399168*3^(1/2)*L2^2*LA1^10*z^4 + 399168*3^(1/2)*L2^2*LA1^8*z^6 - 1232*3^(1/2)*LA1^16 - 14784*3^(1/2)*LA1^14*z^2 - 66528*3^(1/2)*LA1^12*z^4 - 133056*3^(1/2)*LA1^10*z^6 - 99792*3^(1/2)*LA1^8*z^8;
C15 = 52488*L1^16 - 209952*L1^14*L2^2 + 217728*L1^14*LA1^2 - 209952*L1^14*z^2 + 314928*L1^12*L2^4 - 1236384*L1^12*L2^2*LA1^2 + 209952*L1^12*L2^2*z^2 + 95904*L1^12*LA1^4 - 940896*L1^12*LA1^2*z^2 + 314928*L1^12*z^4 - 209952*L1^10*L2^6 + 1236384*L1^10*L2^4*LA1^2 + 209952*L1^10*L2^4*z^2 - 531360*L1^10*L2^2*LA1^4 + 2472768*L1^10*L2^2*LA1^2*z^2 + 209952*L1^10*L2^2*z^4 - 172800*L1^10*LA1^6 - 697248*L1^10*LA1^4*z^2 + 1516320*L1^10*LA1^2*z^4 - 209952*L1^10*z^6 + 52488*L1^8*L2^8 + 365472*L1^8*L2^6*LA1^2 - 209952*L1^8*L2^6*z^2 + 2463696*L1^8*L2^4*LA1^4 + 1671840*L1^8*L2^4*LA1^2*z^2 + 314928*L1^8*L2^4*z^4 + 370656*L1^8*L2^2*LA1^6 + 1645920*L1^8*L2^2*LA1^4*z^2 - 956448*L1^8*L2^2*LA1^2*z^4 - 209952*L1^8*L2^2*z^6 - 33552*L1^8*LA1^8 + 458784*L1^8*LA1^6*z^2 + 1551312*L1^8*LA1^4*z^4 - 1080864*L1^8*LA1^2*z^6 + 52488*L1^8*z^8 - 583200*L1^6*L2^8*LA1^2 - 1176768*L1^6*L2^6*LA1^4 + 1461888*L1^6*L2^6*LA1^2*z^2 - 1173312*L1^6*L2^4*LA1^6 - 2690496*L1^6*L2^4*LA1^4*z^2 - 886464*L1^6*L2^4*LA1^2*z^4 - 76896*L1^6*L2^2*LA1^8 - 314496*L1^6*L2^2*LA1^6*z^2 - 710208*L1^6*L2^2*LA1^4*z^4 - 279936*L1^6*L2^2*LA1^2*z^6 + 59520*L1^6*LA1^10 + 287136*L1^6*LA1^8*z^2 - 171072*L1^6*LA1^6*z^4 - 1394496*L1^6*LA1^4*z^6 + 287712*L1^6*LA1^2*z^8 + 610416*L1^4*L2^8*LA1^4 + 374976*L1^4*L2^6*LA1^6 - 782784*L1^4*L2^6*LA1^4*z^2 - 82224*L1^4*L2^4*LA1^8 - 271296*L1^4*L2^4*LA1^6*z^2 + 178848*L1^4*L2^4*LA1^4*z^4 + 52512*L1^4*L2^2*LA1^10 + 290016*L1^4*L2^2*LA1^8*z^2 + 247104*L1^4*L2^2*LA1^6*z^4 - 451008*L1^4*L2^2*LA1^4*z^6 - 11744*L1^4*LA1^12 - 142368*L1^4*LA1^10*z^2 - 487728*L1^4*LA1^8*z^4 - 350784*L1^4*LA1^6*z^6 + 444528*L1^4*LA1^4*z^8 - 220320*L1^2*L2^8*LA1^6 + 101088*L1^2*L2^6*LA1^8 + 425088*L1^2*L2^6*LA1^6*z^2 - 3168*L1^2*L2^4*LA1^10 + 6048*L1^2*L2^4*LA1^8*z^2 + 46656*L1^2*L2^4*LA1^6*z^4 + 1056*L1^2*L2^2*LA1^12 - 47808*L1^2*L2^2*LA1^10*z^2 - 315360*L1^2*L2^2*LA1^8*z^4 - 487296*L1^2*L2^2*LA1^6*z^6 - 1024*L1^2*LA1^14 - 480*L1^2*LA1^12*z^2 + 50976*L1^2*LA1^10*z^4 + 208224*L1^2*LA1^8*z^6 + 235872*L1^2*LA1^6*z^8 + 26568*L2^8*LA1^8 - 35424*L2^6*LA1^10 - 106272*L2^6*LA1^8*z^2 + 17712*L2^4*LA1^12 + 106272*L2^4*LA1^10*z^2 + 159408*L2^4*LA1^8*z^4 - 3936*L2^2*LA1^14 - 35424*L2^2*LA1^12*z^2 - 106272*L2^2*LA1^10*z^4 - 106272*L2^2*LA1^8*z^6 + 328*LA1^16 + 3936*LA1^14*z^2 + 17712*LA1^12*z^4 + 35424*LA1^10*z^6 + 26568*LA1^8*z^8;
C16 = 139968*3^(1/2)*L1^14*L2^2 - 34992*3^(1/2)*L1^16 - 38880*3^(1/2)*L1^14*LA1^2 + 139968*3^(1/2)*L1^14*z^2 - 209952*3^(1/2)*L1^12*L2^4 + 186624*3^(1/2)*L1^12*L2^2*LA1^2 - 139968*3^(1/2)*L1^12*L2^2*z^2 + 23328*3^(1/2)*L1^12*LA1^4 + 202176*3^(1/2)*L1^12*LA1^2*z^2 - 209952*3^(1/2)*L1^12*z^4 + 139968*3^(1/2)*L1^10*L2^6 - 186624*3^(1/2)*L1^10*L2^4*LA1^2 - 139968*3^(1/2)*L1^10*L2^4*z^2 + 10368*3^(1/2)*L1^10*L2^2*LA1^4 - 373248*3^(1/2)*L1^10*L2^2*LA1^2*z^2 - 139968*3^(1/2)*L1^10*L2^2*z^4 + 19872*3^(1/2)*L1^10*LA1^6 - 25920*3^(1/2)*L1^10*LA1^4*z^2 - 373248*3^(1/2)*L1^10*LA1^2*z^4 + 139968*3^(1/2)*L1^10*z^6 - 34992*3^(1/2)*L1^8*L2^8 - 31104*3^(1/2)*L1^8*L2^6*LA1^2 + 139968*3^(1/2)*L1^8*L2^6*z^2 - 147744*3^(1/2)*L1^8*L2^4*LA1^4 - 264384*3^(1/2)*L1^8*L2^4*LA1^2*z^2 - 209952*3^(1/2)*L1^8*L2^4*z^4 - 32832*3^(1/2)*L1^8*L2^2*LA1^6 - 202176*3^(1/2)*L1^8*L2^2*LA1^4*z^2 + 139968*3^(1/2)*L1^8*L2^2*z^6 - 9792*3^(1/2)*L1^8*LA1^8 - 88128*3^(1/2)*L1^8*LA1^6*z^2 - 85536*3^(1/2)*L1^8*LA1^4*z^4 + 295488*3^(1/2)*L1^8*LA1^2*z^6 - 34992*3^(1/2)*L1^8*z^8 + 69984*3^(1/2)*L1^6*L2^8*LA1^2 + 36288*3^(1/2)*L1^6*L2^6*LA1^4 - 124416*3^(1/2)*L1^6*L2^6*LA1^2*z^2 + 124416*3^(1/2)*L1^6*L2^4*LA1^6 + 331776*3^(1/2)*L1^6*L2^4*LA1^4*z^2 - 46656*3^(1/2)*L1^6*L2^4*LA1^2*z^4 - 576*3^(1/2)*L1^6*L2^2*LA1^8 + 13824*3^(1/2)*L1^6*L2^2*LA1^6*z^2 + 139968*3^(1/2)*L1^6*L2^2*LA1^4*z^4 + 186624*3^(1/2)*L1^6*L2^2*LA1^2*z^6 - 1440*3^(1/2)*L1^6*LA1^10 + 9792*3^(1/2)*L1^6*LA1^8*z^2 + 103680*3^(1/2)*L1^6*LA1^6*z^4 + 155520*3^(1/2)*L1^6*LA1^4*z^6 - 85536*3^(1/2)*L1^6*LA1^2*z^8 - 46656*3^(1/2)*L1^4*L2^8*LA1^4 - 19008*3^(1/2)*L1^4*L2^6*LA1^6 + 41472*3^(1/2)*L1^4*L2^6*LA1^4*z^2 - 864*3^(1/2)*L1^4*L2^4*LA1^8 + 6912*3^(1/2)*L1^4*L2^4*LA1^6*z^2 - 10368*3^(1/2)*L1^4*L2^4*LA1^4*z^4 - 3456*3^(1/2)*L1^4*L2^2*LA1^10 - 9792*3^(1/2)*L1^4*L2^2*LA1^8*z^2 + 29376*3^(1/2)*L1^4*L2^2*LA1^6*z^4 + 82944*3^(1/2)*L1^4*L2^2*LA1^4*z^6 + 992*3^(1/2)*L1^4*LA1^12 + 9024*3^(1/2)*L1^4*LA1^10*z^2 + 19872*3^(1/2)*L1^4*LA1^8*z^4 - 17280*3^(1/2)*L1^4*LA1^6*z^6 - 67392*3^(1/2)*L1^4*LA1^4*z^8 + 12960*3^(1/2)*L1^2*L2^8*LA1^6 - 3456*3^(1/2)*L1^2*L2^6*LA1^8 - 20736*3^(1/2)*L1^2*L2^6*LA1^6*z^2 - 2304*3^(1/2)*L1^2*L2^4*LA1^10 - 12096*3^(1/2)*L1^2*L2^4*LA1^8*z^2 - 15552*3^(1/2)*L1^2*L2^4*LA1^6*z^4 + 768*3^(1/2)*L1^2*L2^2*LA1^12 + 9216*3^(1/2)*L1^2*L2^2*LA1^10*z^2 + 34560*3^(1/2)*L1^2*L2^2*LA1^8*z^4 + 41472*3^(1/2)*L1^2*L2^2*LA1^6*z^6 - 32*3^(1/2)*L1^2*LA1^14 - 960*3^(1/2)*L1^2*LA1^12*z^2 - 6912*3^(1/2)*L1^2*LA1^10*z^4 - 19008*3^(1/2)*L1^2*LA1^8*z^6 - 18144*3^(1/2)*L1^2*LA1^6*z^8 - 1296*3^(1/2)*L2^8*LA1^8 + 1728*3^(1/2)*L2^6*LA1^10 + 5184*3^(1/2)*L2^6*LA1^8*z^2 - 864*3^(1/2)*L2^4*LA1^12 - 5184*3^(1/2)*L2^4*LA1^10*z^2 - 7776*3^(1/2)*L2^4*LA1^8*z^4 + 192*3^(1/2)*L2^2*LA1^14 + 1728*3^(1/2)*L2^2*LA1^12*z^2 + 5184*3^(1/2)*L2^2*LA1^10*z^4 + 5184*3^(1/2)*L2^2*LA1^8*z^6 - 16*3^(1/2)*LA1^16 - 192*3^(1/2)*LA1^14*z^2 - 864*3^(1/2)*LA1^12*z^4 - 1728*3^(1/2)*LA1^10*z^6 - 1296*3^(1/2)*LA1^8*z^8;
C17 = 6561*L1^16 - 26244*L1^14*L2^2 + 5832*L1^14*LA1^2 - 26244*L1^14*z^2 + 39366*L1^12*L2^4 - 26244*L1^12*L2^2*LA1^2 + 26244*L1^12*L2^2*z^2 - 5508*L1^12*LA1^4 - 32076*L1^12*LA1^2*z^2 + 39366*L1^12*z^4 - 26244*L1^10*L2^6 + 26244*L1^10*L2^4*LA1^2 + 26244*L1^10*L2^4*z^2 + 2268*L1^10*L2^2*LA1^4 + 52488*L1^10*L2^2*LA1^2*z^2 + 26244*L1^10*L2^2*z^4 - 2376*L1^10*LA1^6 + 11340*L1^10*LA1^4*z^2 + 61236*L1^10*LA1^2*z^4 - 26244*L1^10*z^6 + 6561*L1^8*L2^8 + 2916*L1^8*L2^6*LA1^2 - 26244*L1^8*L2^6*z^2 + 8586*L1^8*L2^4*LA1^4 + 37908*L1^8*L2^4*LA1^2*z^2 + 39366*L1^8*L2^4*z^4 + 3132*L1^8*L2^2*LA1^6 + 26892*L1^8*L2^2*LA1^4*z^2 + 8748*L1^8*L2^2*LA1^2*z^4 - 26244*L1^8*L2^2*z^6 + 2214*L1^8*LA1^8 + 13284*L1^8*LA1^6*z^2 + 3402*L1^8*LA1^4*z^4 - 49572*L1^8*LA1^2*z^6 + 6561*L1^8*z^8 - 8748*L1^6*L2^8*LA1^2 + 1944*L1^6*L2^6*LA1^4 + 11664*L1^6*L2^6*LA1^2*z^2 - 14472*L1^6*L2^4*LA1^6 - 43416*L1^6*L2^4*LA1^4*z^2 + 17496*L1^6*L2^4*LA1^2*z^4 + 1044*L1^6*L2^2*LA1^8 + 432*L1^6*L2^2*LA1^6*z^2 - 22680*L1^6*L2^2*LA1^4*z^4 - 34992*L1^6*L2^2*LA1^2*z^6 - 264*L1^6*LA1^10 - 4428*L1^6*LA1^8*z^2 - 18792*L1^6*LA1^6*z^4 - 18792*L1^6*LA1^4*z^6 + 14580*L1^6*LA1^2*z^8 + 4374*L1^4*L2^8*LA1^4 + 648*L1^4*L2^6*LA1^6 - 1944*L1^4*L2^6*LA1^4*z^2 + 954*L1^4*L2^4*LA1^8 + 1512*L1^4*L2^4*LA1^6*z^2 + 324*L1^4*L2^4*LA1^4*z^4 + 84*L1^4*L2^2*LA1^10 - 1188*L1^4*L2^2*LA1^8*z^2 - 8424*L1^4*L2^2*LA1^6*z^4 - 12312*L1^4*L2^2*LA1^4*z^6 - 68*L1^4*LA1^12 - 420*L1^4*LA1^10*z^2 + 378*L1^4*LA1^8*z^4 + 6264*L1^4*LA1^6*z^6 + 9558*L1^4*LA1^4*z^8 - 972*L1^2*L2^8*LA1^6 + 108*L1^2*L2^6*LA1^8 + 1296*L1^2*L2^6*LA1^6*z^2 + 324*L1^2*L2^4*LA1^10 + 1620*L1^2*L2^4*LA1^8*z^2 + 1944*L1^2*L2^4*LA1^6*z^4 - 108*L1^2*L2^2*LA1^12 - 1080*L1^2*L2^2*LA1^10*z^2 - 3564*L1^2*L2^2*LA1^8*z^4 - 3888*L1^2*L2^2*LA1^6*z^6 + 8*L1^2*LA1^14 + 132*L1^2*LA1^12*z^2 + 756*L1^2*LA1^10*z^4 + 1836*L1^2*LA1^8*z^6 + 1620*L1^2*LA1^6*z^8 + 81*L2^8*LA1^8 - 108*L2^6*LA1^10 - 324*L2^6*LA1^8*z^2 + 54*L2^4*LA1^12 + 324*L2^4*LA1^10*z^2 + 486*L2^4*LA1^8*z^4 - 12*L2^2*LA1^14 - 108*L2^2*LA1^12*z^2 - 324*L2^2*LA1^10*z^4 - 324*L2^2*LA1^8*z^6 + LA1^16 + 12*LA1^14*z^2 + 54*LA1^12*z^4 + 108*LA1^10*z^6 + 81*LA1^8*z^8;
t = roots([C1 C2 C3 C4 C5 C6 C7 C8 C9 C10 C11 C12 C13 C14 C15 C16 C17]);
K  = 2*atand(t)+180;
K1 = imag(K);
K2 = K(K1 == 0);
K3 = K2(and(K2 > 30, K2<90));
Theta = max(K3);
end