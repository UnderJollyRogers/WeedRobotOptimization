function [ Pn, Vn, An ] = EfectorPath()
    m = 15;
    [P1, V1, A1] = LinearPath([0,0,0], [0,0,-200], 2, m); 
    [P2, V2, A2] = SpiralZaxisPath([0,0,-200], [100,0,-200], 2, m);
    [P3, V3, A3] = CylinderZaxisPath([100,0,-200], [-100,0,-100], 3, m);
    [P4, V4, A4] = LinearPath([-100,0,-100], [0,0,-50], 2, m); 
    [P5, V5, A5] = LinearPath([0,0,-50], [0,0,0], 1, m); 
    
    Pn = [ P1, P2, P3, P4, P5 ];
    Vn = [ V1, V2, V3, V4, V5 ];
    An = [ A1, A2, A3, A4, A5 ];
end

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