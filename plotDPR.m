function [ ] = plotDPR(L,alpha,P,theta,Si)
    % plotDPR plots the DPR
    %   Inputs:
    %       L (double, 4x1) is a column vector with the DPR dimensions. Add,
    %           it has the following structure: [Radius Base; Radius
    %           Platform; Length L1; Length L2].
    %       alpha (double, 3x1) is a column vector with the angle of the
    %           edge position from the base and the platform, in radians.
    %       P (double, 3x1) is a column vector with cartesian position of
    %           the efector.
    %       thetas (double, 3x1) is a column vector with angle position of
    %           the actuator, in radians.
    %       Si (double, 3x3) is a matrix with the unitary vector (3x1) of the L2
    %           arms.
    %   Outputs:
    %       No output variables, a figure output with the mechanism.
    
    % Organize the elements of the inputs
    L = reshape(L,[4,1]);
    alp = rad2deg(reshape(alpha,[3,1]));
    P = reshape(P,[3,1]);
    theta = rad2deg(reshape(theta,[3,1]));
    Si = reshape(Si,[3,3]);
    
    % Dimensions of DPR
    Rb = L(1); % Radius Base
    Rp = L(2); % Radius Platform
    L1 = L(3); % Length L1
    L2 = L(4); % Length L2
    
    % Plot
    plot3(0,0,0,'k*');
    hold on;
    
    % base plot
    OO = reshape( Rb*[ rotZ(alp(1));rotZ(alp(2));rotZ(alp(3)) ]*[1,0,0].', [3,3]);
    plot3(OO(1,:),OO(2,:),OO(3,:),'r^');
    Ps = [OO,OO(:,1)];
    plot3(Ps(1,:),Ps(2,:),Ps(3,:),'-.k');
    
    % L1 plot
    OA = reshape( L1*[ rotZ(alp(1))*rotY(theta(1));rotZ(alp(2))*rotY(theta(2)); rotZ(alp(3))*rotY(theta(3)); ]*[1,0,0].', [3,3]) + OO;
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
    
    % error warning
    error = sqrt( sum( (PC - AC).^2 ) )*100;
    if max( abs(error) ) > 5
        disp( sqrt( sum( (PC - AC).^2 ) ) );
    end
    hold off; grid on;
    axis equal;
end

