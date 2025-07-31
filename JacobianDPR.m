function [ J ] = JacobianDPR(L,alpha,theta,Si)
    % InverseKinematic compute the jacobian matrix of the DPR. see DPR03LegVelocities
    %   Inputs:
    %       L (double, 4x1) is a column vector with the DPR dimensions. Add,
    %           it has the following structure: [Radius Base; Radius
    %           Platform; Length L1; Length L2].
    %       alpha (double, 3x1) is a column vector with the angle of the
    %           edge position from the base and the platform, in radians.
    %       P (double, 3x1) is a column vector with cartesian position of
    %           the efector.
    %       theta (double, 3x1) is a column vector with angle position of
    %           the actuator, in radians.
    %       Si (double, 3x3) is a matrix with the unitary vector (3x1) of the L2
    %           arms.
    %   Outputs:
    %       J (double, 3x3) is a matrix that relate the actuator velocity
    %           to the efector velocity
    
    % Organize the elements of the inputs
    L = reshape(L,[4,1]);
    alpha = rad2deg(reshape(alpha,[3,1]));
    theta = rad2deg(reshape(theta,[3,1]));
    Si = reshape(Si,[3,3]);
    
    % Dimensions of DPR
%     Rb = L(1); % Radius Base
%     Rp = L(2); % Radius Platform
    L1 = L(3); % Length L1
%     L2 = L(4); % Length L2
    
    % Compute the Jacobian of the DPR
    a = - L1*sind(theta').*(Si(1,:).*cosd(alpha') + Si(2,:).*sind(alpha')) - L1*Si(3,:).*cosd(theta');
    a = ( [1;1;1]*a )'; %disp(a);
    J = (Si.')./a;
end

