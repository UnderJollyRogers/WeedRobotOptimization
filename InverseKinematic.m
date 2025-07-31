function [theta, Si] = InverseKinematic(L,alpha,P)
    % InverseKinematic compute the actuator position given the position of the efector. See DPR00LocalLeg
    %   Inputs:
    %       L (double, 4x1) is a column vector with the DPR dimensions. Add,
    %           it has the following structure: [Radius Base; Radius
    %           Platform; Length L1; Length L2].
    %       alpha (double, 3x1) is a column vector with the angle of the
    %           edge position from the base and the platform, in radians.
    %       P (double, 3x1) is a column vector with cartesian position of
    %           the efector.
    %   Outputs:
    %       thetas (double, 3x1) is a column vector with angle position of
    %           the actuator, in radians.
    %       Si (double, 3x3) is a matrix with the unitary vector (3x1) of the L2
    %           arms.
    
    % Organize the elements of the inputs
    L = reshape(L,[4,1]);
    P = reshape(P,[3,1]);
    alp = rad2deg(reshape(alpha,[3,1]));
    
    % Dimensions of DPR
    Rb = L(1); % Radius Base
    Rp = L(2); % Radius Platform
    L1 = L(3); % Length L1
    L2 = L(4); % Length L2
    
    % Create the Output variables
    theta = zeros(3,1);
    Si = zeros(3);
    
    % Loop for each leg
    for ii = 1:3
        
        % Computation of actuator position for ii leg, see Solving theta on
        % DPR00LocalLeg
        Rz = rotZ(alp(ii));
        Pi = Rz.'*P;
        Coefs = [ (Pi(1) - Rb + Rp)^2 + 2*L1*(Pi(1) - Rb + Rp) + L1^2 - L2^2 + Pi(2)^2 + Pi(3)^2;
               4*L1*Pi(3);
               (Pi(1) - Rb + Rp)^2 - 2*L1*(Pi(1) - Rb + Rp) + L1^2 - L2^2 + Pi(2)^2 + Pi(3)^2];
        u = roots( Coefs );
        if length(u) > 1
            u = u(2);
        end
        theta(ii) = 2*atan( u );
        
        if isreal(u)
            % Computation of Unit Vector of L2 in ii leg, see Graphic Approach
            % on DPR00LocalLeg
            Rz = rotZ(alp(ii));
            Ry = rotY(rad2deg(theta(ii)));
            OA = L1*Rz*Ry*[1,0,0].' + Rb*Rz*[1,0,0].';
            PC = P + Rp*Rz*[1,0,0].';
            AC = PC - OA;
            Si(:,ii) = AC / norm(AC);
%         else
%             fprintf('No Valid Position for leg %1.0f, P = ',ii); disp(P');
        end
    end
end

