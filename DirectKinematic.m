function P = DirectKinematic(L, alpha, theta)
% DirectKinematic computes the Cartesian position of the end-effector
% of a Delta robot given the actuator angles (theta1, theta2, theta3)
% using a numerical optimization approach.
%
%   Inputs:
%       L      (4x1 double): [Rb; Rp; L1; L2]
%       alpha  (3x1 double): Base joint angular positions [rad]
%       theta  (3x1 double): Actuator angles [rad]
%
%   Outputs:
%       P          (3x1 double): End-effector Cartesian position [x; y; z] (mm)
%
%   Based on geometric constraint:
%   L2^2 = (x + Rp*cos(alpha_i) + L1*cos(theta_i)*sin(alpha_i) - Rb*cos(alpha_i))^2 +
%           (y + Rp*sin(alpha_i) - L1*cos(theta_i)*cos(alpha_i) - Rb*sin(alpha_i))^2 +
%           (z - L1*sin(theta_i))^2

    % --- Extract geometric parameters
    Rb = L(1);
    Rp = L(2);
    L1 = L(3);
    L2 = L(4);

    % --- Initial guess for P = [x; y; z] (mm)
    P0 = [0; 0; -400];

    % --- Define objective function (sum of squared leg errors)
    objective = @(p) sum(arrayfun(@(i) ...
        ((p(1) + Rp*cos(alpha(i)) + L1*cos(theta(i))*sin(alpha(i)) - Rb*cos(alpha(i)))^2 + ...
         (p(2) + Rp*sin(alpha(i)) - L1*cos(theta(i))*cos(alpha(i)) - Rb*sin(alpha(i)))^2 + ...
         (p(3) - L1*sin(theta(i)))^2 - L2^2)^2, 1:3));

    % --- Optimization settings (silent)
    opts = optimoptions('fminunc', ...
        'Algorithm', 'trust-region', ...
        'Display', 'off', ...
        'TolX', 1e-9, ...
        'TolFun', 1e-9, ...
        'MaxFunctionEvaluations', 1e5);

    % --- Solve for Cartesian position
    [P_opt, fval] = fminunc(objective, P0, opts);
    fval
    % --- Output
    P = P_opt(:);
end
