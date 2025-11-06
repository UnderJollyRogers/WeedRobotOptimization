function theta = InverseKinematic_Opt(L, alpha, P, theta0)
% InverseKinematic_Opt computes actuator angles of a Delta robot
% by solving the inverse kinematics as an optimization problem.
%
%   Inputs:
%       L      (4x1 double): [Rb; Rp; L1; L2]
%       alpha  (3x1 double): Base joint angular positions [rad]
%       P      (3x1 double): Cartesian position of the end-effector [x; y; z] (mm)
%
%   Outputs:
%       theta  (3x1 double): Actuator angles [rad]
%
%   Based on the geometric constraint:
%   L2^2 = (x + Rp*cos(alpha_i) + L1*cos(theta_i)*sin(alpha_i) - Rb*cos(alpha_i))^2 +
%           (y + Rp*sin(alpha_i) - L1*cos(theta_i)*cos(alpha_i) - Rb*sin(alpha_i))^2 +
%           (z - L1*sin(theta_i))^2s

    % --- Extract geometric parameters
    Rb = L(1);
    Rp = L(2);
    L1 = L(3);
    L2 = L(4);

    % --- Objective: sum of squared leg errors
    objective = @(th) sum(arrayfun(@(i) ...
        ((P(1) + Rp*cos(alpha(i)) + L1*cos(th(i))*sin(alpha(i)) - Rb*cos(alpha(i)))^2 + ...
         (P(2) + Rp*sin(alpha(i)) - L1*cos(th(i))*cos(alpha(i)) - Rb*sin(alpha(i)))^2 + ...
         (P(3) - L1*sin(th(i)))^2 - L2^2)^2, 1:3));

    % --- Optimization options
    opts = optimoptions('fminunc', ...
        'Algorithm', 'trust-region', ...
        'Display', 'off', ...
        'TolX', 1e-9, ...
        'TolFun', 1e-9, ...
        'MaxFunctionEvaluations', 1e5);

    % --- Solve for actuator angles
    [theta_opt, fval] = fminunc(objective, theta0, opts);
    fval
    % --- Output
    theta = theta_opt(:);
end
