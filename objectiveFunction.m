function [f, c, ceq] = objectiveFunction(L)
    % Compute dZ and R only once
    [dZ, R] = ConvexWorkspaceComputation(L);
    
    % Objective: minimize the absolute value of dZ(1)
    f = abs(dZ(1));
    
    % Nonlinear inequality constraints
    c = [
        1.5* L(3) - L(4);      % Constraint: L2 >= 1.5*L1
        L(4) - 2.5*L(3);          % Constraint: L2 <= 2*L1
        0.4 - 2 * abs(R);       % Constraint: 2*R >= 0.4
        0.3 - abs(dZ(2));       % Constraint: height >= 0.3
        torqueValidation(dZ, R, L)  % Custom torque constraint(s)
    ];

    % No equality constraints
    ceq = [];
end
