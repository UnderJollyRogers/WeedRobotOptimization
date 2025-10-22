clear
clc
rng default % For reproducibility

% Define the optimization problem
warning('off', 'MATLAB:illConditionedMatrix');
objective = @(L) objectiveFunction(L);  % Define this function to compute abs(dZ(1))
linkLengths = [0.2294, 0.1082, 0.2, 0.5];  % Initial guess for dimensions
lb = [100,100,100,100]/1000;             % Lower bounds
ub = [250,120,1040,1800]/1000;       % Upper bounds

% Define constraints as a function
constraints = @(L) constraintFunction(L);  % Updated constraint handling

% Optimization options
opts = optimoptions(@fmincon,'UseParallel',true,'Algorithm','sqp', 'Display', 'iter');

% Create optimization problem structure
problem = createOptimProblem('fmincon', 'objective', objective, ...
                             'x0', linkLengths, 'lb', lb, 'ub', ub, ...
                             'nonlcon', constraints, 'options', opts);

% Setup GlobalSearch
gs = GlobalSearch( 'Display', 'iter');

% Run the optimization
[x, fval, exitflag, output, solutions] = run(gs, problem);

% Saving results with a timestamp
current_date = datestr(now, 'yyyy-mm-dd_HH-MM-SS');
file_name = sprintf('OptimizationResults_%s.mat', current_date);
save(file_name, 'x', 'fval', 'exitflag', 'output', 'solutions');

% Define the objective function
function f = objectiveFunction(L)
    [dZ, ~] = ConvexWorkspaceComputation(L);  % Your existing function
    f = abs(dZ(1));  % Minimize the absolute value of dZ(1)
end

% Define the constraints function with updated conditions
function [c, ceq] = constraintFunction(L)
    [dZ, R] = ConvexWorkspaceComputation(L);  % Your existing function
    c = [
        L(3) - L(4);      % Constraint: L2 >= 1.5*L1
        L(4) - 2.5*L(3);          % Constraint: L2 <= 2*L1
        0.4 - 2 * abs(R);       % Constraint: 2*R >= 0.4
        0.3 - abs(dZ(1)-dZ(2));       % Constraint: height >= 0.3
        torqueValidation(dZ, R, L);  % Custom torque constraint(s)
    ];
    ceq = [L(1) - 0.2294;
           L(2) - 0.1082];  % No equality constraints
end
