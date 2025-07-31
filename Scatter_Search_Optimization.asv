clear
clc
rng default % For reproducibility

% Define the optimization problem
objective = @(L) objectiveFunction(L);  % Define this function to compute abs(dZ(1))
linkLengths = [0.283,0.1,0.250,0.4]  % Initial guess for dimensions
lb = [100,100,100,100]/1000;             % Lower bounds
ub = [520,480,1040,1800]/1000;       % Upper bounds

% Define constraints as a function
constraints = @(L) constraintFunction(L);  % Updated constraint handling

% Optimization options
opts = optimoptions(@fmincon,'UseParallel',true,'Algorithm','sqp', 'Display', 'iter');

% Create optimization problem structure
problem = createOptimProblem('fmincon', 'objective', objective, ...
                             'x0', linkLengths, 'lb', lb, 'ub', ub, ...
                             'nonlcon', constraints, 'options', opts);

% Setup GlobalSearch
gs = GlobalSearch('NumTrialPoints', 1000, 'Display', 'iter');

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
    c = [L(4)-1.5*L(3); 0.4 - 2*abs(R); 0.3 - abs(dZ(2));torqueValidation(dZ, R, L)];  % Updated constraints are 2*abs(R) > 300 and abs(dZ(2)) > 300
    ceq = [];  % No equality constraints
end
