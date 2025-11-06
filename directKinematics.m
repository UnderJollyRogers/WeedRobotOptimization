%% =========================================
% Forward Kinematics via Optimization (Geometric Equation)
% =========================================
clear; clc;

% --- Robot Parameters (mm)
L = [0.2294 0.1082 0.287780011578225 0.431670017367337]*1000;
Rb = L(1);  % Base radius
Rp = L(2);  % Platform radius
L1 = L(3);  % Upper arm length
L2 = L(4);  % Lower arm length
alpha = deg2rad([0, 120, 240]);  % Base angles

% --- Input joint angles (rad)
theta = deg2rad([25, 30, 28]);

% --- Initial guess [x, y, z] (mm)
x0 = [0; 0; -200];

%% --- Objective function (geometric definition)
objective = @(p) sum(arrayfun(@(i)...
    ((p(1) + Rp*cos(alpha(i)) + L1*cos(theta(i))*sin(alpha(i)) - Rb*cos(alpha(i)))^2 + ...
     (p(2) + Rp*sin(alpha(i)) - L1*cos(theta(i))*cos(alpha(i)) - Rb*sin(alpha(i)))^2 + ...
     (p(3) - L1*sin(theta(i)))^2 - L2^2)^2, 1:3));

%% --- Optimization options
options = optimoptions('fminunc', ...
    'Algorithm', 'quasi-newton', ...
    'Display', 'off', ...          % no output to console
    'TolX', 1e-9, ...
    'TolFun', 1e-9, ...
    'MaxFunctionEvaluations', 1e5);

%% --- Solve
[x_opt, fval, exitflag, output] = fminunc(objective, x0, options);

% --- Results
x = x_opt(1);
y = x_opt(2);
z = x_opt(3);

fprintf('\n=== Forward Kinematics (Geometric) ===\n');
fprintf('x = %.4f mm\ny = %.4f mm\nz = %.4f mm\n', x, y, z);
fprintf('Residual error = %.3e\n', fval);
fprintf('Exit flag = %d\n', exitflag);
