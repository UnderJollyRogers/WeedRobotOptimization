clear
clc

% Example input (L = [Rb, Rp, L1, L2]), all in meters
L = [0.2294,0.1082,0.2766,0.2821];

% Evaluate the function
[f, c, ceq] = objectiveFunction(L);

% Display the results
fprintf('Evaluated objective function:\n');
fprintf('f = %.6f\n\n', f);

fprintf('Inequality constraints (c <= 0):\n');
disp(c);

fprintf('Equality constraints (ceq = 0):\n');
disp(ceq);
