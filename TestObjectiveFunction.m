clear
clc

% Example input (L = [Rb, Rp, L1, L2]), all in meters
L = [0.229400000000000,0.108200000000000,0.261092704844679,0.301112862333953];

% Evaluate the function
[f, c, ceq] = objectiveFunction(L);

% Display the results
fprintf('Evaluated objective function:\n');
fprintf('f = %.6f\n\n', f);

fprintf('Inequality constraints (c <= 0):\n');
disp(c);

fprintf('Equality constraints (ceq = 0):\n');
disp(ceq);
