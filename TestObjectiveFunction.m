clear
clc

% Example input (L = [Rb, Rp, L1, L2]), all in meters
L = [0.456308251733341,0.102661259045924,0.200000000000000,0.500000000000000];

% Evaluate the function
[f, c, ceq] = objectiveFunction(L);

% Display the results
fprintf('Evaluated objective function:\n');
fprintf('f = %.6f\n\n', f);

fprintf('Inequality constraints (c <= 0):\n');
disp(c);

fprintf('Equality constraints (ceq = 0):\n');
disp(ceq);
