%% ===========================================
% Symbolic AC vector derivation for Delta leg i
% ===========================================
clear; clc;
syms x y z real
syms L1 Rb Rp real
syms alpha theta real  % angles of base joint and actuator

% --- Rotation matrices
Rz = [ cos(alpha) -sin(alpha) 0;
       sin(alpha)  cos(alpha) 0;
       0           0          1];

Ry = [ cos(theta)  0  sin(theta);
       0           1  0;
      -sin(theta)  0  cos(theta)];

% --- Vectors
u = [1; 0; 0];             % unit vector along local x
P = [x; y; z];             

% --- Compute OA, PC, AC
OA = L1 * Rz * Ry * u + Rb * Rz * u;
PC = P + Rp * Rz * u;
AC = simplify(PC - OA);

disp('Symbolic expression for AC (leg i):');
AC
