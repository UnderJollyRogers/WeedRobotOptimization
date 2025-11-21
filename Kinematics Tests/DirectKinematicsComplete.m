clear
clc

%% Variables simbólicas
syms x y z real
syms L1 L2 Rb Rp real
syms t1 t2 t3 real   % ángulos de juntas (rad)

% Ángulos de las bases (rad): [-120, 0, 120] grados
alpha1 = -2*pi/3;
alpha2 = 0;
alpha3 =  2*pi/3;

%% Definir constantes intermedias para cada pierna
% Pierna 1
cx1 = Rp*cos(alpha1) - L1*cos(t1)*cos(alpha1) - Rb*cos(alpha1);
cy1 = Rp*sin(alpha1) - L1*cos(t1)*sin(alpha1) - Rb*sin(alpha1);
cz1 = L1*sin(t1);

eq1 = (x + cx1)^2 + (y + cy1)^2 + (z + cz1)^2 - L2^2;

% Pierna 2
cx2 = Rp*cos(alpha2) - L1*cos(t2)*cos(alpha2) - Rb*cos(alpha2);
cy2 = Rp*sin(alpha2) - L1*cos(t2)*sin(alpha2) - Rb*sin(alpha2);
cz2 = L1*sin(t2);

eq2 = (x + cx2)^2 + (y + cy2)^2 + (z + cz2)^2 - L2^2;

% Pierna 3
cx3 = Rp*cos(alpha3) - L1*cos(t3)*cos(alpha3) - Rb*cos(alpha3);
cy3 = Rp*sin(alpha3) - L1*cos(t3)*sin(alpha3) - Rb*sin(alpha3);
cz3 = L1*sin(t3);

eq3 = (x + cx3)^2 + (y + cy3)^2 + (z + cz3)^2 - L2^2;

%% Ver las ecuaciones (opcional)
disp('Equation 1:')
disp(expand(eq1))
disp('Equation 2:')
disp(expand(eq2))
disp('Equation 3:')
disp(expand(eq3))

%% Preparar para la base de Gröbner
p    = [eq1, eq2, eq3];
vars = [x, y, z];   % orden léxico: primero z

tic
groebner_fk = gbasis(p, vars, 'MonomialOrder', 'lexicographic');
toc

groebner_fk = groebner_fk.';

%% Extract polynomials for x, y, z from the Groebner basis

poly_z = groebner_fk(3);   % f_x(x; y, z, params)
poly_y = groebner_fk(2);   % f_y(y; z, params)
poly_x = groebner_fk(1);   % f_z(z; params)


%% Coefficient vectors for each polynomial

% Coefficients of polynomial in x
coeffs_x = coeffs(poly_x, x);   % [c_n ... c_1 c_0] for x^n + ... + c0

% Coefficients of polynomial in y
coeffs_y = coeffs(poly_y, y);   % [b_m ... b_1 b_0] for y^m + ... + b0

% Coefficients of polynomial in z
coeffs_z = coeffs(poly_z, z);   % [a_k ... a_1 a_0] for z^k + ... + a0

disp('coeffs_x = '), disp(coeffs_x')
disp('coeffs_y = '), disp(coeffs_y')
disp('coeffs_z = '), disp(coeffs_z')

%% Generate MATLAB functions for the coefficient vectors

% --- 1) Coeffs of z-polynomial: depends only on robot params + joint angles ---
%     az = fk_coeffs_z(L1,L2,Rb,Rp,t1,t2,t3)
matlabFunction(coeffs_z, ...
    'File', 'fk_coeffs_z', ...
    'Vars', {L1, L2, Rb, Rp, t1, t2, t3});

% --- 2) Coeffs of y-polynomial: depends on params, joint angles, and z ---
%     ay = fk_coeffs_y(L1,L2,Rb,Rp,t1,t2,t3,z)
matlabFunction(coeffs_y, ...
    'File', 'fk_coeffs_y', ...
    'Vars', {L1, Rb, Rp, t1, t2, t3, z});

% --- 3) Coeffs of x-polynomial: depends on params, joint angles, z and y ---
%     ax = fk_coeffs_x(L1,L2,Rb,Rp,t1,t2,t3,z,y)
matlabFunction(coeffs_x, ...
    'File', 'fk_coeffs_x', ...
    'Vars', {L1, Rb, Rp, t1, t2, t3, z});




