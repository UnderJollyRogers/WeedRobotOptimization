clear
clc

linkLengths = [0.23,0.108,0.2,0.5]
L= linkLengths;
alpha = [0;2.0944;4.1888];
% Obtener altura óptima y radio del cilindro
[dZ, Rm] = ConvexWorkspaceComputation(L);
torqueValidation(dZ, Rm, L)
Zm = dZ(1);      % Altura fija
rmax = Rm;       % Radio máximo del cilindro
Tmax= 4.5; %Nm
N= 50;
Fz= 8; %N
% Crear malla de puntos dentro del cilindro
x_vals = linspace(-rmax, rmax, N);
y_vals = linspace(-rmax, rmax, N);
[X, Y] = meshgrid(x_vals, y_vals);
f=[0;0;Fz];
torque1 = zeros(size(X));
torque2 = torque1;
torque3 = torque1;
X = reshape(X, [numel(X), 1]);
Y = reshape(Y, [numel(Y), 1]);
torque1 = reshape(torque1, [numel(torque1), 1]);
torque2 = reshape(torque2, [numel(torque2), 1]);
torque3 = reshape(torque3, [numel(torque3), 1]);
for i = 1:length(torque1)
    x = X(i);
    y = Y(i);
    % Verificar si el punto (x, y) está dentro del círculo
    if sqrt(x^2 + y^2) > rmax
        torque1(i) = nan;
        torque2(i) = nan;
        torque3(i) = nan;
        continue;
    end
    p = [x; y; Zm];
    [theta, si] = InverseKinematic(L, alpha, p);
    J = JacobianDPR(L,alpha,theta,si);
    tau = J'\f;  % Fuerza aplicada solo en eje Z
    torque1(i) = tau(1);
    torque2(i) = tau(2);
    torque3(i) = tau(3);
end

X = reshape(X, [sqrt(numel(X)), sqrt(numel(X))]);
Y = reshape(Y, [sqrt(numel(Y)), sqrt(numel(Y))]);
torque1 = reshape(torque1, [sqrt(numel(torque1)), sqrt(numel(torque1))]);
torque2 = reshape(torque2, [sqrt(numel(torque2)), sqrt(numel(torque2))]);
torque3 = reshape(torque3, [sqrt(numel(torque3)), sqrt(numel(torque3))]);
figure
surf(X, Y, torque1)
figure
surf(X, Y, torque2)
figure
surf(X, Y, torque3)