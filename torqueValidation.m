function t = torqueValidation(dZ, Rm, L)
alpha = [0;2.0944;4.1888];
Zm = dZ(1);      % Altura fija
rmax = Rm;       % Radio máximo del cilindro
Tmax= 4.5; %Nm
N= 10;
Fz= 8; %N
% Crear malla de puntos dentro del cilindro
x_vals = linspace(-rmax, rmax, N);
y_vals = linspace(-rmax, rmax, N);
[X, Y] = meshgrid(x_vals, y_vals);
f=[0;0;Fz];
X = reshape(X, [numel(X), 1]);
Y = reshape(Y, [numel(Y), 1]);
t = 0;
for i = 1:length(X)
    x = X(i);
    y = Y(i);
    % Verificar si el punto (x, y) está dentro del círculo
    if sqrt(x^2 + y^2) > rmax
        continue;
    end
    p = [x; y; Zm];
    [theta, si] = InverseKinematic(L, alpha, p);
    J = JacobianDPR(L,alpha,theta,si);
    tau = J'\f;  % Fuerza aplicada solo en eje Z
    T = abs(tau)>Tmax;
    if any(T)
        t = 1;
        break
    end
end

