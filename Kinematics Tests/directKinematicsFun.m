function [x, y, z] = directKinematicsFun(t, L1, L2, Rb, Rp)
% directKinematics  Forward kinematics of the Delta robot using Groebner-based polynomials
%
%   [x, y, z] = directKinematics(t, L1, L2, Rb, Rp)
%
% Inputs
%   t   : [3x1] or [1x3] joint angles (radians) [t1 t2 t3]
%   L1  : upper arm length
%   L2  : lower arm (parallelogram) length
%   Rb  : base radius
%   Rp  : platform radius
%
% Outputs
%   x, y, z : end-effector Cartesian position
%
% NOTE:
%   This function assumes that the Groebner basis and coefficient functions
%   fk_coeffs_z, fk_coeffs_y, fk_coeffs_x were generated with fixed
%   base angles alpha1 = -120°, alpha2 = 0°, alpha3 = 120° (in radians).
%   If you change alpha, you must regenerate those functions.

    % Ensure column vector
    t = t(:);
    if numel(t) ~= 3
        error('directKinematics:InvalidInput', ...
              't must have 3 elements: [t1 t2 t3] (radians).');
    end

    t1 = t(1);
    t2 = t(2);
    t3 = t(3);

    %% 1) Solve polynomial in z
    % az is a row vector of coefficients [a_n ... a_1 a_0]
    ax = fk_coeffs_x(L1, L2, Rb, Rp, t1, t2, t3);
    ax = double(ax(:).');   % ensure row, double precision

    x_roots = roots(ax);

    % Keep only (approximately) real roots
    x_real = x_roots(abs(imag(x_roots)) < 1e-9);

    if isempty(x_real)
        error('directKinematics:NoRealZ', ...
              'No real solution for z for the given joint angles.');
    end

    % Choose a physically consistent root
    % Adjust this according to your convention:
    %   - If workspace is below the base (z < 0): use min(real)
    %   - If above the base (z > 0): use max(real)
    x = real(min(x_real));   % <- change if your convention is different

    %% 2) Solve polynomial in y using chosen z
    ay = fk_coeffs_y(L1, L2, Rb, Rp, t1, t2, t3, x);
    ay = double(ay(:).');   % row vector

    y_roots = roots(ay);
    y_real = y_roots(abs(imag(y_roots)) < 1e-9);

    if isempty(y_real)
        error('directKinematics:NoRealY', ...
              'No real solution for y for the given z.');
    end

    % If multiple real roots exist, you may need an additional selection rule.
    % For now, take the first one.
    y = real(y_real(1));

    %% 3) Solve polynomial in z using chosen x
    az = fk_coeffs_z(L1, L2, Rb, Rp, t1, t2, t3, x);
    az = double(az(:).');   % row vector

    z_roots = roots(az);
    z_real = z_roots(abs(imag(z_roots)) < 1e-9);

    if isempty(z_real)
        error('directKinematics:NoRealX', ...
              'No real solution for x for the given y and z.');
    end

    % Again, if multiple real roots appear, you may impose a selection criterion.
    z = real(z_real(1));
end
