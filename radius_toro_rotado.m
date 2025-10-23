% This function computes the radius of the section of a torus rotated 120
% degrees for a given theta. Note that the function of the torus is
% expressed in polar coordinates. 
% inputs: z, the z coordinate of the section
%     Theta, the angle of interest
%        L1, the length of the actuated link
%        L2, the length of the coupled link
%        LA1, the length of the equilateral triangle formed by the difference
%        between on the size of the triangle formed by the base and the 
%        platform of the delta robot. 
% outputs: r, the positive radius in the Theta direction. 
function r = radius_toro_rotado(L1, L2, LA1, z, Theta)
P0_2 = L1^2 - L2^2 + LA1^2/3 + z^2;
P1_2 = LA1*cosd(Theta) - LA1*sind(Theta)/sqrt(3);
P3_2 = 4*L1^2*LA1^2/3 + 4*L1^2*z^2;
P4_2 = 4*L1^2*LA1*cosd(Theta) - 4*L1^2*LA1*sind(Theta)/sqrt(3);
P5_2 = L1^2*(2+cosd(Theta)^2 - sind(Theta)^2 - sqrt(3)*2*sind(Theta)*cosd(Theta));
f0_2 = P0_2^2 - P3_2;
f1_2 = 2*P0_2*P1_2 - P4_2;
f2_2 = 2*P0_2 + P1_2^2 - P5_2;
f3_2 = 2*P1_2;
R = roots([1 f3_2 f2_2 f1_2 f0_2]);
K1 = imag(R);
K2 = R(K1 == 0);
r = K2(K2>0);