% This function computes the radius of the section of a torus in the
% vertical position for a given theta. Note that the function of the torus is
% expressed in polar coordinates. 
% inputs: z, the z coordinate of the section
%     Theta, the angle of interest
%        L1, the length of the actuated link
%        L2, the length of the coupled link
%       LA1, the length of the equilateral triangle formed by the difference
%       between on the size of the triangle formed by the base and the 
%       platform of the delta robot.
%        
% outputs: r, the positive radius in the Theta direction. 
function r = radius_toro_vertical(L1, L2, LA1, z, Theta)
P0_1 = L1^2 - L2^2 + LA1^2/3 + z^2;
P1_1 = 2*LA1*sind(Theta)/sqrt(3);
P3_1 = 4*L1^2*LA1^2/3 + 4*L1^2*z^2;
P4_1 = 8*L1^2*LA1*sind(Theta)/sqrt(3);
P5_1 = 4*L1^2*sind(Theta)^2;
f0_1 = P0_1^2 - P3_1;
f1_1 = 2*P0_1*P1_1 - P4_1;
f2_1 = 2*P0_1 + P1_1^2 - P5_1;
f3_1 = 2*P1_1;
R = roots([1 f3_1 f2_1 f1_1 f0_1]);
K1 = imag(R);
K2 = R(K1 == 0);
r = K2(K2>0);
end
