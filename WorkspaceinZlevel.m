function [Xw, Yw] = WorkspaceinZlevel(L1, L2, LA1, z, t)
    R = zeros(size(t));
    for ii = 1:length(t)
        R(ii) = max(radius_toro_rotado(L1, L2, LA1, z, t(ii)));
    end
    Xw = [R.*cosd(t), nan(1), R.*cosd(t+120), nan(1), R.*cosd(t+240)];
    Yw = [R.*sind(t), nan(1), R.*sind(t+120), nan(1), R.*sind(t+240)];
end

