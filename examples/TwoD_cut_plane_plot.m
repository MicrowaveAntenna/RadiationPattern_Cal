scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(scriptDir, '..', 'core'));

ww = taylorwin(16, 4, -25);
full_mag = ww .* ww.';
d = 0.5;

[sll_dB1, radiation_dB1, u, v, info1] = Fast_URA_SLL(full_mag, d);

%%%%%%%%%%%%%%%%%%%% Find maximum beam direction %%%%%%%%%%%%%%%%%%%%

rad_tmp = radiation_dB1;
rad_tmp(~isfinite(rad_tmp)) = -Inf;

[~, idx_max] = max(rad_tmp(:));
[iu_max, iv_max] = ind2sub(size(rad_tmp), idx_max);

u_max = u(iu_max);
v_max = v(iv_max);

rho_max = hypot(u_max, v_max);
rho_max = min(max(rho_max, 0), 1);

theta_max_deg = asind(rho_max);
phi_max_deg = atan2d(v_max, u_max);

if phi_max_deg < 0
    phi_max_deg = phi_max_deg + 360;
end

%%%%%%%%%%%%%%%%%%%% Cut in maximum beam scanning plane %%%%%%%%%%%%%%%%%%%%

% Use the plane that contains broadside and maximum beam direction
phi_cut_deg = phi_max_deg;

theta_cut_deg = linspace(-90, 90, 1001);

u_cut = sind(theta_cut_deg) .* cosd(phi_cut_deg);
v_cut = sind(theta_cut_deg) .* sind(phi_cut_deg);

% Interpolate radiation pattern from u-v plane
% radiation_dB1 rows correspond to u, columns correspond to v
pattern_cut = interp2(v, u, radiation_dB1, v_cut, u_cut, 'linear', NaN);

%%%%%%%%%%%%%%%%%%%% Plot 2D cut %%%%%%%%%%%%%%%%%%%%

figure;
plot(theta_cut_deg, pattern_cut, 'LineWidth', 1.5);
hold on;
grid on;

% Mark maximum beam direction
plot(theta_max_deg, 0, 'ro', 'MarkerSize', 8, 'LineWidth', 1.5);

xlabel('\theta (deg)');
ylabel('Normalized pattern (dB)');

title(sprintf('Cut in Max Beam Plane: \\phi = %.2f^\\circ, Beam \\theta = %.2f^\\circ', ...
    phi_cut_deg, theta_max_deg));

xlim([-90 90]);
ylim([-40 0]);

set(gca, 'FontName', 'Times New Roman', 'FontSize', 12);
box on;
