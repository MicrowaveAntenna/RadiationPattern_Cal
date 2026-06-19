scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(scriptDir, '..', 'core'));

ww = taylorwin(16, 4, -25);
full_mag = ww .* ww.';
d = 0.5;

[sll_dB1, radiation_dB1, u, v, info1] = Fast_URA_SLL(full_mag, d);
D_dBi1 = DirectivityFromUV(radiation_dB1, u, v);

%%%%%%%%%%%%%%%%%%%%%%%% Find maximum beam direction %%%%%%%%%%%%%%%%%%%%%%%%

rad_tmp = radiation_dB1;
rad_tmp(~isfinite(rad_tmp)) = -Inf;

[maxGain_dB1, idx_max] = max(rad_tmp(:));
[iu_max, iv_max] = ind2sub(size(rad_tmp), idx_max);

% radiation_dB1 rows correspond to u, columns correspond to v
if isvector(u) && isvector(v)
    u_max = u(iu_max);
    v_max = v(iv_max);
else
    u_max = u(iu_max, iv_max);
    v_max = v(iu_max, iv_max);
end

% Convert u-v direction to theta/phi
% Convention:
% u = sin(theta) * cos(phi)
% v = sin(theta) * sin(phi)
rho_max = hypot(u_max, v_max);
rho_max = min(max(rho_max, 0), 1);

theta_max_deg = asind(rho_max);       % angle from broadside
phi_max_deg = atan2d(v_max, u_max);   % azimuth angle

if phi_max_deg < 0
    phi_max_deg = phi_max_deg + 360;
end

%%%%%%%%%%%%%%%%%%%%%%%% u-v plane %%%%%%%%%%%%%%%%%%%%%%%%

limit = [-40 0];

figure;
set(gcf, 'Color', 'w');

FontSize = 18;

h1 = imagesc(v, u, radiation_dB1);
set(h1, 'AlphaData', isfinite(radiation_dB1));   % invisible region transparent

axis image;
set(gca, 'YDir', 'normal', 'Color', 'none');

xlabel('$v$', ...
    'FontName', 'Times New Roman', ...
    'FontSize', FontSize, ...
    'Interpreter', 'latex');

ylabel('$u$', ...
    'FontName', 'Times New Roman', ...
    'FontSize', FontSize, ...
    'Interpreter', 'latex');

colormap jet;

cb1 = colorbar;
cb1.FontName = 'Times New Roman';
cb1.FontSize = FontSize;

caxis(limit);

set(gca, ...
    'FontName', 'Times New Roman', ...
    'FontSize', FontSize, ...
    'LineWidth', 1.0, ...
    'Box', 'on');

title(sprintf(['SLL = %.2f dB\n' ...
    'Beam = ($\\theta$ = %.2f$^{\\circ}$, $\\phi$ = %.2f$^{\\circ}$)'], ...
    sll_dB1, theta_max_deg, phi_max_deg), ...
    'FontName', 'Times New Roman', ...
    'FontSize', 16, ...
    'Interpreter', 'latex');
