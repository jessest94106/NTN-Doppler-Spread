clear; clc; close all

%% Constants
Re = 6378e3;              % Earth radius (m)
h_list = [550e3, 1000e3]; % LEO altitudes (m)

fc = 11.5e9;              % carrier frequency (Hz)
c0 = 3e8;                 % speed of light (m/s)
mu = 3.986e14;            % Earth gravitational constant

r_max = 500;              % scatter radius (m)

%% Elevation grid
ele_deg = 0:10:90;
ele_rad = deg2rad(ele_deg);

num_h = numel(h_list);
h_labels_km = h_list / 1e3;

result_template = struct( ...
    'h', [], 'rs', [], 'omega_s', [], ...
    'D', [], 'fD_los_hz', [], 'fD_transverse_hz', [], ...
    'fD_lower_offset_hz', [], 'fD_upper_offset_hz', [], 'BD', [], 'Tc', [], ...
    't_pass_min', [], 'fD_center_hz', [], ...
    'fD_upper_hz', [], 'fD_lower_hz', []);
results = repmat(result_template, 1, num_h);

for i_h = 1:num_h
    h = h_list(i_h);
    rs = Re + h;

    %% Orbital velocity
    v_s = sqrt(mu / rs);
    omega_s = v_s / rs;
    lambda = c0 / fc;
    v_orb_over_lambda = v_s / lambda;

    %% Slant distance
    D = sqrt(rs^2 - (Re * cos(ele_rad)).^2) - Re * sin(ele_rad);

    %% Eq. (21) and Eq. (22): LoS Doppler and perpendicular Doppler component
    gamma_ele = acos((Re / rs) .* cos(ele_rad)) - ele_rad;
    v_radial = (Re * rs * omega_s .* sin(gamma_ele)) ./ D;
    fD_los_hz = (fc / c0) .* v_radial;
    is_approaching = true(size(ele_rad));
    [fD_lower_offset_hz, fD_upper_offset_hz, BD, fD_transverse_hz] = ...
        eq21_22_doppler_bounds( ...
            r_max, D, ele_rad, v_orb_over_lambda, fD_los_hz, is_approaching);
    BD_jakes = 2 * abs(fD_los_hz);

    %% Coherence time
    Tc = 1 ./ BD;
    Tc_jakes = 1 ./ BD_jakes;

    results(i_h).h = h;
    results(i_h).rs = rs;
    results(i_h).omega_s = omega_s;
    results(i_h).D = D;
    results(i_h).fD_los_hz = fD_los_hz;
    results(i_h).fD_transverse_hz = fD_transverse_hz;
    results(i_h).fD_lower_offset_hz = fD_lower_offset_hz;
    results(i_h).fD_upper_offset_hz = fD_upper_offset_hz;
    results(i_h).BD = BD;
    results(i_h).Tc = Tc;

    fprintf('\nResults for h = %.0f km\n', h / 1e3);
    fprintf('Approaching-side Eq. 21/22 offsets are shown; leaving side swaps lower/upper.\n');
    fprintf(' Elev(deg)  SlantDist(km)  fD_LoS(Hz)  fD_perp(Hz)  LowerOff(Hz)  UpperOff(Hz)  BD_Eq21/22(Hz)  Tc_Eq21/22(ms)  BD_Jakes(Hz)  Tc_Jakes(ms)\n');
    fprintf('------------------------------------------------------------------------------------------------------------------------------------------------\n');

    for k = 1:length(ele_deg)
        fprintf('%5d        %10.3f    %10.2f  %11.2f  %12.4f  %12.4f  %14.4f  %15.4f  %12.4f  %12.4f\n', ...
            ele_deg(k), D(k) / 1e3, fD_los_hz(k), ...
            fD_transverse_hz(k), fD_lower_offset_hz(k), ...
            fD_upper_offset_hz(k), BD(k), Tc(k) * 1e3, ...
            BD_jakes(k), Tc_jakes(k) * 1e3);
    end
end

%% Doppler spectrum plots
[psd_nu_norm_axis, psd_norm] = load_psd(ele_deg);

n_elev = numel(ele_deg);

% for k = 1:n_elev
%     fig_x = 120 + 40 * (k - 1);
%     fig_y = 80 + 25 * (k - 1);
%     figure('Color', 'w', 'Position', [fig_x, fig_y, 680, 420], ...
%         'Name', sprintf('Slant Doppler Spectrum %d deg', ele_deg(k)));
% 
%     fd_psd_hz = BD(k) / 2;
%     if fd_psd_hz > 0
%         doppler_axis_hz = psd_nu_norm_axis * fd_psd_hz;
%         stairs(doppler_axis_hz, psd_norm(:, k), 'k-', 'LineWidth', 1.8);
%         psd_half_bw_hz = fd_psd_hz;
%     else
%         plot(0, 1, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 4);
%         psd_half_bw_hz = 1;
%     end
% 
%     grid on;
%     xlabel('Doppler [Hz]', 'FontSize', 16, 'FontWeight', 'bold');
%     ylabel('Normalized PSD', 'FontSize', 16, 'FontWeight', 'bold');
%     % title(sprintf('Corresponding Normalized Doppler PSD (%d deg)', ele_deg(k)), ...
%         % 'FontSize', 17, 'FontWeight', 'bold');
%     set(gca, 'FontSize', 14, 'FontWeight', 'bold', 'LineWidth', 1.2);
%     box on;
%     xlim(1.05 * psd_half_bw_hz * [-1, 1]);
%     ylim([0, 1.05 * max(psd_norm(:, k))]);
% end

%% S-curve with Eq. (21)/(22) Doppler bounds for beta_ele^max = 90 deg
beta_ele_max_deg = 90;
theta_v_deg = 0;

plot_colors = [0.00, 0.45, 0.74; 0.85, 0.33, 0.10];
line_labels = arrayfun(@(h_km) sprintf('h = %.0f km', h_km), ...
    h_labels_km, 'UniformOutput', false);
band_labels = arrayfun(@(h_km) sprintf('PSD region (h = %.0f km)', h_km), ...
    h_labels_km, 'UniformOutput', false);
env_labels = arrayfun(@(h_km) sprintf('B_D^b(t) bounds (h = %.0f km)', h_km), ...
    h_labels_km, 'UniformOutput', false);

for i_h = 1:num_h
    rs = results(i_h).rs;
    omega_s = results(i_h).omega_s;
    v_s = omega_s * rs;
    v_orb_over_lambda = (fc / c0) * v_s;

    gamma0 = acos((Re / rs) * cosd(beta_ele_max_deg)) - deg2rad(beta_ele_max_deg);
    gamma_v = acos((Re / rs) * cosd(theta_v_deg)) - deg2rad(theta_v_deg);
    t_v = (1 / omega_s) * acos(cos(gamma_v) / cos(gamma0));

    t_pass = linspace(-t_v, t_v, 400);
    t_pass_min = t_pass / 60;
    psi_diff = omega_s * t_pass;

    cos_gamma_t = cos(psi_diff) * cos(gamma0);
    s_t = sqrt(Re^2 + rs^2 - 2 * Re * rs * cos_gamma_t);

    num = Re * rs * sin(psi_diff) * cos(gamma0) * omega_s;
    fD_center_hz = -(fc / c0) * (num ./ s_t);

    sin_beta_ele_t = (rs^2 - Re^2 - s_t.^2) ./ (2 * Re * s_t);
    beta_ele_t_deg = asind(max(-1, min(1, sin_beta_ele_t)));
    beta_ele_t_deg = max(beta_ele_t_deg, 0);
    beta_ele_t_rad = deg2rad(beta_ele_t_deg);

    D_t = sqrt(rs^2 - (Re * cos(beta_ele_t_rad)).^2) - Re * sin(beta_ele_t_rad);
    is_approaching_t = t_pass <= 0;
    [fD_lower_t, fD_upper_t, ~, ~] = eq21_22_doppler_bounds( ...
        r_max, D_t, beta_ele_t_rad, v_orb_over_lambda, ...
        fD_center_hz, is_approaching_t);

    results(i_h).t_pass_min = t_pass_min;
    results(i_h).fD_center_hz = fD_center_hz;
    results(i_h).fD_upper_hz = fD_upper_t;
    results(i_h).fD_lower_hz = fD_lower_t;
end

x_limit_scurve = 1.05 * max(arrayfun(@(s) max(abs(s.t_pass_min)), results));
y_limit_scurve = 1.05 * max(arrayfun(@(s) max(abs(s.fD_center_hz)), results));
x_limit_env = x_limit_scurve;
y_limit_env = 1.05 * max(arrayfun(@(s) max([ ...
    abs(s.fD_lower_hz), abs(s.fD_upper_hz)]), results));

figure('Color', 'w', 'Position', [560, 620, 840, 480], ...
    'Name', 'Doppler S-curve');
hold on;
h_center = gobjects(1, num_h);
for i_h = 1:num_h
    h_center(i_h) = plot(results(i_h).t_pass_min, results(i_h).fD_center_hz, ...
        'Color', plot_colors(i_h, :), 'LineWidth', 2.8, ...
        'DisplayName', line_labels{i_h});
end
grid on;
xlabel('t (min)', 'FontSize', 16, 'FontWeight', 'bold');
ylabel('f_{D,LoS}^{3D}(t) [Hz]', 'FontSize', 16, 'FontWeight', 'bold');
set(gca, 'FontSize', 14, 'FontWeight', 'bold', 'LineWidth', 1.2);
box on;
xlim([-x_limit_scurve, x_limit_scurve]);
ylim([-y_limit_scurve, y_limit_scurve]);
legend(h_center, line_labels, 'Location', 'best', ...
    'FontSize', 13, 'FontWeight', 'bold');
line([0, 0], ylim, 'Color', [0.3, 0.3, 0.3], 'LineStyle', ':', ...
    'HandleVisibility', 'off', 'LineWidth', 1.2);
line(xlim, [0, 0], 'Color', [0.3, 0.3, 0.3], 'LineStyle', ':', ...
    'HandleVisibility', 'off', 'LineWidth', 1.2);

figure('Color', 'w', 'Position', [560, 120, 840, 480], ...
    'Name', 'Eq. 21/22 Asymmetric Doppler Bounds');
hold on;
h_band = gobjects(1, num_h);
h_env = gobjects(1, num_h);
for i_h = 1:num_h
    h_band(i_h) = fill( ...
        [results(i_h).t_pass_min, fliplr(results(i_h).t_pass_min)], ...
        [results(i_h).fD_lower_hz, fliplr(results(i_h).fD_upper_hz)], ...
        plot_colors(i_h, :), 'EdgeColor', 'none', 'FaceAlpha', 0.22, ...
        'DisplayName', band_labels{i_h});
    h_env(i_h) = plot(results(i_h).t_pass_min, results(i_h).fD_upper_hz, ...
        '--', 'Color', plot_colors(i_h, :), 'LineWidth', 1.8, ...
        'DisplayName', env_labels{i_h});
    plot(results(i_h).t_pass_min, results(i_h).fD_lower_hz, '--', ...
        'Color', plot_colors(i_h, :), 'LineWidth', 1.8, ...
        'HandleVisibility', 'off');
end
grid on;
xlabel('t (min)', 'FontSize', 16, 'FontWeight', 'bold');
ylabel('f_{D,l} - f_{D,LoS}^{3D}(t) [Hz]', 'FontSize', 16, 'FontWeight', 'bold');
% title('Eq. 21/22 Doppler bounds around f_D(t) (\beta_{ele}^{max} = 90 deg)', ...
    % 'FontSize', 17, 'FontWeight', 'bold');
set(gca, 'FontSize', 14, 'FontWeight', 'bold', 'LineWidth', 1.2);
box on;
legend([h_band, h_env], [band_labels, env_labels], ...
    'Location', 'best', 'FontSize', 10, 'FontWeight', 'bold');
xlim([-x_limit_env, x_limit_env]);
ylim([-y_limit_env, y_limit_env]);
line([0, 0], ylim, 'Color', [0.3, 0.3, 0.3], 'LineStyle', ':', ...
    'HandleVisibility', 'off', 'LineWidth', 1.2);
line(xlim, [0, 0], 'Color', [0.3, 0.3, 0.3], 'LineStyle', ':', ...
    'HandleVisibility', 'off', 'LineWidth', 1.2);
ax = gca;
yt = yticks(ax);
tol = max(1e-9 * max(1, max(abs(yt))), eps);
if ~any(abs(yt) < tol)
    yt = sort([yt, 0]);
    yticks(ax, yt);
end
yt = yticks(ax);
yt_labels = cell(size(yt));
for idx = 1:numel(yt)
    if yt(idx) >= 0
        yt_labels{idx} = sprintf('+%.3g', yt(idx));
    else
        yt_labels{idx} = sprintf('%.3g', yt(idx));
    end
end
set(ax, 'TickLabelInterpreter', 'tex');
yticklabels(ax, yt_labels);

function [fD_lower_offset_hz, fD_upper_offset_hz, BD, fD_perp_hz] = ...
    eq21_22_doppler_bounds( ...
        r_max, D, beta_ele_rad, v_orb_over_lambda, ...
        fD_los_hz, is_approaching)
% Eq. (21) and Eq. (22): asymmetric offsets around f_D,LoS^3D.
fD_perp_hz = sqrt(max(0, v_orb_over_lambda.^2 - fD_los_hz.^2));
scale_hz = (r_max ./ D) .* fD_perp_hz;
cos_beta = sin(beta_ele_rad);

upper_factor = cos_beta;
lower_factor = ones(size(cos_beta));
upper_factor(is_approaching) = 1;
lower_factor(is_approaching) = cos_beta(is_approaching);

fD_upper_offset_hz = scale_hz .* upper_factor;
fD_lower_offset_hz = -scale_hz .* lower_factor;
BD = fD_upper_offset_hz - fD_lower_offset_hz;
end
