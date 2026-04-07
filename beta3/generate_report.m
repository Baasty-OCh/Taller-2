% =========================================================================
% Universidad de Chile
% Facultad de Ciencias Fisicas y Matematicas
% Departamento de Ingenieria Quimica, Biotecnologia y Materiales
% Taller 2 - Simulacion de Procesos
% =========================================================================
% Archivo     : generate_report.m
% Autor       : Grupo WHEY protein
% Fecha       : 07-04-2026
% Descripcion : Ejecuta la simulacion con fouling, exporta graficos como
%               PNG y animaciones como GIF.
%               Version Beta 3.
% Entradas    : Ninguna
% Salidas     : Archivos PNG y GIF en la carpeta docs/
% =========================================================================

%% Limpiar entorno
clear; clc; close all;

%% Agregar subcarpetas al path
addpath('params');
addpath('solvers');
addpath('plots');

%% Crear carpeta de salida
if ~exist('docs', 'dir')
    mkdir('docs');
end

fprintf('==============================================================\n');
fprintf('  GENERACION DE INFORME - SIMULACION UF WHEY PROTEIN\n');
fprintf('  Version Beta 3 - Modelo con Fouling\n');
fprintf('  Grupo WHEY protein - Universidad de Chile\n');
fprintf('==============================================================\n\n');

%% --- EJECUTAR SIMULACION ---
fprintf('[1/7] Cargando parametros...\n');
p = get_parameters();

fprintf('[2/7] Calculando perfil de velocidad...\n');
vz = compute_velocity_profile(p);

fprintf('[3/7] Resolviendo concentracion + fouling acoplado...\n');
[C_all, Rf_all, Jw_all, t_save] = solve_concentration_fouling(p, vz);

C_final  = C_all(:,:, end);
Jw_final = Jw_all(:, end);
Rf_final = Rf_all(:, end);
t_final  = t_save(end);
Nt_save  = length(t_save);

%% --- EXPORTAR GRAFICOS COMO PNG ---
fprintf('[4/7] Exportando graficos estaticos como PNG...\n\n');

r_mm = p.r * 1e3;
z_cm = p.z * 100;
[Z_grid, R_grid] = meshgrid(z_cm, r_mm);

% --- Fig 1: Panel principal (4 subplots) ---
fig1 = figure('Name', 'Resultados Principales', ...
              'NumberTitle', 'off', ...
              'Position', [50, 50, 1100, 800], ...
              'PaperPositionMode', 'auto');

plot_velocity_profile(p, vz, fig1);
plot_concentration(p, C_final, fig1, t_final);

figure(fig1);
subplot(2, 2, 4);
plot(z_cm, Rf_final, 'r-', 'LineWidth', 2);
hold on;
yline(p.Rm, 'k--', 'LineWidth', 1, 'Label', sprintf('R_m = %.0e', p.Rm));
hold off;
xlabel('Posicion axial z [cm]', 'FontSize', 11);
ylabel('R_f [1/m]', 'FontSize', 11);
title(sprintf('Resistencia de Fouling (t = %.1f s)', t_final), 'FontSize', 12);
grid on;

sgtitle(sprintf('Simulacion UF Beta 3 - Estado Final (t = %.1f s)', t_final), ...
        'FontSize', 14, 'FontWeight', 'bold');

print(fig1, 'docs/fig1_panel_principal', '-dpng', '-r300');
fprintf('  Guardado: docs/fig1_panel_principal.png\n');

% --- Fig 2: Perfil de velocidad radial ---
fig_vz = figure('NumberTitle', 'off', 'Position', [50, 50, 600, 450]);
vz_profile = vz(:, 1);
plot([-flipud(r_mm); r_mm], [flipud(vz_profile); vz_profile], ...
     'b-', 'LineWidth', 2);
hold on;
plot(0, max(vz_profile), 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
hold off;
xlabel('Posicion radial r [mm]', 'FontSize', 11);
ylabel('Velocidad axial v_z [m/s]', 'FontSize', 11);
title('Perfil de Velocidad de Hagen-Poiseuille', 'FontSize', 12);
grid on;
legend('v_z(r)', 'v_{max}', 'Location', 'south');
print(fig_vz, 'docs/fig2_velocidad_radial', '-dpng', '-r300');
fprintf('  Guardado: docs/fig2_velocidad_radial.png\n');

% --- Fig 3: Campo de velocidad 2D ---
fig_vz2d = figure('NumberTitle', 'off', 'Position', [50, 50, 650, 400]);
pcolor(Z_grid, R_grid, vz);
shading interp; colorbar; colormap(gca, 'jet');
xlabel('Posicion axial z [cm]', 'FontSize', 11);
ylabel('Posicion radial r [mm]', 'FontSize', 11);
title('Campo de Velocidad v_z(r,z) [m/s]', 'FontSize', 12);
print(fig_vz2d, 'docs/fig3_velocidad_2D', '-dpng', '-r300');
fprintf('  Guardado: docs/fig3_velocidad_2D.png\n');

% --- Fig 4: Campo de concentracion 2D (estado final) ---
fig_conc = figure('NumberTitle', 'off', 'Position', [50, 50, 650, 400]);
pcolor(Z_grid, R_grid, C_final);
shading interp; colorbar; colormap(gca, 'hot');
xlabel('Posicion axial z [cm]', 'FontSize', 11);
ylabel('Posicion radial r [mm]', 'FontSize', 11);
title(sprintf('Concentracion C(r,z,t=%.1f s) [kg/m^3]', t_final), 'FontSize', 12);
hold on;
plot(z_cm, ones(size(z_cm)) * max(r_mm), 'w--', 'LineWidth', 1.5);
hold off;
print(fig_conc, 'docs/fig4_concentracion_2D', '-dpng', '-r300');
fprintf('  Guardado: docs/fig4_concentracion_2D.png\n');

% --- Fig 5: Flujo de permeado (estado final, ahora no uniforme) ---
fig_Jw = figure('NumberTitle', 'off', 'Position', [50, 50, 600, 450]);
Jw_LMH = Jw_final * 3.6e6;
plot(z_cm, Jw_LMH, 'b-', 'LineWidth', 2);
xlabel('Posicion axial z [cm]', 'FontSize', 11);
ylabel('Flujo de permeado J_w [L/(m^2 h)]', 'FontSize', 11);
title(sprintf('Flujo Transmembrana (t = %.1f s)', t_final), 'FontSize', 12);
grid on;
text(z_cm(end)*0.3, max(Jw_LMH)*0.95, ...
     sprintf('J_w medio = %.1f LMH\n(con fouling)', mean(Jw_LMH)), ...
     'FontSize', 9, 'BackgroundColor', 'w');
print(fig_Jw, 'docs/fig5_flujo_permeado', '-dpng', '-r300');
fprintf('  Guardado: docs/fig5_flujo_permeado.png\n');

% --- Fig 6: Perfiles radiales de concentracion ---
fig_rad = figure('NumberTitle', 'off', 'Position', [50, 50, 600, 450]);
z_positions = [0.1, 0.25, 0.5, 0.75, 1.0];
colors = lines(length(z_positions));
legend_entries = cell(length(z_positions), 1);
for k = 1:length(z_positions)
    j_idx = max(1, round(z_positions(k) * (p.Nz - 1)) + 1);
    j_idx = min(j_idx, p.Nz);
    plot(r_mm, C_final(:, j_idx), '-', 'LineWidth', 1.8, 'Color', colors(k,:));
    hold on;
    legend_entries{k} = sprintf('z = %.0f cm', p.z(j_idx) * 100);
end
hold off;
xlabel('Posicion radial r [mm]', 'FontSize', 11);
ylabel('Concentracion C [kg/m^3]', 'FontSize', 11);
title(sprintf('Perfiles Radiales (t = %.1f s)', t_final), 'FontSize', 12);
legend(legend_entries, 'Location', 'northwest', 'FontSize', 9);
grid on;
print(fig_rad, 'docs/fig6_perfiles_radiales', '-dpng', '-r300');
fprintf('  Guardado: docs/fig6_perfiles_radiales.png\n');

% --- Fig 7: Evolucion temporal Cw vs t ---
fig_temp1 = figure('NumberTitle', 'off', 'Position', [50, 50, 600, 450]);
colors_t = lines(length(z_positions));
legend_entries_t = cell(length(z_positions), 1);
for k = 1:length(z_positions)
    j_idx = max(1, round(z_positions(k) * (p.Nz - 1)) + 1);
    j_idx = min(j_idx, p.Nz);
    Cw_vs_t = squeeze(C_all(p.Nr, j_idx, :));
    plot(t_save, Cw_vs_t, '-', 'LineWidth', 1.8, 'Color', colors_t(k,:));
    hold on;
    legend_entries_t{k} = sprintf('z = %.0f cm', p.z(j_idx) * 100);
end
hold off;
xlabel('Tiempo t [s]', 'FontSize', 11);
ylabel('C_{pared} [kg/m^3]', 'FontSize', 11);
title('Concentracion en la Membrana vs Tiempo', 'FontSize', 12);
legend(legend_entries_t, 'Location', 'southeast', 'FontSize', 9);
grid on;
print(fig_temp1, 'docs/fig7_evolucion_temporal', '-dpng', '-r300');
fprintf('  Guardado: docs/fig7_evolucion_temporal.png\n');

% --- Fig 8: Instantaneas Cw vs z ---
fig_temp2 = figure('NumberTitle', 'off', 'Position', [50, 50, 600, 450]);
if Nt_save >= 5
    snap_indices = round(linspace(1, Nt_save, 5));
else
    snap_indices = 1:Nt_save;
end
snap_indices = unique(snap_indices);
colors_snap = lines(length(snap_indices));
legend_entries_snap = cell(length(snap_indices), 1);
for k = 1:length(snap_indices)
    idx = snap_indices(k);
    Cw_vs_z = C_all(p.Nr, :, idx);
    plot(z_cm, Cw_vs_z, '-', 'LineWidth', 1.8, 'Color', colors_snap(k,:));
    hold on;
    legend_entries_snap{k} = sprintf('t = %.0f s', t_save(idx));
end
hold off;
xlabel('Posicion axial z [cm]', 'FontSize', 11);
ylabel('C_{pared} [kg/m^3]', 'FontSize', 11);
title('Concentracion en Membrana - Instantaneas', 'FontSize', 12);
legend(legend_entries_snap, 'Location', 'northwest', 'FontSize', 9);
grid on;
print(fig_temp2, 'docs/fig8_instantaneas_pared', '-dpng', '-r300');
fprintf('  Guardado: docs/fig8_instantaneas_pared.png\n');

%% [5/7] Graficos exclusivos de fouling
fprintf('[5/7] Exportando graficos de fouling...\n');

% --- Fig 9: Rf vs z (instantaneas) ---
fig_rf_z = figure('NumberTitle', 'off', 'Position', [50, 50, 600, 450]);
if Nt_save >= 6
    snap_rf = round(linspace(1, Nt_save, 6));
else
    snap_rf = 1:Nt_save;
end
snap_rf = unique(snap_rf);
colors_rf = lines(length(snap_rf));
legend_rf = cell(length(snap_rf), 1);
for k = 1:length(snap_rf)
    idx = snap_rf(k);
    plot(z_cm, Rf_all(:, idx), '-', 'LineWidth', 1.8, 'Color', colors_rf(k,:));
    hold on;
    legend_rf{k} = sprintf('t = %.0f s', t_save(idx));
end
yline(p.Rm, 'k--', 'LineWidth', 1, 'Label', sprintf('R_m = %.0e', p.Rm));
hold off;
xlabel('Posicion axial z [cm]', 'FontSize', 11);
ylabel('R_f [1/m]', 'FontSize', 11);
title('Resistencia de Fouling vs Posicion Axial', 'FontSize', 12);
legend(legend_rf, 'Location', 'northwest', 'FontSize', 9);
grid on;
print(fig_rf_z, 'docs/fig9_fouling_vs_z', '-dpng', '-r300');
fprintf('  Guardado: docs/fig9_fouling_vs_z.png\n');

% --- Fig 10: Rf vs t ---
fig_rf_t = figure('NumberTitle', 'off', 'Position', [50, 50, 600, 450]);
colors_z2 = lines(length(z_positions));
legend_rf_t = cell(length(z_positions), 1);
for k = 1:length(z_positions)
    j_idx = max(1, round(z_positions(k) * (p.Nz - 1)) + 1);
    j_idx = min(j_idx, p.Nz);
    plot(t_save, Rf_all(j_idx, :), '-', 'LineWidth', 1.8, 'Color', colors_z2(k,:));
    hold on;
    legend_rf_t{k} = sprintf('z = %.0f cm', p.z(j_idx) * 100);
end
yline(p.Rm, 'k--', 'LineWidth', 1, 'Label', sprintf('R_m = %.0e', p.Rm));
hold off;
xlabel('Tiempo t [s]', 'FontSize', 11);
ylabel('R_f [1/m]', 'FontSize', 11);
title('Crecimiento de Fouling vs Tiempo', 'FontSize', 12);
legend(legend_rf_t, 'Location', 'northwest', 'FontSize', 9);
grid on;
print(fig_rf_t, 'docs/fig10_fouling_vs_t', '-dpng', '-r300');
fprintf('  Guardado: docs/fig10_fouling_vs_t.png\n');

% --- Fig 11: Jw vs z (instantaneas) ---
fig_jw_z = figure('NumberTitle', 'off', 'Position', [50, 50, 600, 450]);
for k = 1:length(snap_rf)
    idx = snap_rf(k);
    Jw_snap_LMH = Jw_all(:, idx) * 3.6e6;
    plot(z_cm, Jw_snap_LMH, '-', 'LineWidth', 1.8, 'Color', colors_rf(k,:));
    hold on;
end
hold off;
xlabel('Posicion axial z [cm]', 'FontSize', 11);
ylabel('J_w [L/(m^2 h)]', 'FontSize', 11);
title('Flujo de Permeado vs Posicion (efecto fouling)', 'FontSize', 12);
legend(legend_rf, 'Location', 'northeast', 'FontSize', 9);
grid on;
print(fig_jw_z, 'docs/fig11_jw_vs_z_fouling', '-dpng', '-r300');
fprintf('  Guardado: docs/fig11_jw_vs_z_fouling.png\n');

% --- Fig 12: Jw promedio vs t (curva de declive) ---
fig_jw_t = figure('NumberTitle', 'off', 'Position', [50, 50, 600, 450]);
Jw_avg_LMH = mean(Jw_all, 1) * 3.6e6;
Jw_min_LMH = min(Jw_all, [], 1) * 3.6e6;
Jw_max_LMH = max(Jw_all, [], 1) * 3.6e6;
fill([t_save; flipud(t_save)], ...
     [Jw_max_LMH'; flipud(Jw_min_LMH')], ...
     [0.8 0.85 1], 'EdgeColor', 'none', 'FaceAlpha', 0.5);
hold on;
plot(t_save, Jw_avg_LMH, 'b-', 'LineWidth', 2.5);
hold off;
xlabel('Tiempo t [s]', 'FontSize', 11);
ylabel('J_w [L/(m^2 h)]', 'FontSize', 11);
title('Declive de Flujo por Fouling', 'FontSize', 12);
legend({'Rango min-max', 'J_w promedio'}, 'Location', 'northeast', 'FontSize', 9);
grid on;
reduction = 100 * (1 - Jw_avg_LMH(end) / Jw_avg_LMH(1));
text(t_save(end)*0.5, Jw_avg_LMH(1)*0.9, ...
     sprintf('Reduccion: %.1f%%', reduction), ...
     'FontSize', 10, 'BackgroundColor', 'w', 'EdgeColor', 'k', ...
     'HorizontalAlignment', 'center');
print(fig_jw_t, 'docs/fig12_jw_declive', '-dpng', '-r300');
fprintf('  Guardado: docs/fig12_jw_declive.png\n');

% --- Fig 13: Panel de fouling 2x2 ---
fig_fouling_panel = figure('NumberTitle', 'off', ...
                           'Position', [50, 50, 1200, 900], ...
                           'PaperPositionMode', 'auto');
plot_fouling(p, Rf_all, Jw_all, t_save);
print(fig_fouling_panel, 'docs/fig13_fouling_panel', '-dpng', '-r300');
fprintf('  Guardado: docs/fig13_fouling_panel.png\n');

%% [6/7] Generar animaciones GIF
fprintf('[6/7] Generando animaciones GIF (puede tardar)...\n');
close all;
plot_animation(p, C_all, Rf_all, Jw_all, t_save, true);

%% [7/7] Resumen
close all;

fprintf('\n==============================================================\n');
fprintf('  Graficos e informe exportados exitosamente.\n');
fprintf('  Archivos en carpeta docs/:\n');
fprintf('    Graficos estaticos (PNG):\n');
fprintf('      fig1_panel_principal.png\n');
fprintf('      fig2_velocidad_radial.png\n');
fprintf('      fig3_velocidad_2D.png\n');
fprintf('      fig4_concentracion_2D.png\n');
fprintf('      fig5_flujo_permeado.png\n');
fprintf('      fig6_perfiles_radiales.png\n');
fprintf('      fig7_evolucion_temporal.png\n');
fprintf('      fig8_instantaneas_pared.png\n');
fprintf('      fig9_fouling_vs_z.png (nuevo Beta 3)\n');
fprintf('      fig10_fouling_vs_t.png (nuevo Beta 3)\n');
fprintf('      fig11_jw_vs_z_fouling.png (nuevo Beta 3)\n');
fprintf('      fig12_jw_declive.png (nuevo Beta 3)\n');
fprintf('      fig13_fouling_panel.png (nuevo Beta 3)\n');
fprintf('    Animaciones (GIF):\n');
fprintf('      animacion_concentracion.gif (nuevo Beta 3)\n');
fprintf('      animacion_fouling.gif (nuevo Beta 3)\n');
fprintf('==============================================================\n');
