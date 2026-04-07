% =========================================================================
% Universidad de Chile
% Facultad de Ciencias Fisicas y Matematicas
% Departamento de Ingenieria Quimica, Biotecnologia y Materiales
% Taller 2 - Simulacion de Procesos
% =========================================================================
% Archivo     : generate_report.m
% Autor       : Grupo WHEY protein
% Fecha       : 01-04-2026
% Descripcion : Ejecuta la simulacion transitoria completa, exporta los
%               graficos como PNG y genera un informe tecnico en PDF.
%               Version Beta 2: incluye instantaneas temporales.
% Entradas    : Ninguna
% Salidas     : Archivos PNG y PDF en la carpeta docs/
% =========================================================================

%% Limpiar entorno
clear; clc; close all;

%% Agregar subcarpetas al path
addpath('params');
addpath('solvers');
addpath('plots');

%% Crear carpeta de salida para imagenes si no existe
if ~exist('docs', 'dir')
    mkdir('docs');
end

fprintf('==============================================================\n');
fprintf('  GENERACION DE INFORME - SIMULACION UF WHEY PROTEIN\n');
fprintf('  Version Beta 2 - Modelo Transitorio\n');
fprintf('  Grupo WHEY protein - Universidad de Chile\n');
fprintf('==============================================================\n\n');

%% --- EJECUTAR SIMULACION ---
fprintf('[1/6] Cargando parametros...\n');
p = get_parameters();

fprintf('[2/6] Calculando perfil de velocidad...\n');
vz = compute_velocity_profile(p);

fprintf('[3/6] Calculando flujo de permeado...\n');
Jw = compute_permeate_flux(p);

fprintf('[4/6] Resolviendo campo de concentracion transitorio...\n');
[C_all, t_save] = solve_concentration(p, vz, Jw);

C_final = C_all(:,:, end);
t_final = t_save(end);

%% --- EXPORTAR GRAFICOS COMO PNG ---
fprintf('[5/6] Exportando graficos como PNG...\n\n');

% --- Figura 1: Panel principal (4 subplots) ---
fig1 = figure('Name', 'Resultados Principales', ...
              'NumberTitle', 'off', ...
              'Position', [50, 50, 1100, 800], ...
              'PaperPositionMode', 'auto');

plot_velocity_profile(p, vz, fig1);
plot_concentration(p, C_final, fig1, t_final);
plot_fouling_placeholder(p, fig1);

sgtitle(sprintf('Simulacion UF Beta 2 - Estado Final (t = %.1f s)', t_final), ...
        'FontSize', 14, 'FontWeight', 'bold');

print(fig1, 'docs/fig1_panel_principal', '-dpng', '-r300');
fprintf('  Guardado: docs/fig1_panel_principal.png\n');

% --- Exportar cada subplot individual como PNG ---

% Subplot 1: Perfil de velocidad radial
fig_vz = figure('Name', 'Perfil de Velocidad', ...
                'NumberTitle', 'off', 'Position', [50, 50, 600, 450]);
r_mm = p.r * 1e3;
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
text(0.02, max(vz_profile)*0.85, ...
     sprintf('v_{max} = %.3f m/s\nv_{avg} = %.3f m/s', ...
             max(vz_profile), p.v_avg), ...
     'FontSize', 9, 'BackgroundColor', 'w');
print(fig_vz, 'docs/fig2_velocidad_radial', '-dpng', '-r300');
fprintf('  Guardado: docs/fig2_velocidad_radial.png\n');

% Subplot 2: Campo de velocidad 2D
fig_vz2d = figure('Name', 'Campo de Velocidad 2D', ...
                  'NumberTitle', 'off', 'Position', [50, 50, 650, 400]);
z_cm = p.z * 100;
[Z_grid, R_grid] = meshgrid(z_cm, r_mm);
pcolor(Z_grid, R_grid, vz);
shading interp; colorbar; colormap(gca, 'jet');
xlabel('Posicion axial z [cm]', 'FontSize', 11);
ylabel('Posicion radial r [mm]', 'FontSize', 11);
title('Campo de Velocidad v_z(r,z) [m/s]', 'FontSize', 12);
print(fig_vz2d, 'docs/fig3_velocidad_2D', '-dpng', '-r300');
fprintf('  Guardado: docs/fig3_velocidad_2D.png\n');

% Subplot 3: Campo de concentracion 2D (estado final)
fig_conc = figure('Name', 'Campo de Concentracion', ...
                  'NumberTitle', 'off', 'Position', [50, 50, 650, 400]);
pcolor(Z_grid, R_grid, C_final);
shading interp; colorbar; colormap(gca, 'hot');
xlabel('Posicion axial z [cm]', 'FontSize', 11);
ylabel('Posicion radial r [mm]', 'FontSize', 11);
title(sprintf('Concentracion C(r,z,t=%.1f s) [kg/m^3]', t_final), 'FontSize', 12);
hold on;
plot(z_cm, ones(size(z_cm)) * max(r_mm), 'w--', 'LineWidth', 1.5);
text(z_cm(end)*0.5, max(r_mm)*0.95, 'Membrana', ...
     'Color', 'w', 'FontSize', 9, 'HorizontalAlignment', 'center');
hold off;
print(fig_conc, 'docs/fig4_concentracion_2D', '-dpng', '-r300');
fprintf('  Guardado: docs/fig4_concentracion_2D.png\n');

% Subplot 4: Fouling placeholder
fig_foul = figure('Name', 'Fouling Placeholder', ...
                  'NumberTitle', 'off', 'Position', [50, 50, 600, 400]);
Rf_placeholder = zeros(size(p.z));
plot(z_cm, Rf_placeholder, 'r--', 'LineWidth', 2);
xlabel('Posicion axial z [cm]', 'FontSize', 11);
ylabel('Resistencia de fouling R_f [1/m]', 'FontSize', 11);
title('Evolucion de Fouling (PLACEHOLDER)', 'FontSize', 12);
grid on; ylim([-0.1e12, 2e12]);
print(fig_foul, 'docs/fig5_fouling_placeholder', '-dpng', '-r300');
fprintf('  Guardado: docs/fig5_fouling_placeholder.png\n');

% Figura 5: Flujo de permeado
fig_Jw = figure('Name', 'Flujo de Permeado', ...
                'NumberTitle', 'off', 'Position', [50, 50, 600, 450]);
Jw_LMH = Jw * 3.6e6;
plot(z_cm, Jw_LMH, 'b-', 'LineWidth', 2);
xlabel('Posicion axial z [cm]', 'FontSize', 11);
ylabel('Flujo de permeado J_w [L/(m^2 h)]', 'FontSize', 11);
title('Flujo Transmembrana vs Posicion Axial', 'FontSize', 12);
grid on;
text(z_cm(end)*0.3, Jw_LMH(1)*0.95, ...
     sprintf('J_w = %.1f LMH\n(sin fouling, TMP cte.)', Jw_LMH(1)), ...
     'FontSize', 9, 'BackgroundColor', 'w');
print(fig_Jw, 'docs/fig6_flujo_permeado', '-dpng', '-r300');
fprintf('  Guardado: docs/fig6_flujo_permeado.png\n');

% Figura 6: Perfiles radiales de concentracion (estado final)
fig_rad = figure('Name', 'Perfiles Radiales', ...
                 'NumberTitle', 'off', 'Position', [50, 50, 600, 450]);
z_positions = [0.1, 0.25, 0.5, 0.75, 1.0];
colors = lines(length(z_positions));
legend_entries = cell(length(z_positions), 1);
for k = 1:length(z_positions)
    j_idx = max(1, round(z_positions(k) * (p.Nz - 1)) + 1);
    j_idx = min(j_idx, p.Nz);
    plot(r_mm, C_final(:, j_idx), '-', 'LineWidth', 1.8, 'Color', colors(k,:));
    hold on;
    legend_entries{k} = sprintf('z = %.1f cm', p.z(j_idx) * 100);
end
hold off;
xlabel('Posicion radial r [mm]', 'FontSize', 11);
ylabel('Concentracion C [kg/m^3]', 'FontSize', 11);
title(sprintf('Perfiles Radiales de Concentracion (t = %.1f s)', t_final), 'FontSize', 12);
legend(legend_entries, 'Location', 'northwest', 'FontSize', 9);
grid on;
print(fig_rad, 'docs/fig7_perfiles_radiales', '-dpng', '-r300');
fprintf('  Guardado: docs/fig7_perfiles_radiales.png\n');

% Figura 7: Evolucion temporal - concentracion en la pared vs tiempo
fig_temp1 = figure('Name', 'Evolucion Temporal - Pared', ...
                   'NumberTitle', 'off', 'Position', [50, 50, 600, 450]);
colors_t = lines(length(z_positions));
legend_entries_t = cell(length(z_positions), 1);
for k = 1:length(z_positions)
    j_idx = max(1, round(z_positions(k) * (p.Nz - 1)) + 1);
    j_idx = min(j_idx, p.Nz);
    Cw_vs_t = squeeze(C_all(p.Nr, j_idx, :));
    plot(t_save, Cw_vs_t, '-', 'LineWidth', 1.8, 'Color', colors_t(k,:));
    hold on;
    legend_entries_t{k} = sprintf('z = %.1f cm', p.z(j_idx) * 100);
end
hold off;
xlabel('Tiempo t [s]', 'FontSize', 11);
ylabel('C_{pared} [kg/m^3]', 'FontSize', 11);
title('Concentracion en la Membrana vs Tiempo', 'FontSize', 12);
legend(legend_entries_t, 'Location', 'southeast', 'FontSize', 9);
grid on;
print(fig_temp1, 'docs/fig8_evolucion_temporal', '-dpng', '-r300');
fprintf('  Guardado: docs/fig8_evolucion_temporal.png\n');

% Figura 8: Instantaneas de concentracion en pared vs z
fig_temp2 = figure('Name', 'Instantaneas Temporales', ...
                   'NumberTitle', 'off', 'Position', [50, 50, 600, 450]);
Nt_save = length(t_save);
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
    legend_entries_snap{k} = sprintf('t = %.1f s', t_save(idx));
end
hold off;
xlabel('Posicion axial z [cm]', 'FontSize', 11);
ylabel('C_{pared} [kg/m^3]', 'FontSize', 11);
title('Concentracion en Membrana - Instantaneas Temporales', 'FontSize', 12);
legend(legend_entries_snap, 'Location', 'northwest', 'FontSize', 9);
grid on;
print(fig_temp2, 'docs/fig9_instantaneas_pared', '-dpng', '-r300');
fprintf('  Guardado: docs/fig9_instantaneas_pared.png\n');

%% Cerrar todas las figuras
close all;

fprintf('\n==============================================================\n');
fprintf('  Graficos exportados exitosamente.\n');
fprintf('  Archivos en carpeta docs/:\n');
fprintf('    - fig1_panel_principal.png\n');
fprintf('    - fig2_velocidad_radial.png\n');
fprintf('    - fig3_velocidad_2D.png\n');
fprintf('    - fig4_concentracion_2D.png\n');
fprintf('    - fig5_fouling_placeholder.png\n');
fprintf('    - fig6_flujo_permeado.png\n');
fprintf('    - fig7_perfiles_radiales.png\n');
fprintf('    - fig8_evolucion_temporal.png (nuevo Beta 2)\n');
fprintf('    - fig9_instantaneas_pared.png (nuevo Beta 2)\n');
fprintf('==============================================================\n');
