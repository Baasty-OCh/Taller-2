% =========================================================================
% Universidad de Chile
% Facultad de Ciencias Fisicas y Matematicas
% Departamento de Ingenieria Quimica, Biotecnologia y Materiales
% Taller 2 - Simulacion de Procesos
% =========================================================================
% Archivo     : plot_fouling.m
% Autor       : Grupo WHEY protein
% Fecha       : 07-04-2026
% Descripcion : Genera graficos exclusivos para el analisis de fouling en
%               la membrana de ultrafiltracion. Nuevo en Beta 3.
%               Subplot 1: Resistencia de fouling Rf(z) en instantes
%                           temporales seleccionados.
%               Subplot 2: Resistencia de fouling vs tiempo en posiciones
%                           axiales seleccionadas.
%               Subplot 3: Flujo de permeado Jw(z) en instantes temporales
%                           (muestra la caida por fouling).
%               Subplot 4: Flujo de permeado promedio vs tiempo (curva de
%                           declive global del modulo).
% Entradas    : p      - estructura de parametros
%               Rf_all - resistencia de fouling (Nz x Nt_save)
%               Jw_all - flujo de permeado (Nz x Nt_save)
%               t_save - vector de tiempos (Nt_save x 1)
% Salidas     : Ninguna (genera graficos)
% =========================================================================

function plot_fouling(p, Rf_all, Jw_all, t_save)

    Nt_save = length(t_save);
    z_cm = p.z * 100;

    figure('Name', 'Analisis de Fouling en Membrana (Beta 3)', ...
           'NumberTitle', 'off', 'Position', [100, 50, 1200, 900]);

    % =====================================================================
    % Subplot 1: Rf(z) en instantaneas temporales
    % =====================================================================
    subplot(2, 2, 1);

    if Nt_save >= 6
        snap_indices = round(linspace(1, Nt_save, 6));
    else
        snap_indices = 1:Nt_save;
    end
    snap_indices = unique(snap_indices);

    colors_snap = lines(length(snap_indices));
    legend_entries = cell(length(snap_indices), 1);

    for k = 1:length(snap_indices)
        idx = snap_indices(k);
        plot(z_cm, Rf_all(:, idx), '-', 'LineWidth', 1.8, ...
             'Color', colors_snap(k,:));
        hold on;
        legend_entries{k} = sprintf('t = %.0f s', t_save(idx));
    end
    hold off;

    xlabel('Posicion axial z [cm]', 'FontSize', 11);
    ylabel('R_f [1/m]', 'FontSize', 11);
    title('Resistencia de Fouling vs Posicion Axial', 'FontSize', 12);
    legend(legend_entries, 'Location', 'northwest', 'FontSize', 9);
    grid on;

    % Linea de referencia: Rm
    hold on;
    yline(p.Rm, 'k--', 'LineWidth', 1, 'Label', sprintf('R_m = %.0e', p.Rm), ...
          'LabelHorizontalAlignment', 'left', 'FontSize', 8);
    hold off;

    % =====================================================================
    % Subplot 2: Rf vs tiempo en posiciones axiales seleccionadas
    % =====================================================================
    subplot(2, 2, 2);

    z_positions = [0.1, 0.25, 0.5, 0.75, 1.0];
    colors_z = lines(length(z_positions));
    legend_entries_z = cell(length(z_positions), 1);

    for k = 1:length(z_positions)
        j_idx = max(1, round(z_positions(k) * (p.Nz - 1)) + 1);
        j_idx = min(j_idx, p.Nz);

        Rf_vs_t = Rf_all(j_idx, :);
        plot(t_save, Rf_vs_t, '-', 'LineWidth', 1.8, 'Color', colors_z(k,:));
        hold on;

        legend_entries_z{k} = sprintf('z = %.0f cm', p.z(j_idx) * 100);
    end
    hold off;

    xlabel('Tiempo t [s]', 'FontSize', 11);
    ylabel('R_f [1/m]', 'FontSize', 11);
    title('Crecimiento de Fouling vs Tiempo', 'FontSize', 12);
    legend(legend_entries_z, 'Location', 'northwest', 'FontSize', 9);
    grid on;

    % Linea de referencia: Rm
    hold on;
    yline(p.Rm, 'k--', 'LineWidth', 1, 'Label', sprintf('R_m = %.0e', p.Rm), ...
          'LabelHorizontalAlignment', 'left', 'FontSize', 8);
    hold off;

    % =====================================================================
    % Subplot 3: Jw(z) en instantaneas temporales
    % =====================================================================
    subplot(2, 2, 3);

    for k = 1:length(snap_indices)
        idx = snap_indices(k);
        Jw_LMH = Jw_all(:, idx) * 3.6e6;
        plot(z_cm, Jw_LMH, '-', 'LineWidth', 1.8, ...
             'Color', colors_snap(k,:));
        hold on;
    end
    hold off;

    xlabel('Posicion axial z [cm]', 'FontSize', 11);
    ylabel('J_w [L/(m^2 h)]', 'FontSize', 11);
    title('Flujo de Permeado vs Posicion Axial', 'FontSize', 12);
    legend(legend_entries, 'Location', 'northeast', 'FontSize', 9);
    grid on;

    % =====================================================================
    % Subplot 4: Jw promedio vs tiempo (curva de declive)
    % =====================================================================
    subplot(2, 2, 4);

    Jw_avg_LMH = mean(Jw_all, 1) * 3.6e6;   % Promedio sobre z, en LMH
    Jw_min_LMH = min(Jw_all, [], 1) * 3.6e6;
    Jw_max_LMH = max(Jw_all, [], 1) * 3.6e6;

    % Banda de variacion
    fill([t_save; flipud(t_save)], ...
         [Jw_max_LMH'; flipud(Jw_min_LMH')], ...
         [0.8 0.85 1], 'EdgeColor', 'none', 'FaceAlpha', 0.5);
    hold on;
    plot(t_save, Jw_avg_LMH, 'b-', 'LineWidth', 2.5);
    hold off;

    xlabel('Tiempo t [s]', 'FontSize', 11);
    ylabel('J_w [L/(m^2 h)]', 'FontSize', 11);
    title('Declive de Flujo de Permeado por Fouling', 'FontSize', 12);
    legend({'Rango min-max', 'J_w promedio'}, 'Location', 'northeast', 'FontSize', 9);
    grid on;

    % Anotacion de reduccion porcentual
    reduction = 100 * (1 - Jw_avg_LMH(end) / Jw_avg_LMH(1));
    text(t_save(end)*0.5, Jw_avg_LMH(1)*0.9, ...
         sprintf('Reduccion: %.1f%%\nen %.0f s', reduction, t_save(end)), ...
         'FontSize', 10, 'BackgroundColor', 'w', 'EdgeColor', 'k', ...
         'HorizontalAlignment', 'center');

    sgtitle('Analisis de Fouling en la Membrana', 'FontSize', 14, 'FontWeight', 'bold');

end
