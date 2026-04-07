% =========================================================================
% Universidad de Chile
% Facultad de Ciencias Fisicas y Matematicas
% Departamento de Ingenieria Quimica, Biotecnologia y Materiales
% Taller 2 - Simulacion de Procesos
% =========================================================================
% Archivo     : plot_temporal_evolution.m
% Autor       : Grupo WHEY protein
% Fecha       : 01-04-2026
% Descripcion : Genera graficos de la evolucion temporal del campo de
%               concentracion. Nuevo en Beta 2.
%               Subplot 1: Concentracion en la pared (r=R) vs tiempo en
%                           posiciones axiales seleccionadas.
%               Subplot 2: Mapas 2D de concentracion en instantes
%                           temporales seleccionados.
% Entradas    : p      - estructura de parametros
%               C_all  - campo de concentracion (Nr x Nz x Nt_save)
%               t_save - vector de tiempos (Nt_save x 1)
% Salidas     : Ninguna (genera graficos)
% =========================================================================

function plot_temporal_evolution(p, C_all, t_save)

    Nt_save = length(t_save);

    figure('Name', 'Evolucion Temporal de Concentracion (Beta 2)', ...
           'NumberTitle', 'off', 'Position', [200, 100, 1100, 500]);

    % --- Subplot 1: Concentracion en la pared vs tiempo ---
    subplot(1, 2, 1);

    z_positions = [0.1, 0.25, 0.5, 0.75, 1.0];  % Fracciones del largo
    colors = lines(length(z_positions));
    legend_entries = cell(length(z_positions), 1);

    for k = 1:length(z_positions)
        j_idx = max(1, round(z_positions(k) * (p.Nz - 1)) + 1);
        j_idx = min(j_idx, p.Nz);

        % Extraer concentracion en la pared (r=R, i=Nr) para cada instante
        Cw_vs_t = squeeze(C_all(p.Nr, j_idx, :));

        plot(t_save, Cw_vs_t, '-', 'LineWidth', 1.8, 'Color', colors(k,:));
        hold on;

        z_actual_cm = p.z(j_idx) * 100;
        legend_entries{k} = sprintf('z = %.1f cm', z_actual_cm);
    end
    hold off;

    xlabel('Tiempo t [s]', 'FontSize', 11);
    ylabel('C_{pared} [kg/m^3]', 'FontSize', 11);
    title('Concentracion en la Membrana vs Tiempo', 'FontSize', 12);
    legend(legend_entries, 'Location', 'southeast', 'FontSize', 9);
    grid on;

    % --- Subplot 2: Instantaneas del campo de concentracion ---
    subplot(1, 2, 2);

    % Seleccionar 4-5 instantes distribuidos en el tiempo
    if Nt_save >= 5
        snap_indices = round(linspace(1, Nt_save, 5));
    else
        snap_indices = 1:Nt_save;
    end
    % Evitar duplicados
    snap_indices = unique(snap_indices);

    z_cm = p.z * 100;
    colors_t = lines(length(snap_indices));
    legend_entries_t = cell(length(snap_indices), 1);

    for k = 1:length(snap_indices)
        idx = snap_indices(k);
        C_snap = C_all(:,:, idx);

        % Graficar concentracion en la pared vs z
        Cw_vs_z = C_snap(p.Nr, :);
        plot(z_cm, Cw_vs_z, '-', 'LineWidth', 1.8, 'Color', colors_t(k,:));
        hold on;

        legend_entries_t{k} = sprintf('t = %.1f s', t_save(idx));
    end
    hold off;

    xlabel('Posicion axial z [cm]', 'FontSize', 11);
    ylabel('C_{pared} [kg/m^3]', 'FontSize', 11);
    title('Concentracion en la Membrana vs Posicion Axial', 'FontSize', 12);
    legend(legend_entries_t, 'Location', 'northwest', 'FontSize', 9);
    grid on;

end
