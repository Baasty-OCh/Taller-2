% =========================================================================
% Universidad de Chile
% Facultad de Ciencias Fisicas y Matematicas
% Departamento de Ingenieria Quimica, Biotecnologia y Materiales
% Taller 2 - Simulacion de Procesos
% =========================================================================
% Archivo     : plot_permeate_flux.m
% Autor       : Grupo WHEY protein
% Fecha       : 07-04-2026
% Descripcion : Visualizacion del flujo de permeado y perfiles radiales.
%               Version Beta 3: Jw ahora varia con z (por fouling no
%               uniforme) y con el tiempo.
% Entradas    : p  - estructura de parametros
%               C  - campo de concentracion (Nr x Nz) en un instante
%               Jw - flujo de permeado (Nz x 1) en el mismo instante
%               fig_handle - handle de la figura
%               t_label - (opcional) tiempo del instante [s]
% =========================================================================

function plot_permeate_flux(p, C, Jw, fig_handle, t_label)

    if nargin < 5
        t_label = [];
    end

    figure(fig_handle);

    figure('Name', 'Flujo de Permeado y Perfiles de Concentracion', ...
           'NumberTitle', 'off', 'Position', [150, 150, 1000, 450]);

    % --- Subplot 1: Flujo de permeado vs posicion axial ---
    subplot(1, 2, 1);
    z_cm = p.z * 100;
    Jw_LMH = Jw * 3.6e6;

    plot(z_cm, Jw_LMH, 'b-', 'LineWidth', 2);
    xlabel('Posicion axial z [cm]', 'FontSize', 11);
    ylabel('Flujo de permeado J_w [L/(m^2 h)]', 'FontSize', 11);
    if isempty(t_label)
        title('Flujo Transmembrana vs Posicion Axial', 'FontSize', 12);
    else
        title(sprintf('Flujo Transmembrana (t = %.1f s)', t_label), 'FontSize', 12);
    end
    grid on;

    text(z_cm(end)*0.3, max(Jw_LMH)*0.95, ...
         sprintf('J_w medio = %.1f LMH\nJ_w min = %.1f LMH', ...
                 mean(Jw_LMH), min(Jw_LMH)), ...
         'FontSize', 9, 'BackgroundColor', 'w');

    % --- Subplot 2: Perfiles radiales de concentracion ---
    subplot(1, 2, 2);

    z_positions = [0.1, 0.25, 0.5, 0.75, 1.0];
    colors = lines(length(z_positions));
    legend_entries = cell(length(z_positions), 1);

    r_mm = p.r * 1e3;

    for k = 1:length(z_positions)
        j_idx = max(1, round(z_positions(k) * (p.Nz - 1)) + 1);
        j_idx = min(j_idx, p.Nz);

        plot(r_mm, C(:, j_idx), '-', 'LineWidth', 1.8, 'Color', colors(k,:));
        hold on;

        z_actual_cm = p.z(j_idx) * 100;
        legend_entries{k} = sprintf('z = %.1f cm', z_actual_cm);
    end
    hold off;

    xlabel('Posicion radial r [mm]', 'FontSize', 11);
    ylabel('Concentracion C [kg/m^3]', 'FontSize', 11);
    if isempty(t_label)
        title('Perfiles Radiales de Concentracion', 'FontSize', 12);
    else
        title(sprintf('Perfiles Radiales (t = %.1f s)', t_label), 'FontSize', 12);
    end
    legend(legend_entries, 'Location', 'northwest', 'FontSize', 9);
    grid on;

end
