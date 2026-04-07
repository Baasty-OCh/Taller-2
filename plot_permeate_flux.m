% =========================================================================
% Universidad de Chile
% Facultad de Ciencias Fisicas y Matematicas
% Departamento de Ingenieria Quimica, Biotecnologia y Materiales
% Taller 2 - Simulacion de Procesos
% =========================================================================
% Archivo     : plot_permeate_flux.m
% Autor       : Grupo WHEY protein
% Fecha       : 01-04-2026
% Descripcion : Genera la visualizacion del flujo de permeado transmembrana
%               (Jw) a lo largo del modulo de ultrafiltracion.
%               Ademas grafica perfiles radiales de concentracion en
%               posiciones axiales seleccionadas.
%               Version Beta 2: los perfiles radiales corresponden a un
%               instante de tiempo dado (tipicamente el estado final).
% Entradas    : p  - estructura de parametros
%               C  - campo de concentracion (Nr x Nz) [kg/m^3] en un instante
%               Jw - flujo de permeado (Nz x 1) [m/s]
%               fig_handle - handle de la figura (no usado directamente)
%               t_label - (opcional) tiempo del instante [s]
% Salidas     : Ninguna (genera graficos)
% =========================================================================

function plot_permeate_flux(p, C, Jw, fig_handle, t_label)

    if nargin < 5
        t_label = [];
    end

    figure(fig_handle);

    % --- Figura 2: Flujo de permeado y perfiles radiales ---
    figure('Name', 'Flujo de Permeado y Perfiles de Concentracion', ...
           'NumberTitle', 'off', 'Position', [150, 150, 1000, 450]);

    % --- Subplot 1: Flujo de permeado vs posicion axial ---
    subplot(1, 2, 1);
    z_cm = p.z * 100;
    Jw_LMH = Jw * 3.6e6;      % Convertir m/s a L/(m^2*h) [LMH]

    plot(z_cm, Jw_LMH, 'b-', 'LineWidth', 2);
    xlabel('Posicion axial z [cm]', 'FontSize', 11);
    ylabel('Flujo de permeado J_w [L/(m^2 h)]', 'FontSize', 11);
    title('Flujo Transmembrana vs Posicion Axial', 'FontSize', 12);
    grid on;

    % Anotacion
    text(z_cm(end)*0.3, Jw_LMH(1)*0.95, ...
         sprintf('J_w = %.1f LMH\n(sin fouling, TMP cte.)', Jw_LMH(1)), ...
         'FontSize', 9, 'BackgroundColor', 'w');

    % --- Subplot 2: Perfiles radiales de concentracion ---
    subplot(1, 2, 2);

    % Seleccionar posiciones axiales para graficar
    z_positions = [0.1, 0.25, 0.5, 0.75, 1.0]; % Fracciones del largo total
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
