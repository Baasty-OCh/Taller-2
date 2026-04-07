% =========================================================================
% Universidad de Chile
% Facultad de Ciencias Fisicas y Matematicas
% Departamento de Ingenieria Quimica, Biotecnologia y Materiales
% Taller 2 - Simulacion de Procesos
% =========================================================================
% Archivo     : plot_fouling_placeholder.m
% Autor       : Grupo WHEY protein
% Fecha       : 01-04-2026
% Descripcion : Genera un grafico placeholder (vacio) para la evolucion
%               del fouling en la membrana de ultrafiltracion.
%               Sin cambios respecto a Beta 1.
% Entradas    : p - estructura de parametros
%               fig_handle - handle de la figura principal
% Salidas     : Ninguna (genera grafico placeholder)
% =========================================================================

function plot_fouling_placeholder(p, fig_handle)

    figure(fig_handle);

    % --- Subplot 4: Fouling (placeholder) ---
    subplot(2, 2, 4);

    % Datos placeholder: resistencia de fouling = 0 en todas las posiciones
    z_cm = p.z * 100;
    Rf_placeholder = zeros(size(p.z));

    plot(z_cm, Rf_placeholder, 'r--', 'LineWidth', 2);

    xlabel('Posicion axial z [cm]', 'FontSize', 11);
    ylabel('Resistencia de fouling R_f [1/m]', 'FontSize', 11);
    title('Evolucion de Fouling (PLACEHOLDER)', 'FontSize', 12);
    grid on;
    ylim([-0.1e12, 2e12]);  % Rango esperado para versiones futuras

end
