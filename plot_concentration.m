% =========================================================================
% Universidad de Chile
% Facultad de Ciencias Fisicas y Matematicas
% Departamento de Ingenieria Quimica, Biotecnologia y Materiales
% Taller 2 - Simulacion de Procesos
% =========================================================================
% Archivo     : plot_concentration.m
% Autor       : Grupo WHEY protein
% Fecha       : 01-04-2026
% Descripcion : Genera la visualizacion del campo de concentracion de
%               proteina de suero en el modulo de ultrafiltracion.
%               Subplot 3: Mapa 2D de concentracion C(r,z) en un instante.
%               Version Beta 2: recibe C en un instante dado y etiqueta
%               el tiempo en el titulo.
% Entradas    : p - estructura de parametros
%               C - campo de concentracion (Nr x Nz) [kg/m^3] en un instante
%               fig_handle - handle de la figura
%               t_label - (opcional) tiempo del instante [s] para el titulo
% Salidas     : Ninguna (genera graficos)
% =========================================================================

function plot_concentration(p, C, fig_handle, t_label)

    if nargin < 4
        t_label = [];
    end

    figure(fig_handle);

    % --- Subplot 3: Mapa 2D de concentracion ---
    subplot(2, 2, 3);
    z_cm = p.z * 100;          % z en centimetros
    r_mm = p.r * 1e3;          % r en milimetros

    [Z_grid, R_grid] = meshgrid(z_cm, r_mm);
    pcolor(Z_grid, R_grid, C);
    shading interp;
    colorbar;
    colormap(gca, 'jet');

    xlabel('Posicion axial z [cm]', 'FontSize', 11);
    ylabel('Posicion radial r [mm]', 'FontSize', 11);

    if isempty(t_label)
        title('Concentracion de Proteina C(r,z) [kg/m^3]', 'FontSize', 12);
    else
        title(sprintf('Concentracion C(r,z,t=%.1f s) [kg/m^3]', t_label), 'FontSize', 12);
    end

    % Agregar linea indicando la pared de membrana
    hold on;
    plot(z_cm, ones(size(z_cm)) * max(r_mm), 'w--', 'LineWidth', 1.5);
    text(z_cm(end)*0.5, max(r_mm)*0.95, 'Membrana', ...
         'Color', 'black', 'FontSize', 9, 'HorizontalAlignment', 'center');
    hold off;

end
