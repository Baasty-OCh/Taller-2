% =========================================================================
% Universidad de Chile
% Facultad de Ciencias Fisicas y Matematicas
% Departamento de Ingenieria Quimica, Biotecnologia y Materiales
% Taller 2 - Simulacion de Procesos
% =========================================================================
% Archivo     : plot_concentration.m
% Autor       : Grupo WHEY protein
% Fecha       : 07-04-2026
% Descripcion : Visualizacion del campo de concentracion 2D en un instante.
%               Sin cambios respecto a Beta 2.
% =========================================================================

function plot_concentration(p, C, fig_handle, t_label)

    if nargin < 4
        t_label = [];
    end

    figure(fig_handle);

    subplot(2, 2, 3);
    z_cm = p.z * 100;
    r_mm = p.r * 1e3;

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

    hold on;
    plot(z_cm, ones(size(z_cm)) * max(r_mm), 'w--', 'LineWidth', 1.5);
    text(z_cm(end)*0.5, max(r_mm)*0.95, 'Membrana', ...
         'Color', 'black', 'FontSize', 9, 'HorizontalAlignment', 'center');
    hold off;

end
