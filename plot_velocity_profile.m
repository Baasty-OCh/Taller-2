% =========================================================================
% Universidad de Chile
% Facultad de Ciencias Fisicas y Matematicas
% Departamento de Ingenieria Quimica, Biotecnologia y Materiales
% Taller 2 - Simulacion de Procesos
% =========================================================================
% Archivo     : plot_velocity_profile.m
% Autor       : Grupo WHEY protein
% Fecha       : 01-04-2026
% Descripcion : Genera la visualizacion del perfil de velocidad axial
%               en el modulo cilindrico de ultrafiltracion.
%               Subplot 1: Perfil parabolico vz(r) en la seccion transversal
%               Subplot 2: Mapa de color 2D del campo de velocidad (r, z)
% Entradas    : p  - estructura de parametros
%               vz - campo de velocidad (Nr x Nz) [m/s]
%               fig_handle - handle de la figura
% Salidas     : Ninguna (genera graficos)
% Notas       : Sin cambios respecto a Beta 1. El campo de velocidad es
%               estacionario (Hagen-Poiseuille).
% =========================================================================

function plot_velocity_profile(p, vz, fig_handle)

    figure(fig_handle);

    % --- Subplot 1: Perfil de velocidad radial vz(r) ---
    subplot(2, 2, 1);
    % Graficar perfil simetrico (espejo para r negativo)
    r_mm = p.r * 1e3;      % Convertir a milimetros para mejor visualizacion
    vz_profile = vz(:, 1); % Perfil en cualquier posicion z (es uniforme)

    plot([-flipud(r_mm); r_mm], [flipud(vz_profile); vz_profile], ...
         'b-', 'LineWidth', 2);
    hold on;
    plot(0, max(vz_profile), 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
    hold off;

    xlabel('Posicion radial r [mm]', 'FontSize', 11);
    ylabel('Velocidad axial v_z [m/s]', 'FontSize', 11);
    title('Perfil de Velocidad (Hagen-Poiseuille)', 'FontSize', 12);
    grid on;
    legend('v_z(r)', 'v_{max}', 'Location', 'south');

    % Anotacion con velocidad maxima
    text(0.02, max(vz_profile)*0.85, ...
         sprintf('v_{max} = %.3f m/s\nv_{avg} = %.3f m/s', ...
                 max(vz_profile), p.v_avg), ...
         'FontSize', 9, 'BackgroundColor', 'w');

    % --- Subplot 2: Mapa 2D de velocidad (r vs z) ---
    subplot(2, 2, 2);
    z_cm = p.z * 100;      % Convertir z a centimetros
    r_mm_grid = p.r * 1e3; % r en milimetros

    [Z_grid, R_grid] = meshgrid(z_cm, r_mm_grid);
    pcolor(Z_grid, R_grid, vz);
    shading interp;
    colorbar;
    colormap(gca, 'jet');

    xlabel('Posicion axial z [cm]', 'FontSize', 11);
    ylabel('Posicion radial r [mm]', 'FontSize', 11);
    title('Campo de Velocidad v_z(r,z) [m/s]', 'FontSize', 12);

end
