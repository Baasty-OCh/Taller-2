% =========================================================================
% Universidad de Chile
% Facultad de Ciencias Fisicas y Matematicas
% Departamento de Ingenieria Quimica, Biotecnologia y Materiales
% Taller 2 - Simulacion de Procesos
% =========================================================================
% Archivo     : plot_animation.m
% Autor       : Grupo WHEY protein
% Fecha       : 07-04-2026
% Descripcion : Genera animaciones tipo video de la evolucion temporal
%               del proceso de ultrafiltracion con fouling. Nuevo en Beta 3.
%
%               Animacion 1: Campo de concentracion C(r,z,t) como mapa 2D
%                            que evoluciona en el tiempo.
%               Animacion 2: Fouling Rf(z,t) y flujo Jw(z,t) evolucionando
%                            simultaneamente.
%
%               Opcionalmente exporta como GIF animado.
%
% Entradas    : p      - estructura de parametros
%               C_all  - campo de concentracion (Nr x Nz x Nt_save)
%               Rf_all - resistencia de fouling (Nz x Nt_save)
%               Jw_all - flujo de permeado (Nz x Nt_save)
%               t_save - vector de tiempos (Nt_save x 1)
%               save_gif - (opcional) true para guardar GIFs en docs/
% Salidas     : Ninguna (genera animaciones en pantalla y/o GIF)
% =========================================================================

function plot_animation(p, C_all, Rf_all, Jw_all, t_save, save_gif)

    if nargin < 6
        save_gif = false;
    end

    Nt_save = length(t_save);
    z_cm = p.z * 100;
    r_mm = p.r * 1e3;
    [Z_grid, R_grid] = meshgrid(z_cm, r_mm);

    % Determinar rangos globales para escala de color consistente
    C_min = min(C_all(:));
    C_max = max(C_all(:));
    if C_max <= C_min
        C_max = C_min + 1;
    end
    Rf_max_global = max(Rf_all(:));
    if Rf_max_global == 0
        Rf_max_global = 1;
    end
    Jw_LMH_all = Jw_all * 3.6e6;
    Jw_min_global = min(Jw_LMH_all(:));
    Jw_max_global = max(Jw_LMH_all(:));

    % =================================================================
    % ANIMACION 1: Campo de concentracion C(r,z,t) evolucionando
    % =================================================================
    fig1 = figure('Name', 'Animacion: Concentracion C(r,z,t)', ...
                  'NumberTitle', 'off', 'Position', [100, 200, 900, 500]);

    if save_gif
        gif_filename1 = 'docs/animacion_concentracion.gif';
    end

    for k = 1:Nt_save
        C_snap = C_all(:,:, k);

        % Panel izquierdo: mapa 2D de concentracion
        subplot(1, 2, 1);
        pcolor(Z_grid, R_grid, C_snap);
        shading interp;
        caxis([C_min, C_max]);
        colorbar;
        colormap(gca, 'jet');
        xlabel('Posicion axial z [cm]', 'FontSize', 11);
        ylabel('Posicion radial r [mm]', 'FontSize', 11);
        title(sprintf('C(r,z) a t = %.1f s', t_save(k)), 'FontSize', 12);
        hold on;
        plot(z_cm, ones(size(z_cm)) * max(r_mm), 'w--', 'LineWidth', 1.5);
        hold off;

        % Panel derecho: concentracion en la pared vs z
        subplot(1, 2, 2);
        Cw = C_snap(p.Nr, :);
        plot(z_cm, Cw, 'r-', 'LineWidth', 2);
        xlabel('Posicion axial z [cm]', 'FontSize', 11);
        ylabel('C_{pared} [kg/m^3]', 'FontSize', 11);
        title(sprintf('Concentracion en Membrana (t = %.1f s)', t_save(k)), 'FontSize', 12);
        ylim([C_min, C_max]);
        grid on;

        sgtitle(sprintf('Evolucion Temporal - t = %.1f / %.1f s', ...
                t_save(k), t_save(end)), 'FontSize', 13, 'FontWeight', 'bold');

        drawnow;

        % Guardar frame como GIF
        if save_gif
            frame = getframe(fig1);
            im = frame2im(frame);
            [imind, cm] = rgb2ind(im, 256);
            if k == 1
                imwrite(imind, cm, gif_filename1, 'gif', ...
                        'Loopcount', inf, 'DelayTime', 0.3);
            else
                imwrite(imind, cm, gif_filename1, 'gif', ...
                        'WriteMode', 'append', 'DelayTime', 0.3);
            end
        end

        if ~save_gif
            pause(0.15);
        end
    end

    if save_gif
        fprintf('  Guardado: %s\n', gif_filename1);
    end

    % =================================================================
    % ANIMACION 2: Fouling y flujo de permeado evolucionando
    % =================================================================
    fig2 = figure('Name', 'Animacion: Fouling y Flujo', ...
                  'NumberTitle', 'off', 'Position', [150, 150, 1000, 500]);

    if save_gif
        gif_filename2 = 'docs/animacion_fouling.gif';
    end

    for k = 1:Nt_save

        % Panel izquierdo: Rf(z) con area sombreada
        subplot(1, 2, 1);
        Rf_snap = Rf_all(:, k);
        area(z_cm, Rf_snap, 'FaceColor', [1, 0.6, 0.6], ...
             'EdgeColor', 'r', 'LineWidth', 2, 'FaceAlpha', 0.6);
        xlabel('Posicion axial z [cm]', 'FontSize', 11);
        ylabel('R_f [1/m]', 'FontSize', 11);
        title(sprintf('Resistencia de Fouling (t = %.1f s)', t_save(k)), 'FontSize', 12);
        ylim([0, max(Rf_max_global * 1.1, p.Rm * 0.1)]);
        grid on;
        hold on;
        yline(p.Rm, 'k--', 'LineWidth', 1, 'Label', 'R_m');
        hold off;

        % Panel derecho: Jw(z)
        subplot(1, 2, 2);
        Jw_snap_LMH = Jw_all(:, k) * 3.6e6;
        plot(z_cm, Jw_snap_LMH, 'b-', 'LineWidth', 2);
        xlabel('Posicion axial z [cm]', 'FontSize', 11);
        ylabel('J_w [L/(m^2 h)]', 'FontSize', 11);
        title(sprintf('Flujo de Permeado (t = %.1f s)', t_save(k)), 'FontSize', 12);
        ylim([max(0, Jw_min_global * 0.9), Jw_max_global * 1.05]);
        grid on;

        % Anotacion con valor promedio
        text(z_cm(end)*0.5, Jw_max_global*0.95, ...
             sprintf('J_w medio = %.1f LMH', mean(Jw_snap_LMH)), ...
             'FontSize', 10, 'BackgroundColor', 'w', ...
             'HorizontalAlignment', 'center');

        sgtitle(sprintf('Fouling en Membrana - t = %.1f / %.1f s', ...
                t_save(k), t_save(end)), 'FontSize', 13, 'FontWeight', 'bold');

        drawnow;

        % Guardar frame como GIF
        if save_gif
            frame = getframe(fig2);
            im = frame2im(frame);
            [imind, cm] = rgb2ind(im, 256);
            if k == 1
                imwrite(imind, cm, gif_filename2, 'gif', ...
                        'Loopcount', inf, 'DelayTime', 0.3);
            else
                imwrite(imind, cm, gif_filename2, 'gif', ...
                        'WriteMode', 'append', 'DelayTime', 0.3);
            end
        end

        if ~save_gif
            pause(0.15);
        end
    end

    if save_gif
        fprintf('  Guardado: %s\n', gif_filename2);
    end

end
