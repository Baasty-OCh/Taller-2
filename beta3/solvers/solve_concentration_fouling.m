% =========================================================================
% Universidad de Chile
% Facultad de Ciencias Fisicas y Matematicas
% Departamento de Ingenieria Quimica, Biotecnologia y Materiales
% Taller 2 - Simulacion de Procesos
% =========================================================================
% Archivo     : solve_concentration_fouling.m
% Autor       : Grupo WHEY protein
% Fecha       : 07-04-2026
% Descripcion : Resuelve la ecuacion transitoria de transporte de
%               concentracion acoplada con un modelo de fouling.
%               Version Beta 3.
%
%               Ecuaciones gobernantes:
%                 dC/dt + vz(r) * dC/dz = D * (1/r) * d/dr(r * dC/dr)
%                 dRf/dt = kf * C_wall(z,t) * Jw(z,t)
%                 Jw(z,t) = dP_tm / (mu * (Rm + Rf(z,t)))
%
%               El acoplamiento es:
%                 C_wall -> Jw (a traves de BC en la membrana)
%                 Jw -> Rf (a traves de la cinetica de fouling)
%                 Rf -> Jw (a traves de la resistencia total)
%
% Entradas    : p  - estructura de parametros
%               vz - perfil de velocidad axial (Nr x Nz)
% Salidas     : C_all  - campo de concentracion (Nr x Nz x Nt_save)
%               Rf_all - resistencia de fouling (Nz x Nt_save)
%               Jw_all - flujo de permeado (Nz x Nt_save)
%               t_save - vector de tiempos (Nt_save x 1)
% =========================================================================

function [C_all, Rf_all, Jw_all, t_save] = solve_concentration_fouling(p, vz)

    Nr = p.Nr;
    Nz = p.Nz;
    dt = p.dt;
    Nt = round(p.t_end / dt);

    % --- Determinar intervalos para guardar instantaneas ---
    save_interval = max(1, round(Nt / (p.Nt_save - 1)));

    % --- Precomputar parte de las matrices tridiagonales ---
    % Las matrices dependen de Jw(j) solo en la fila del nodo de pared
    % (a traves del ghost_coeff). Precomputamos la parte base y guardamos
    % los coeficientes necesarios para actualizar la fila de pared.
    fprintf('  Precomputando matrices tridiagonales (parte base)...\n');
    A_base = cell(Nz, 1);
    a_plus_wall = zeros(Nz, 1);

    for j = 2:Nz
        A = zeros(Nr, Nr);

        % Nodo central (r = 0): condicion de simetria (L'Hopital)
        alpha_0 = p.D * 4.0 / (p.dr^2);
        beta_0  = 1/dt + vz(1, j) / p.dz;
        A(1, 1) = beta_0 + alpha_0;
        A(1, 2) = -alpha_0;

        % Nodos interiores (i = 2 a Nr-1)
        for i = 2:(Nr - 1)
            ri = p.r(i);
            a_minus  = p.D / (p.dr^2) * (1 - p.dr / (2 * ri));
            a_center = 2 * p.D / (p.dr^2);
            a_plus   = p.D / (p.dr^2) * (1 + p.dr / (2 * ri));
            beta_i   = 1/dt + vz(i, j) / p.dz;

            A(i, i-1) = -a_minus;
            A(i, i)   = beta_i + a_center;
            A(i, i+1) = -a_plus;
        end

        % Nodo en la pared (r = R): parte base SIN ghost_coeff
        rN = p.r(Nr);
        a_minus_N  = p.D / (p.dr^2) * (1 - p.dr / (2 * rN));
        a_center_N = 2 * p.D / (p.dr^2);
        a_plus_N   = p.D / (p.dr^2) * (1 + p.dr / (2 * rN));
        beta_N     = 1/dt + vz(Nr, j) / p.dz;

        A(Nr, Nr-1) = -(a_minus_N + a_plus_N);
        A(Nr, Nr)   = beta_N + a_center_N;  % ghost term added per timestep

        A_base{j} = A;
        a_plus_wall(j) = a_plus_N;
    end

    % --- Precomputar coeficientes convectivos ---
    conv_coeff = vz / p.dz;   % (Nr x Nz)

    % --- Condiciones iniciales ---
    C  = p.C0 * ones(Nr, Nz);
    Rf = p.Rf0 * ones(Nz, 1);

    % --- Almacenamiento de instantaneas ---
    C_all  = zeros(Nr, Nz, p.Nt_save);
    Rf_all = zeros(Nz, p.Nt_save);
    Jw_all = zeros(Nz, p.Nt_save);
    t_save = zeros(p.Nt_save, 1);

    % Guardar condicion inicial
    Jw_init = p.dP_tm ./ (p.mu * (p.Rm + Rf));
    C_all(:,:,1) = C;
    Rf_all(:,1)  = Rf;
    Jw_all(:,1)  = Jw_init;
    t_save(1)    = 0;
    save_count   = 1;

    % --- Bucle temporal ---
    fprintf('  Integrando en tiempo: %d pasos (dt = %.4f s, t_end = %.1f s)\n', ...
            Nt, dt, p.t_end);
    fprintf('  Modelo de fouling: dRf/dt = kf * C_wall * Jw\n');
    fprintf('  kf = %.2e m/kg\n', p.kf);
    progress_interval = max(1, round(Nt / 10));

    for n = 1:Nt

        % 1. Calcular flujo de permeado con Rf actual
        Jw = p.dP_tm ./ (p.mu * (p.Rm + Rf));

        C_old = C;

        % Condicion de borde en la entrada: C(r, z=0, t) = C0
        C(:, 1) = p.C0;

        % 2. Marcha en z (j = 2 a Nz)
        for j = 2:Nz
            % Actualizar matriz con ghost_coeff actual (depende de Jw(j))
            ghost_coeff = 2 * p.dr * Jw(j) * p.sigma / p.D;
            A = A_base{j};
            A(Nr, Nr) = A(Nr, Nr) + a_plus_wall(j) * ghost_coeff;

            % RHS vectorizado
            b = C_old(:, j) / dt + conv_coeff(:, j) .* C(:, j-1);

            % Resolver sistema tridiagonal
            C_new = A \ b;

            % Asegurar concentracion no negativa
            C_new(C_new < 0) = 0;

            C(:, j) = C_new;
        end

        % 3. Actualizar fouling: dRf/dt = kf * C_wall * Jw
        C_wall = C(Nr, :)';     % Concentracion en la pared (Nz x 1)
        dRf = p.kf * C_wall .* Jw * dt;
        Rf = Rf + dRf;

        % Guardar instantanea si corresponde
        if mod(n, save_interval) == 0 || n == Nt
            save_count = save_count + 1;
            if save_count <= p.Nt_save
                C_all(:,:, save_count)  = C;
                Rf_all(:, save_count)   = Rf;
                Jw_all(:, save_count)   = Jw;
                t_save(save_count)      = n * dt;
            end
        end

        % Indicador de progreso
        if mod(n, progress_interval) == 0
            Jw_avg = mean(Jw) * 3.6e6;  % LMH
            Rf_avg = mean(Rf);
            fprintf('  Progreso: %3d%% (t = %.1f s, Jw_avg = %.1f LMH, Rf_avg = %.2e)\n', ...
                    round(100*n/Nt), n*dt, Jw_avg, Rf_avg);
        end
    end

    % --- Recortar arreglos si se guardaron menos instantaneas ---
    C_all  = C_all(:,:, 1:save_count);
    Rf_all = Rf_all(:, 1:save_count);
    Jw_all = Jw_all(:, 1:save_count);
    t_save = t_save(1:save_count);

    % --- Reporte de resultados ---
    C_final = C_all(:,:, end);
    Rf_final = Rf_all(:, end);
    Jw_final = Jw_all(:, end);
    fprintf('  Simulacion con fouling completada.\n');
    fprintf('  Instantaneas guardadas: %d\n', save_count);
    fprintf('  --- Estado final (t = %.1f s) ---\n', t_save(end));
    fprintf('  Cw_max (pared, salida):  %.2f kg/m^3\n', C_final(end, end));
    fprintf('  Rf_max (salida):         %.2e 1/m\n', max(Rf_final));
    fprintf('  Rf_avg:                  %.2e 1/m\n', mean(Rf_final));
    fprintf('  Jw_min:                  %.4e m/s (%.1f LMH)\n', ...
            min(Jw_final), min(Jw_final)*3.6e6);
    fprintf('  Jw_max:                  %.4e m/s (%.1f LMH)\n', ...
            max(Jw_final), max(Jw_final)*3.6e6);
    fprintf('  Reduccion de Jw:         %.1f%%\n', ...
            100*(1 - mean(Jw_final)/mean(Jw_all(:,1))));

end
