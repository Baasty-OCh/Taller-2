% =========================================================================
% Universidad de Chile
% Facultad de Ciencias Fisicas y Matematicas
% Departamento de Ingenieria Quimica, Biotecnologia y Materiales
% Taller 2 - Simulacion de Procesos
% =========================================================================
% Archivo     : solve_concentration.m
% Autor       : Grupo WHEY protein
% Fecha       : 01-04-2026
% Descripcion : Resuelve la ecuacion transitoria de transporte de
%               concentracion de proteina de suero en el modulo de
%               ultrafiltracion.
%               Version Beta 2: C = C(r,z,t) transitorio.
% Entradas    : p  - estructura de parametros
%               vz - perfil de velocidad axial (Nr x Nz)
%               Jw - flujo de permeado en la pared [m/s] (vector Nz x 1)
% Salidas     : C_all  - campo de concentracion en instantaneas
%                         (Nr x Nz x Nt_save) [kg/m^3]
%               t_save - vector de tiempos correspondientes (Nt_save x 1) [s]
% Notas       : Ecuacion gobernante (conveccion-difusion 2D axisimetrica
%               transitoria):
%
%                 dC/dt + vz(r) * dC/dz = D * (1/r) * d/dr(r * dC/dr)
%
%               Condiciones de borde:
%                 - r = 0: dC/dr = 0  (simetria axial)
%                 - r = R: D * dC/dr = Jw * sigma * C  (balance en la membrana)
%                 - z = 0: C = C0     (concentracion de alimentacion uniforme)
%
%               Condicion inicial:
%                 - t = 0: C(r,z,0) = C0  (concentracion uniforme en todo
%                          el dominio, tubo lleno de alimentacion fresca)
%
%               Metodo numerico:
%                 - Euler implicito en tiempo (backward Euler)
%                 - Upwind de primer orden en z (conveccion)
%                 - Diferencias centradas en r (difusion) con esquema
%                   implicito (sistema tridiagonal)
%                 - Marcha en z para cada paso temporal, resolviendo un
%                   sistema tridiagonal en r por estacion axial
%                 - El esquema es incondicionalmente estable
%
%               Discretizacion:
%                 [C^{n+1}(i,j) - C^n(i,j)] / dt
%                     + vz(i,j) * [C^{n+1}(i,j) - C^{n+1}(i,j-1)] / dz
%                     = D * L_r[C^{n+1}(i,j)]
%
%               donde L_r es el operador de difusion radial en cilindricas.
%               Esto da un sistema tridiagonal en r identico al de Beta 1
%               pero con coeficiente diagonal modificado (1/dt + vz/dz)
%               y RHS modificado (C^n/dt + vz/dz * C^{n+1}_{j-1}).
% =========================================================================

function [C_all, t_save] = solve_concentration(p, vz, Jw)

    Nr = p.Nr;
    Nz = p.Nz;
    dt = p.dt;
    Nt = round(p.t_end / dt);

    % --- Determinar intervalos para guardar instantaneas ---
    save_interval = max(1, round(Nt / (p.Nt_save - 1)));

    % --- Precomputar matrices tridiagonales para cada estacion z ---
    % Las matrices no cambian entre pasos temporales porque vz, Jw y
    % la malla son estacionarios. Solo el RHS cambia en cada paso.
    fprintf('  Precomputando matrices tridiagonales...\n');
    A_all = cell(Nz, 1);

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

        % Nodo en la pared (r = R): condicion de flujo en la membrana
        rN = p.r(Nr);
        a_minus_N  = p.D / (p.dr^2) * (1 - p.dr / (2 * rN));
        a_center_N = 2 * p.D / (p.dr^2);
        a_plus_N   = p.D / (p.dr^2) * (1 + p.dr / (2 * rN));
        beta_N     = 1/dt + vz(Nr, j) / p.dz;

        Jw_local    = Jw(j);
        ghost_coeff = 2 * p.dr * Jw_local * p.sigma / p.D;

        A(Nr, Nr-1) = -(a_minus_N + a_plus_N);
        A(Nr, Nr)   = beta_N + a_center_N + a_plus_N * ghost_coeff;

        A_all{j} = A;
    end

    % --- Precomputar vectores de coeficientes para el RHS ---
    % b(i) = C_old(i,j)/dt + vz(i,j)/dz * C_new(i,j-1)
    % Coeficiente temporal: 1/dt (constante para todos los nodos)
    % Coeficiente convectivo: vz(:,j)/dz (precomputar por columna)
    conv_coeff = vz / p.dz;   % (Nr x Nz)

    % --- Condicion inicial: concentracion uniforme C0 ---
    C = p.C0 * ones(Nr, Nz);

    % --- Almacenamiento de instantaneas ---
    C_all = zeros(Nr, Nz, p.Nt_save);
    t_save = zeros(p.Nt_save, 1);
    C_all(:,:,1) = C;
    t_save(1) = 0;
    save_count = 1;

    % --- Bucle temporal ---
    fprintf('  Integrando en tiempo: %d pasos (dt = %.4f s, t_end = %.1f s)\n', ...
            Nt, dt, p.t_end);
    progress_interval = max(1, round(Nt / 10));

    for n = 1:Nt

        C_old = C;
        
        if n < 5
            p.c0 = 5;
        else
            p.C0 = 0;
        end

        % Condicion de borde en la entrada: C(r, z=0, t) = C0
        C(:, 1) = p.C0;

        % Marcha en z (j = 2 a Nz)
        for j = 2:Nz
            % RHS vectorizado: b = C_old(:,j)/dt + vz(:,j)/dz .* C(:,j-1)
            b = C_old(:, j) / dt + conv_coeff(:, j) .* C(:, j-1);

            % Resolver sistema tridiagonal
            C_new = A_all{j} \ b;

            % Asegurar concentracion no negativa
            C_new(C_new < 0) = 0;

            C(:, j) = C_new;
        end

        % Guardar instantanea si corresponde
        if mod(n, save_interval) == 0 || n == Nt
            save_count = save_count + 1;
            if save_count <= p.Nt_save
                C_all(:,:, save_count) = C;
                t_save(save_count) = n * dt;
            end
        end

        % Indicador de progreso
        if mod(n, progress_interval) == 0
            fprintf('  Progreso: %3d%% (t = %.2f s)\n', round(100*n/Nt), n*dt);
        end
    end

    % --- Recortar arreglos si se guardaron menos instantaneas ---
    C_all  = C_all(:,:, 1:save_count);
    t_save = t_save(1:save_count);

    % --- Reporte de resultados ---
    C_final = C_all(:,:, end);
    fprintf('  Simulacion transitoria completada.\n');
    fprintf('  Instantaneas guardadas: %d\n', save_count);
    fprintf('  Concentracion en entrada (z=0):              C0 = %.2f kg/m^3\n', p.C0);
    fprintf('  Concentracion en pared, salida (t=%.1f s):   Cw = %.2f kg/m^3\n', ...
            t_save(end), C_final(end, end));
    fprintf('  Concentracion en centro, salida (t=%.1f s):  Cc = %.2f kg/m^3\n', ...
            t_save(end), C_final(1, end));

end
