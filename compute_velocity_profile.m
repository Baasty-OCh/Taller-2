% =========================================================================
% Universidad de Chile
% Facultad de Ciencias Fisicas y Matematicas
% Departamento de Ingenieria Quimica, Biotecnologia y Materiales
% Taller 2 - Simulacion de Procesos
% =========================================================================
% Archivo     : compute_velocity_profile.m
% Autor       : Grupo WHEY protein
% Fecha       : 01-04-2026
% Descripcion : Calcula el perfil de velocidad axial en el modulo cilindrico
%               usando la solucion analitica de Hagen-Poiseuille para flujo
%               laminar completamente desarrollado.
% Entradas    : p - estructura de parametros (ver get_parameters.m)
% Salidas     : vz - matriz (Nr x Nz) con la velocidad axial [m/s]
%                     En esta version simplificada, vz no varia con z.
% Notas       : Ecuacion de Hagen-Poiseuille:
%                   vz(r) = 2 * v_avg * (1 - (r/R)^2)
%               Esta es la solucion analitica de Navier-Stokes para:
%                 - Flujo estacionario
%                 - Incompresible
%                 - Laminar completamente desarrollado
%                 - Sin efectos de entrada
%               El numero de Reynolds debe verificarse: Re = rho*v*D/mu
%               NOTA BETA 2: El campo de velocidad permanece estacionario.
%               Solo el campo de concentracion es transitorio.
% =========================================================================

function vz = compute_velocity_profile(p)

    % --- Verificacion del regimen de flujo ---
    D_h = 2 * p.R;                          % [m] Diametro hidraulico
    Re  = p.rho * p.v_avg * D_h / p.mu;     % [-] Numero de Reynolds

    if Re > 2300
        warning('Re = %.0f > 2300. El flujo podria ser turbulento. El modelo de Hagen-Poiseuille supone flujo laminar.', Re);
    end

    fprintf('  Numero de Reynolds: Re = %.1f (laminar si Re < 2300)\n', Re);

    % --- Perfil de velocidad parabolico (Hagen-Poiseuille) ---
    % vz(r) = 2 * v_avg * [1 - (r/R)^2]
    % Velocidad maxima en el centro (r=0): vz_max = 2 * v_avg
    % Velocidad en la pared (r=R): vz = 0 (condicion de no deslizamiento)
    vz_1d = 2 * p.v_avg * (1 - (p.r / p.R).^2);

    % --- Expandir a malla 2D (Nr x Nz) ---
    % Como el flujo esta completamente desarrollado, vz no depende de z
    vz = repmat(vz_1d, 1, p.Nz);

    fprintf('  Velocidad maxima (centro): vz_max = %.4f m/s\n', max(vz_1d));
    fprintf('  Velocidad promedio:        v_avg  = %.4f m/s\n', p.v_avg);

end
