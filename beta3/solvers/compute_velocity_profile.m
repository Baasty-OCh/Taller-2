% =========================================================================
% Universidad de Chile
% Facultad de Ciencias Fisicas y Matematicas
% Departamento de Ingenieria Quimica, Biotecnologia y Materiales
% Taller 2 - Simulacion de Procesos
% =========================================================================
% Archivo     : compute_velocity_profile.m
% Autor       : Grupo WHEY protein
% Fecha       : 07-04-2026
% Descripcion : Calcula el perfil de velocidad axial en el modulo cilindrico
%               usando la solucion analitica de Hagen-Poiseuille.
%               Sin cambios respecto a Beta 2.
% Entradas    : p - estructura de parametros
% Salidas     : vz - matriz (Nr x Nz) con la velocidad axial [m/s]
% =========================================================================

function vz = compute_velocity_profile(p)

    D_h = 2 * p.R;
    Re  = p.rho * p.v_avg * D_h / p.mu;

    if Re > 2300
        warning('Re = %.0f > 2300. Flujo podria ser turbulento.', Re);
    end

    fprintf('  Numero de Reynolds: Re = %.1f (laminar si Re < 2300)\n', Re);

    vz_1d = 2 * p.v_avg * (1 - (p.r / p.R).^2);
    vz = repmat(vz_1d, 1, p.Nz);

    fprintf('  Velocidad maxima (centro): vz_max = %.4f m/s\n', max(vz_1d));
    fprintf('  Velocidad promedio:        v_avg  = %.4f m/s\n', p.v_avg);

end
