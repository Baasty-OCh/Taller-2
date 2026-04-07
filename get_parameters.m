% =========================================================================
% Universidad de Chile
% Facultad de Ciencias Fisicas y Matematicas
% Departamento de Ingenieria Quimica, Biotecnologia y Materiales
% Taller 2 - Simulacion de Procesos
% =========================================================================
% Archivo     : get_parameters.m
% Autor       : Grupo WHEY protein
% Fecha       : 01-04-2026
% Descripcion : Define y retorna todos los parametros fisicos, geometricos
%               y operacionales del modulo de ultrafiltracion para la
%               purificacion de proteinas de suero lacteo.
%               Version Beta 2: incluye parametros temporales para el
%               modelo transitorio de concentracion C(r,z,t).
% Entradas    : Ninguna
% Salidas     : p - estructura con todos los parametros del modelo
% Notas       : Los valores corresponden a condiciones tipicas de
%               ultrafiltracion de proteinas de suero (whey proteins) en
%               modulos tubulares a escala de laboratorio/piloto.
%               Sistema axisimetrico en coordenadas cilindricas.
% =========================================================================

function p = get_parameters()

    % --- Parametros geometricos del modulo cilindrico ---
    p.R     = 0.5e-3;      % [m] Radio interno del tubo/canal de alimentacion
    p.L     = 10.0;        % [m] Largo del modulo de ultrafiltracion

    % --- Parametros del fluido (suero lacteo acuoso, ~25 C) ---
    p.mu    = 1.0e-3;      % [Pa*s] Viscosidad dinamica del permeado/suero
    p.rho   = 1020;        % [kg/m^3] Densidad del suero lacteo

    % --- Condiciones operacionales ---
    p.v_avg = 0.1;         % [m/s] Velocidad axial promedio de alimentacion
    p.dP_tm = 1.0e5;       % [Pa] Presion transmembrana (TMP) promedio

    % --- Parametros de transporte de proteina ---
    p.D     = 6.9e-10;     % [m^2/s] Coeficiente de difusion de beta-lactoglobulina 6.9e-11
                            %          (proteina de suero principal, ~18 kDa, en agua a 25 C)
    p.C0    = 10;          % [kg/m^3] Concentracion de proteina en la alimentacion
                            %          (~1% p/v, tipico para suero lacteo)
    p.sigma = 0.95;        % [-] Coeficiente de rechazo de la membrana (0 a 1)
                            %      sigma=1 => rechazo total; sigma=0.95 => pasa 5%

    % --- Parametros de la membrana (sin fouling) ---
    p.Rm    = 1.0e12;      % [1/m] Resistencia intrinseca de la membrana limpia
                            %        Valor tipico para membranas UF de 10-30 kDa MWCO

    % --- Parametros de discretizacion espacial ---
    p.Nr    = 50;          % [-] Numero de nodos en la direccion radial
    p.Nz    = 200;         % [-] Numero de nodos en la direccion axial

    % --- Parametros temporales (Beta 2) ---
    p.t_end   = 0;        % [s] Tiempo total de simulacion
                            %      ~17 tiempos de residencia (tau = L/v_avg = 0.6 s)
                            %      Suficiente para alcanzar estado estacionario
    p.dt      = 0.005;     % [s] Paso temporal
                            %      CFL = v_max*dt/dz ~ 3.3 (estable por esquema implicito)
    p.Nt_save = 21;        % [-] Numero de instantaneas temporales a guardar
                            %      Incluye t=0 y t=t_end

    % --- Parametros de fouling (placeholder para version futura) ---
    p.Rf0   = 0;           % [1/m] Resistencia de fouling inicial (cero en esta version)
    p.kf    = 0;           % [1/(m*s)] Constante cinetica de fouling (cero, placeholder)

    % --- Vectores de coordenadas ---
    p.dr    = p.R / (p.Nr - 1);    % [m] Paso radial
    p.dz    = p.L / (p.Nz - 1);    % [m] Paso axial
    p.r     = linspace(0, p.R, p.Nr)';  % [m] Vector de posiciones radiales
    p.z     = linspace(0, p.L, p.Nz)';  % [m] Vector de posiciones axiales

end
