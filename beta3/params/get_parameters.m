% =========================================================================
% Universidad de Chile
% Facultad de Ciencias Fisicas y Matematicas
% Departamento de Ingenieria Quimica, Biotecnologia y Materiales
% Taller 2 - Simulacion de Procesos
% =========================================================================
% Archivo     : get_parameters.m
% Autor       : Grupo WHEY protein
% Fecha       : 07-04-2026
% Descripcion : Define y retorna todos los parametros fisicos, geometricos
%               y operacionales del modulo de ultrafiltracion.
%               Version Beta 3: incluye parametros de fouling activos.
%               Modelo de fouling: dRf/dt = kf * C_wall * Jw
%               Flujo acoplado: Jw = dP_tm / (mu * (Rm + Rf))
% Entradas    : Ninguna
% Salidas     : p - estructura con todos los parametros del modelo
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
    p.D     = 6.9e-10;     % [m^2/s] Coeficiente de difusion de beta-lactoglobulina
    p.C0    = 10;          % [kg/m^3] Concentracion de proteina en la alimentacion
    p.sigma = 0.95;        % [-] Coeficiente de rechazo de la membrana (0 a 1)

    % --- Parametros de la membrana ---
    p.Rm    = 1.0e12;      % [1/m] Resistencia intrinseca de la membrana limpia

    % --- Parametros de fouling (activos en Beta 3) ---
    p.Rf0   = 0;           % [1/m] Resistencia de fouling inicial
    p.kf    = 2e12;        % [m/kg] Constante cinetica de fouling
                            %        Modelo: dRf/dt = kf * C_wall * Jw
                            %        Unidades: [1/(m*s)] / ([kg/m^3]*[m/s]) = [m/kg]

    % --- Parametros de discretizacion espacial ---
    p.Nr    = 50;          % [-] Numero de nodos en la direccion radial
    p.Nz    = 200;         % [-] Numero de nodos en la direccion axial

    % --- Parametros temporales (Beta 3: simulacion mas larga por fouling) ---
    p.t_end   = 200;       % [s] Tiempo total de simulacion
                            %      Suficiente para observar fouling significativo
    p.dt      = 0.01;      % [s] Paso temporal
                            %      Mas grueso que Beta 2 (fouling es proceso lento)
    p.Nt_save = 41;        % [-] Numero de instantaneas temporales a guardar

    % --- Vectores de coordenadas ---
    p.dr    = p.R / (p.Nr - 1);    % [m] Paso radial
    p.dz    = p.L / (p.Nz - 1);    % [m] Paso axial
    p.r     = linspace(0, p.R, p.Nr)';  % [m] Vector de posiciones radiales
    p.z     = linspace(0, p.L, p.Nz)';  % [m] Vector de posiciones axiales

end
