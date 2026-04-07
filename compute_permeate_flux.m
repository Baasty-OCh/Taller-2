% =========================================================================
% Universidad de Chile
% Facultad de Ciencias Fisicas y Matematicas
% Departamento de Ingenieria Quimica, Biotecnologia y Materiales
% Taller 2 - Simulacion de Procesos
% =========================================================================
% Archivo     : compute_permeate_flux.m
% Autor       : Grupo WHEY protein
% Fecha       : 01-04-2026
% Descripcion : Calcula el flujo de permeado transmembrana (Jw) a lo largo
%               del modulo de ultrafiltracion usando el modelo de
%               resistencias en serie (sin fouling en esta version).
% Entradas    : p - estructura de parametros
% Salidas     : Jw - vector (Nz x 1) con el flujo de permeado [m/s]
%                     (flujo volumetrico por unidad de area de membrana)
% Notas       : Modelo de resistencias en serie:
%
%                 Jw = dP_tm / (mu * (Rm + Rf))
%
%               Donde:
%                 dP_tm = presion transmembrana [Pa]
%                 mu    = viscosidad del permeado [Pa*s]
%                 Rm    = resistencia intrinseca de la membrana [1/m]
%                 Rf    = resistencia por fouling [1/m] (= 0 en esta version)
%
%               En esta version, Rf = 0 y dP_tm se asume constante
%               a lo largo del modulo, por lo que Jw es uniforme.
%               NOTA BETA 2: Jw permanece estacionario. No depende del
%               tiempo porque no hay fouling ni acoplamiento con presion
%               osmotica en esta version.
% =========================================================================

function Jw = compute_permeate_flux(p)

    % --- Resistencia total (sin fouling) ---
    R_total = p.Rm + p.Rf0;    % [1/m] Solo resistencia de membrana limpia

    % --- Flujo de permeado (ley de Darcy para membranas) ---
    Jw_value = p.dP_tm / (p.mu * R_total);     % [m/s]

    % --- Vector uniforme a lo largo del modulo ---
    Jw = Jw_value * ones(p.Nz, 1);

    fprintf('  Flujo de permeado (Jw):  %.4e m/s = %.2f L/(m^2*h)\n', ...
            Jw_value, Jw_value * 3.6e6);
    fprintf('  Resistencia de membrana: Rm = %.2e 1/m\n', p.Rm);
    fprintf('  Resistencia de fouling:  Rf = %.2e 1/m (sin fouling)\n', p.Rf0);

end
