% =========================================================================
% Universidad de Chile
% Facultad de Ciencias Fisicas y Matematicas
% Departamento de Ingenieria Quimica, Biotecnologia y Materiales
% Taller 2 - Simulacion de Procesos
% =========================================================================
% Archivo     : main.m
% Autor       : Grupo WHEY protein
% Fecha       : 01-04-2026
% Descripcion : Script principal que ejecuta la simulacion de
%               ultrafiltracion de proteinas de suero lacteo (whey protein)
%               en un modulo cilindrico.
%               Version Beta 2: modelo transitorio de concentracion
%               C(r,z,t) sin fouling, con flujo de Hagen-Poiseuille y
%               transporte de concentracion por conveccion-difusion
%               dependiente del tiempo.
% Entradas    : Ninguna (los parametros se definen en params/get_parameters.m)
% Salidas     : Graficos de velocidad, concentracion (instantaneas),
%               flujo de permeado, evolucion temporal y placeholder fouling.
% Notas       : Para ejecutar, abrir MATLAB en la carpeta del proyecto y
%               escribir >> main en la consola de comandos.
%               Asegurarse de que las subcarpetas estan en el path.
% =========================================================================

%% Limpiar entorno
clear; clc; close all;

fprintf('==============================================================\n');
fprintf('  SIMULACION DE ULTRAFILTRACION DE PROTEINAS DE SUERO\n');
fprintf('  Version Beta 2 - Modelo transitorio (sin fouling)\n');
fprintf('  Universidad de Chile - Taller 2\n');
fprintf('==============================================================\n\n');

%% Agregar subcarpetas al path de MATLAB
addpath('params');
addpath('solvers');
addpath('plots');

%% ETAPA 1: Cargar parametros del modelo
fprintf('[1/4] Cargando parametros del modelo...\n');
p = get_parameters();
fprintf('  Geometria: R = %.2f mm, L = %.1f cm\n', p.R*1e3, p.L*100);
fprintf('  Alimentacion: C0 = %.1f kg/m^3, v_avg = %.2f m/s\n', p.C0, p.v_avg);
fprintf('  Membrana: Rm = %.2e 1/m, sigma = %.2f\n', p.Rm, p.sigma);
fprintf('  Malla: Nr = %d, Nz = %d\n', p.Nr, p.Nz);
fprintf('  Tiempo: t_end = %.1f s, dt = %.4f s, instantaneas = %d\n\n', ...
        p.t_end, p.dt, p.Nt_save);

%% ETAPA 2: Calcular perfil de velocidad (estacionario)
fprintf('[2/4] Calculando perfil de velocidad (Hagen-Poiseuille)...\n');
vz = compute_velocity_profile(p);
fprintf('\n');

%% ETAPA 3: Calcular flujo de permeado transmembrana (estacionario)
fprintf('[3/4] Calculando flujo de permeado transmembrana...\n');
Jw = compute_permeate_flux(p);
fprintf('\n');

%% ETAPA 4: Resolver campo de concentracion transitorio
fprintf('[4/4] Resolviendo ecuacion de transporte transitoria C(r,z,t)...\n');
[C_all, t_save] = solve_concentration(p, vz, Jw);
fprintf('\n');

% Extraer campo de concentracion en el estado final
C_final = C_all(:,:, end);
t_final = t_save(end);

%% VISUALIZACION DE RESULTADOS
fprintf('==============================================================\n');
fprintf('  Generando graficos de resultados...\n');
fprintf('==============================================================\n');

% --- Figura 1: 4 subplots (igual que Beta 1, con C al tiempo final) ---
fig1 = figure('Name', 'Simulacion UF Beta 2 - Resultados Principales', ...
              'NumberTitle', 'off', ...
              'Position', [50, 50, 1100, 800]);

% Grafico 1 y 2: Perfil de velocidad (sin cambios)
plot_velocity_profile(p, vz, fig1);

% Grafico 3: Campo de concentracion al tiempo final
plot_concentration(p, C_final, fig1, t_final);

% Grafico 4: Placeholder de fouling (sin cambios)
plot_fouling_placeholder(p, fig1);

% --- Figura 2: Flujo de permeado y perfiles radiales (estado final) ---
plot_permeate_flux(p, C_final, Jw, fig1, t_final);

% --- Figura 3: Evolucion temporal (nueva en Beta 2) ---
plot_temporal_evolution(p, C_all, t_save);

%% Resumen final
fprintf('\n==============================================================\n');
fprintf('  Simulacion completada exitosamente.\n');
fprintf('  Se generaron 3 figuras con graficos en total.\n');
fprintf('==============================================================\n');
fprintf('\n  Figura 1: Panel principal (velocidad, concentracion final, fouling)\n');
fprintf('  Figura 2: Flujo de permeado y perfiles radiales (estado final)\n');
fprintf('  Figura 3: Evolucion temporal de concentracion en la membrana\n\n');
