% =========================================================================
% Universidad de Chile
% Facultad de Ciencias Fisicas y Matematicas
% Departamento de Ingenieria Quimica, Biotecnologia y Materiales
% Taller 2 - Simulacion de Procesos
% =========================================================================
% Archivo     : main.m
% Autor       : Grupo WHEY protein
% Fecha       : 07-04-2026
% Descripcion : Script principal que ejecuta la simulacion de
%               ultrafiltracion de proteinas de suero lacteo.
%               Version Beta 3: modelo transitorio con fouling acoplado.
%               Modelo de fouling: dRf/dt = kf * C_wall * Jw
%               Flujo acoplado: Jw(z,t) = dP_tm / (mu * (Rm + Rf(z,t)))
% Entradas    : Ninguna (parametros en params/get_parameters.m)
% Salidas     : Graficos de velocidad, concentracion, flujo de permeado,
%               evolucion temporal, fouling y animaciones.
% Notas       : Para ejecutar: >> main
% =========================================================================

%% Limpiar entorno
clear; clc; close all;

fprintf('==============================================================\n');
fprintf('  SIMULACION DE ULTRAFILTRACION DE PROTEINAS DE SUERO\n');
fprintf('  Version Beta 3 - Modelo transitorio con fouling\n');
fprintf('  Modelo: dRf/dt = kf * C_wall * Jw\n');
fprintf('  Universidad de Chile - Taller 2\n');
fprintf('==============================================================\n\n');

%% Agregar subcarpetas al path de MATLAB
addpath('params');
addpath('solvers');
addpath('plots');

%% ETAPA 1: Cargar parametros del modelo
fprintf('[1/3] Cargando parametros del modelo...\n');
p = get_parameters();
fprintf('  Geometria: R = %.2f mm, L = %.1f cm\n', p.R*1e3, p.L*100);
fprintf('  Alimentacion: C0 = %.1f kg/m^3, v_avg = %.2f m/s\n', p.C0, p.v_avg);
fprintf('  Membrana: Rm = %.2e 1/m, sigma = %.2f\n', p.Rm, p.sigma);
fprintf('  Fouling: kf = %.2e m/kg\n', p.kf);
fprintf('  Malla: Nr = %d, Nz = %d\n', p.Nr, p.Nz);
fprintf('  Tiempo: t_end = %.1f s, dt = %.4f s, instantaneas = %d\n\n', ...
        p.t_end, p.dt, p.Nt_save);

%% ETAPA 2: Calcular perfil de velocidad (estacionario)
fprintf('[2/3] Calculando perfil de velocidad (Hagen-Poiseuille)...\n');
vz = compute_velocity_profile(p);
fprintf('\n');

%% ETAPA 3: Resolver concentracion + fouling acoplado
fprintf('[3/3] Resolviendo ecuacion de transporte con fouling acoplado...\n');
[C_all, Rf_all, Jw_all, t_save] = solve_concentration_fouling(p, vz);
fprintf('\n');

% Extraer estado final
C_final  = C_all(:,:, end);
Jw_final = Jw_all(:, end);
t_final  = t_save(end);

%% VISUALIZACION DE RESULTADOS
fprintf('==============================================================\n');
fprintf('  Generando graficos de resultados...\n');
fprintf('==============================================================\n');

% --- Figura 1: Panel principal (velocidad + concentracion final) ---
fig1 = figure('Name', 'Simulacion UF Beta 3 - Resultados Principales', ...
              'NumberTitle', 'off', ...
              'Position', [50, 50, 1100, 800]);

plot_velocity_profile(p, vz, fig1);
plot_concentration(p, C_final, fig1, t_final);

% Subplot 4: Rf final vs z (reemplaza placeholder)
figure(fig1);
subplot(2, 2, 4);
z_cm = p.z * 100;
Rf_final = Rf_all(:, end);
plot(z_cm, Rf_final, 'r-', 'LineWidth', 2);
hold on;
yline(p.Rm, 'k--', 'LineWidth', 1, 'Label', sprintf('R_m = %.0e', p.Rm));
hold off;
xlabel('Posicion axial z [cm]', 'FontSize', 11);
ylabel('R_f [1/m]', 'FontSize', 11);
title(sprintf('Resistencia de Fouling (t = %.1f s)', t_final), 'FontSize', 12);
grid on;

% --- Figura 2: Flujo de permeado y perfiles radiales ---
plot_permeate_flux(p, C_final, Jw_final, fig1, t_final);

% --- Figura 3: Evolucion temporal de concentracion ---
plot_temporal_evolution(p, C_all, t_save);

% --- Figura 4: Analisis de fouling (exclusivo Beta 3) ---
plot_fouling(p, Rf_all, Jw_all, t_save);

% --- Figuras 5-6: Animaciones tipo video ---
fprintf('  Generando animaciones (puede tomar unos segundos)...\n');
plot_animation(p, C_all, Rf_all, Jw_all, t_save, false);

%% Resumen final
fprintf('\n==============================================================\n');
fprintf('  Simulacion completada exitosamente.\n');
fprintf('  Se generaron 6 figuras con graficos.\n');
fprintf('==============================================================\n');
fprintf('\n  Figura 1: Panel principal (velocidad, concentracion, fouling)\n');
fprintf('  Figura 2: Flujo de permeado y perfiles radiales (estado final)\n');
fprintf('  Figura 3: Evolucion temporal de concentracion en la membrana\n');
fprintf('  Figura 4: Analisis de fouling (Rf, Jw declive, distribucion)\n');
fprintf('  Figura 5: Animacion de concentracion C(r,z,t)\n');
fprintf('  Figura 6: Animacion de fouling Rf(z,t) y Jw(z,t)\n\n');
fprintf('  Para exportar graficos y animaciones GIF:\n');
fprintf('  >> generate_report\n\n');
