# Informe Tecnico: Simulacion Transitoria de Ultrafiltracion con Fouling

## Universidad de Chile
### Facultad de Ciencias Fisicas y Matematicas
### Departamento de Ingenieria Quimica, Biotecnologia y Materiales
### Taller 2 - Simulacion de Procesos

**Autor:** Grupo WHEY protein
**Fecha:** 07 de abril de 2026
**Version:** Beta 3 (modelo transitorio con fouling acoplado)

---

## 1. Introduccion

Este informe describe la version Beta 3 del modelo computacional de ultrafiltracion de proteinas de suero lacteo. Beta 3 extiende Beta 2 al incorporar un **modelo de fouling acoplado** que describe la acumulacion progresiva de resistencia en la membrana.

El objetivo principal es capturar la interaccion entre la polarizacion por concentracion y el ensuciamiento (fouling) de la membrana, y su efecto sobre el flujo de permeado.

---

## 2. Resumen de Cambios Fisicos de Beta 2 a Beta 3

| Aspecto | Beta 2 | Beta 3 |
|---------|--------|--------|
| Fouling | Rf = 0 (placeholder) | dRf/dt = kf * C_wall * Jw |
| Flujo de permeado | Jw constante | Jw(z,t) = dP_tm / (mu * (Rm + Rf(z,t))) |
| Acoplamiento | C desacoplado de Jw | C <-> Jw <-> Rf acoplados |
| Campo de concentracion | C(r,z,t) transitorio | Sin cambio en la ecuacion |
| Campo de velocidad | Estacionario | Sin cambio |
| Metodo numerico | Euler implicito + marcha z | Sin cambio + actualizacion de Jw por paso |

El cambio fundamental es la **activacion del modelo de fouling** y el **acoplamiento bidireccional** entre concentracion, flujo de permeado y resistencia de fouling.

---

## 3. Ecuaciones Gobernantes

### 3.1 Ecuacion de Transporte de Masa (sin cambio)

```
dC/dt + vz(r) * dC/dz = D * (1/r) * d/dr(r * dC/dr)
```

### 3.2 Ecuacion de Flujo de Permeado (MODIFICADA)

**Beta 2:**
```
Jw = dP_tm / (mu * Rm)     (constante)
```

**Beta 3:**
```
Jw(z,t) = dP_tm / (mu * (Rm + Rf(z,t)))
```

Ahora Jw depende de la posicion axial z (porque Rf varia con z) y del tiempo t (porque Rf crece). A medida que el fouling se acumula, la resistencia total aumenta y el flujo de permeado disminuye.

### 3.3 Ecuacion de Fouling (NUEVA)

```
dRf/dt = kf * C_wall(z,t) * Jw(z,t)
```

Donde:
- `Rf(z,t)` es la resistencia de fouling [1/m]
- `kf` es la constante cinetica de fouling [m/kg]
- `C_wall(z,t) = C(r=R, z, t)` es la concentracion en la pared de la membrana
- `Jw(z,t)` es el flujo de permeado local

**Interpretacion fisica:** La tasa de ensuciamiento es proporcional a:
1. La concentracion de proteina en la superficie de la membrana (mas proteina disponible -> mas deposito).
2. El flujo de permeado (mayor flujo -> mayor arrastre convectivo de proteina hacia la membrana).

**Condicion inicial:**
```
Rf(z, t=0) = 0     para todo z
```

### 3.4 Acoplamiento entre Ecuaciones

El sistema presenta un acoplamiento ciclico:

```
C_wall(z,t) --[BC membrana]--> gradiente radial de C
    |
    v
dRf/dt = kf * C_wall * Jw  ---> Rf crece
    |
    v
Jw = dP_tm / (mu*(Rm+Rf))  ---> Jw disminuye
    |
    v
BC membrana: D*dC/dr = Jw*sigma*C  ---> menor arrastre
    |
    v
C_wall cambia (efecto autorregulador)
```

Este acoplamiento produce un comportamiento **autorregulador**: a medida que Rf crece, Jw disminuye, lo que reduce tanto la tasa de fouling como la polarizacion por concentracion.

### 3.5 Condiciones de Borde (actualizadas)

Las condiciones de borde son las mismas que en Beta 2, pero la condicion en la membrana ahora usa Jw(z,t) variable:

```
r = 0:  dC/dr = 0                          (simetria)
r = R:  D * dC/dr = Jw(z,t) * sigma * C    (balance en membrana)
z = 0:  C = C0                              (entrada)
```

---

## 4. Metodo Numerico

### 4.1 Estrategia de Acoplamiento

El acoplamiento se resuelve mediante un esquema **secuencial explicito** dentro de cada paso temporal:

1. Calcular Jw(z) usando Rf(z) del paso anterior.
2. Resolver C(r,z) con el metodo de Beta 2 (Euler implicito + marcha en z), usando Jw(z) actualizado.
3. Extraer C_wall(z) = C(Nr, z).
4. Actualizar Rf(z) con Euler explicito: Rf_new = Rf + dt * kf * C_wall * Jw.

Este esquema es de primer orden en tiempo y es estable para los pasos temporales utilizados porque:
- El fouling es un proceso lento comparado con la difusion radial.
- El acoplamiento Jw-Rf es autorregulador (no hay retroalimentacion positiva descontrolada).

### 4.2 Modificaciones al Sistema Tridiagonal

Las matrices tridiagonales ahora dependen de Jw(z,t) a traves del coeficiente ghost en la fila de pared:

```
ghost_coeff = 2 * dr * Jw(j) * sigma / D
```

**Optimizacion:** Se precomputan las matrices base (sin el termino ghost) una sola vez. En cada paso temporal, solo se actualiza la entrada A(Nr, Nr) sumando `a_plus_wall * ghost_coeff` con el Jw actual.

### 4.3 Parametros de Discretizacion

| Parametro | Valor | Justificacion |
|-----------|-------|---------------|
| Nr | 50 | Sin cambio |
| Nz | 200 | Sin cambio |
| dt | 0.01 s | Mayor que Beta 2 (fouling es proceso lento) |
| t_end | 200 s | Suficiente para fouling significativo |
| Nt | 20000 | t_end / dt |
| Nt_save | 41 | Instantaneas para analisis y animacion |
| kf | 2e12 m/kg | Constante de fouling |

---

## 5. Estructura del Codigo

```
beta3/
├── main.m                                  % Script principal
├── generate_report.m                       % Exporta PNG y GIF
├── params/
│   └── get_parameters.m                    % Parametros (+ kf activo)
├── solvers/
│   ├── compute_velocity_profile.m          % Hagen-Poiseuille (sin cambio)
│   └── solve_concentration_fouling.m       % Solver acoplado C+Rf [NUEVO]
├── plots/
│   ├── plot_velocity_profile.m             % (sin cambio)
│   ├── plot_concentration.m                % (sin cambio)
│   ├── plot_permeate_flux.m                % Actualizado para Jw variable
│   ├── plot_temporal_evolution.m           % (sin cambio)
│   ├── plot_fouling.m                      % Analisis de fouling [NUEVO]
│   └── plot_animation.m                    % Animaciones GIF [NUEVO]
└── docs/
    └── informe_tecnico.md                  % Este informe
```

### 5.1 Cambios por Archivo

**`params/get_parameters.m` — MODIFICADO:**
- `p.kf = 2e12` (era 0 en Beta 2).
- `p.t_end = 200` s (era 10 s en Beta 2, mas tiempo para fouling).
- `p.dt = 0.01` s (era 0.005 s).
- `p.Nt_save = 41`.

**`solvers/solve_concentration_fouling.m` — NUEVO (reemplaza solve_concentration.m):**
- Integra la cinetica de fouling dentro del bucle temporal.
- Calcula Jw(z,t) a partir de Rf(z,t) en cada paso.
- Actualiza las matrices tridiagonales (solo fila de pared) por paso.
- Retorna C_all, Rf_all, Jw_all, t_save.

**`plots/plot_fouling.m` — NUEVO:**
Panel de 4 subplots exclusivo para analisis de fouling:
1. Rf(z) en instantaneas temporales.
2. Rf vs tiempo en posiciones axiales seleccionadas.
3. Jw(z) en instantaneas (muestra caida por fouling).
4. Jw promedio vs tiempo (curva de declive con banda min-max).

**`plots/plot_animation.m` — NUEVO:**
Genera animaciones cuadro a cuadro (tipo video):
1. Animacion de concentracion: mapa 2D C(r,z) + Cw(z) evolucionando.
2. Animacion de fouling: Rf(z) creciendo + Jw(z) decayendo.
Opcionalmente exporta como GIF animado.

**Archivos sin cambio funcional:**
- `compute_velocity_profile.m`
- `plot_velocity_profile.m`
- `plot_concentration.m`
- `plot_temporal_evolution.m`

**Archivo eliminado:**
- `compute_permeate_flux.m` (Jw ahora se calcula dentro del solver).
- `plot_fouling_placeholder.m` (reemplazado por plot_fouling.m).

---

## 6. Graficos y Visualizacion

### 6.1 Graficos Estaticos

| # | Grafico | Tipo | Estado Beta 3 |
|---|---------|------|---------------|
| 1 | Perfil de velocidad vz(r) | Existente | Sin cambio |
| 2 | Campo de velocidad 2D | Existente | Sin cambio |
| 3 | Campo de concentracion 2D | Existente | C al tiempo final |
| 4 | Rf final vs z | Existente | Reemplaza placeholder |
| 5 | Flujo de permeado Jw(z) | Existente | Ahora no uniforme |
| 6 | Perfiles radiales C(r) | Existente | Estado final |
| 7 | Cw vs tiempo | Beta 2 | Sin cambio |
| 8 | Instantaneas Cw vs z | Beta 2 | Sin cambio |
| 9 | Rf vs z (instantaneas) | **Nuevo** | Crecimiento espacial del fouling |
| 10 | Rf vs tiempo | **Nuevo** | Cinetica de fouling por posicion |
| 11 | Jw vs z (instantaneas) | **Nuevo** | Declive espacial del permeado |
| 12 | Jw promedio vs tiempo | **Nuevo** | Curva de declive global |
| 13 | Panel de fouling 2x2 | **Nuevo** | Vista integrada de fouling |

### 6.2 Animaciones (tipo video)

| Animacion | Descripcion | Formato |
|-----------|-------------|---------|
| animacion_concentracion.gif | Mapa 2D de C(r,z) + Cw(z) evolucionando frame a frame | GIF |
| animacion_fouling.gif | Rf(z) creciendo + Jw(z) decayendo frame a frame | GIF |

Las animaciones permiten visualizar la evolucion temporal de manera continua, mostrando:
- Como se desarrolla y modifica la capa de polarizacion con el fouling.
- Como la resistencia de fouling crece de forma no uniforme (mayor cerca de la salida).
- Como el flujo de permeado decae progresivamente.

### 6.3 Interpretacion Esperada

**Fouling no uniforme en z:**
- Las posiciones axiales mas avanzadas (mayor z) desarrollan mayor fouling porque:
  1. La concentracion en la pared es mayor (mas proteina acumulada aguas abajo).
  2. El flujo de permeado inicial es el mismo, pero C_wall es mayor.
- Esto produce un perfil Rf(z) creciente, y un perfil Jw(z) decreciente.

**Efecto autorregulador:**
- A medida que Rf crece, Jw disminuye.
- Menor Jw reduce tanto la tasa de fouling como la polarizacion.
- El sistema tiende a un pseudo-equilibrio donde dRf/dt -> 0.

**Curva de declive de Jw:**
- Caida rapida inicial (membrana limpia, alto Jw, alto fouling).
- Desaceleracion progresiva (Jw menor -> menos fouling -> menor caida).
- Perfil tipico de fouling en membranas de UF.

---

## 7. Parametros Utilizados

| Parametro | Simbolo | Valor | Unidad | Cambio vs Beta 2 |
|-----------|---------|-------|--------|-------------------|
| Radio del tubo | R | 0.5 | mm | Sin cambio |
| Largo del modulo | L | 10 | m | Sin cambio |
| Viscosidad | mu | 1.0e-3 | Pa*s | Sin cambio |
| Densidad | rho | 1020 | kg/m^3 | Sin cambio |
| Velocidad promedio | v_avg | 0.1 | m/s | Sin cambio |
| TMP | dP_tm | 1.0e5 | Pa | Sin cambio |
| Difusividad | D | 6.9e-10 | m^2/s | Sin cambio |
| Concentracion entrada | C0 | 10 | kg/m^3 | Sin cambio |
| Rechazo membrana | sigma | 0.95 | - | Sin cambio |
| Resistencia membrana | Rm | 1.0e12 | 1/m | Sin cambio |
| **Constante de fouling** | **kf** | **2e12** | **m/kg** | **Activado (era 0)** |
| **Tiempo simulacion** | **t_end** | **200** | **s** | **Aumentado (era 10)** |
| **Paso temporal** | **dt** | **0.01** | **s** | **Aumentado (era 0.005)** |
| **Instantaneas** | **Nt_save** | **41** | **-** | **Aumentado (era 21)** |

---

## 8. Supuestos y Simplificaciones (Lista Consolidada Beta 3)

1. **Velocidad estacionaria:** Sin cambio.
2. **Fluido Newtoniano, propiedades constantes:** Sin cambio.
3. **Flujo completamente desarrollado:** Sin cambio.
4. **TMP constante y uniforme:** Sin cambio.
5. **Difusion axial despreciada:** Sin cambio.
6. **Sin conveccion radial en el bulk:** Sin cambio.
7. **Axisimetria:** Sin cambio.
8. **Membrana con rechazo parcial (sigma = 0.95):** Sin cambio.
9. **Re < 2300 (flujo laminar):** Sin cambio.
10. **Condicion inicial uniforme C(r,z,0) = C0:** Sin cambio.
11. **Modelo de fouling lineal:** dRf/dt = kf * C_wall * Jw. **(Nuevo)**
12. **Fouling irreversible:** Rf solo crece, no hay limpieza. **(Nuevo)**
13. **Sin presion osmotica:** No se acopla delta_pi(C_wall). **(Nuevo, sin cambio)**
14. **Acoplamiento secuencial explicito:** Jw y Rf se actualizan al final de cada paso temporal. **(Nuevo)**

---

## 9. Instrucciones de Ejecucion

1. Abrir MATLAB.
2. Navegar a la carpeta `beta3/`.
3. Ejecutar:
   ```matlab
   >> main
   ```
4. El script ejecutara la simulacion y generara 6 figuras (incluyendo animaciones).
5. Para exportar graficos PNG y animaciones GIF:
   ```matlab
   >> generate_report
   ```

**Tiempo estimado:** Con los parametros por defecto (20,000 pasos, malla 50x200), la simulacion tarda del orden de minutos en un computador moderno (las matrices se recalculan parcialmente en cada paso por el acoplamiento con fouling).

**Requisitos:** MATLAB R2016b o superior. Sin toolboxes adicionales.

---

## 10. Extensiones Futuras

1. **Presion osmotica acoplada (Beta 4):** Jw = (dP_tm - delta_pi(C_wall)) / (mu * (Rm + Rf)).
2. **Propiedades dependientes de concentracion:** D(C), mu(C).
3. **Modelos de fouling avanzados:** fouling reversible, gel layer, fouling por torta.
4. **Acoplamiento de velocidad radial de permeacion.**
5. **Esquemas de mayor orden temporal** (Crank-Nicolson, BDF2).
6. **Malla adaptativa en r.**

---

*Fin del informe tecnico.*
