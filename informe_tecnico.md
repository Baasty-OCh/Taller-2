# Informe Tecnico: Simulacion Transitoria de Ultrafiltracion de Proteinas de Suero Lacteo

## Universidad de Chile
### Facultad de Ciencias Fisicas y Matematicas
### Departamento de Ingenieria Quimica, Biotecnologia y Materiales
### Taller 2 - Simulacion de Procesos

**Autor:** Grupo WHEY protein
**Fecha:** 01 de abril de 2026
**Version:** Beta 2 (modelo transitorio de concentracion, sin fouling)

---

## 1. Introduccion

Este informe describe la version Beta 2 del modelo computacional de ultrafiltracion de proteinas de suero lacteo en un modulo cilindrico tubular. La version Beta 2 extiende el modelo estacionario de Beta 1 al caso **transitorio**: la concentracion de proteina en el dominio de alimentacion ahora depende del tiempo, es decir, `C = C(r,z,t)`.

El objetivo principal de esta actualizacion es capturar la evolucion temporal de la capa de polarizacion por concentracion desde una condicion inicial uniforme hasta el estado estacionario, manteniendo la estructura modular, el estilo de graficos y la arquitectura del codigo de Beta 1.

---

## 2. Resumen de Cambios Fisicos de Beta 1 a Beta 2

| Aspecto | Beta 1 | Beta 2 |
|---------|--------|--------|
| Campo de concentracion | `C(r,z)` estacionario | `C(r,z,t)` transitorio |
| Campo de velocidad | Estacionario (Hagen-Poiseuille) | Sin cambio |
| Flujo de permeado | Estacionario, uniforme | Sin cambio |
| Ecuacion de transporte | Parabolica (marcha en z) | Parabolica en espacio + transitoria en t |
| Condicion inicial | No requerida | `C(r,z,0) = C0` en todo el dominio |
| Fouling | No implementado | Sin cambio |
| Metodo numerico | Marcha en z, tridiagonal en r | Euler implicito en t + marcha en z + tridiagonal en r |

El cambio fundamental es la **eliminacion del supuesto de estado estacionario** para el campo de concentracion. Todos los demas aspectos del modelo se mantienen inalterados.

---

## 3. Revision de las Ecuaciones Gobernantes

### 3.1 Ecuacion de Momentum: Perfil de Velocidad de Hagen-Poiseuille

**Forma Beta 1 (sin cambio en Beta 2):**

```
(1/r) * d/dr(r * dvz/dr) = (1/mu) * dP/dz
```

**Solucion analitica:**

```
vz(r) = 2 * v_avg * [1 - (r/R)^2]
```

**Estado en Beta 2:** SIN CAMBIO. El campo de velocidad permanece estacionario. Fisicamente, esto se justifica porque:

1. El fluido alcanza el perfil de Hagen-Poiseuille en tiempos muy cortos (escala de microsegundos para el radio dado).
2. No se acopla la velocidad radial de permeacion al campo de velocidad axial.
3. Las propiedades del fluido (mu, rho) se mantienen constantes e independientes de la concentracion.

El tiempo de establecimiento del perfil de velocidad es del orden de `rho * R^2 / mu = 1020 * (0.5e-3)^2 / 1e-3 = 0.000255 s`, mucho menor que los tiempos de interes para la concentracion (del orden de segundos), por lo que la hipotesis de velocidad estacionaria es solida.

### 3.2 Ecuacion de Transporte de Masa

**Forma Beta 1 (estacionaria):**

```
vz(r) * dC/dz = D * (1/r) * d/dr(r * dC/dr)
```

**Forma Beta 2 (transitoria):**

```
dC/dt + vz(r) * dC/dz = D * (1/r) * d/dr(r * dC/dr)
```

**Estado en Beta 2:** MODIFICADA. Se agrega el termino de acumulacion temporal `dC/dt` al lado izquierdo. Este termino permite capturar:

1. La evolucion temporal de la capa de polarizacion por concentracion desde una condicion inicial uniforme.
2. El tiempo necesario para que el sistema alcance el estado estacionario.
3. La respuesta del campo de concentracion ante cambios transitorios en las condiciones de operacion (base para futuras extensiones).

**Significado fisico:** La ecuacion ahora expresa que la tasa de cambio temporal de la concentracion en un punto fijo del espacio se debe a la competencia entre el transporte convectivo axial (que arrastra proteina hacia la salida) y la difusion radial (que redistribuye la proteina desde la pared hacia el centro del tubo). Al inicio, el tubo esta lleno de alimentacion fresca, y la polarizacion se desarrolla progresivamente a medida que el flujo de permeado rechaza proteina en la membrana.

**Terminos despreciados (sin cambio respecto a Beta 1):**
- Difusion axial `D * d2C/dz2`: Peclet axial >> 1 (`Pe = v_avg*L/D = 0.5*0.30/6.9e-11 = 2.17e9`).
- Conveccion radial en el bulk: el efecto de Jw se incluye solo en la condicion de borde en r = R.

### 3.3 Ecuacion de Flujo de Permeado

**Forma Beta 1 (sin cambio en Beta 2):**

```
Jw = dP_tm / (mu * (Rm + Rf))
```

Con `Rf = 0` en ambas versiones.

**Estado en Beta 2:** SIN CAMBIO. El flujo de permeado no depende del tiempo en esta version porque:

1. No hay fouling (`Rf = 0`), por lo que la resistencia total es constante.
2. No se acopla la presion osmotica (que dependeria de la concentracion en la pared) a la ecuacion de flujo.
3. La TMP se mantiene constante y uniforme axialmente.

En futuras versiones con fouling o presion osmotica, Jw dependera de z y de t.

### 3.4 Condiciones de Borde

#### Simetria en el centro (r = 0)

**Beta 1 y Beta 2:**

```
dC/dr |_{r=0} = 0
```

**Estado en Beta 2:** SIN CAMBIO. La simetria axial se preserva en el caso transitorio. Fisicamente, no hay razon para que la concentracion tenga un gradiente en el centro del tubo, ya que no hay fuente ni sumidero puntual en el eje.

**Tratamiento numerico:** Se usa la regla de L'Hopital para la singularidad `1/r` en r = 0: `(1/r)*d/dr(r*dC/dr) -> 2*d2C/dr2`, igual que en Beta 1.

#### Balance en la membrana (r = R)

**Beta 1 y Beta 2:**

```
D * dC/dr |_{r=R} = Jw * sigma * C(R,z,t)
```

**Estado en Beta 2:** SIN CAMBIO en la forma, pero ahora `C(R,z,t)` es dependiente del tiempo. El balance de masa en la membrana es instantaneo (no tiene inercia propia), por lo que la misma condicion de borde aplica en cada instante de tiempo. La membrana rechaza una fraccion sigma de la proteina que llega con el permeado, y esta proteina rechazada se acumula, estableciendo un gradiente radial de concentracion.

**Tratamiento numerico:** Se implementa como condicion tipo Robin usando un nodo fantasma, identico a Beta 1.

#### Condicion de entrada (z = 0)

**Beta 1 y Beta 2:**

```
C(r, z=0, t) = C0    para todo r y para todo t
```

**Estado en Beta 2:** REINTERPRETADA pero no modificada. En Beta 1, esta condicion simplemente establece la concentracion de alimentacion en la entrada. En Beta 2, esta condicion se aplica en **cada paso temporal**, lo que fisicamente significa que la alimentacion fresca entra continuamente con concentracion uniforme C0. Esto es correcto para operacion continua del modulo.

#### Condicion de salida (z = L)

**Beta 1 y Beta 2:** No se impone una condicion de borde explicita en la salida. El esquema numerico de marcha en z (upwind) calcula naturalmente el perfil de concentracion en z = L a partir de la informacion aguas arriba.

**Estado en Beta 2:** SIN CAMBIO. La naturaleza hiperbolica de la conveccion axial (informacion que viaja en la direccion del flujo) hace que no se necesite condicion de borde en la salida. El esquema upwind es consistente con esta direccion de propagacion.

---

## 4. Condiciones Iniciales (Nuevas en Beta 2)

### 4.1 Concentracion inicial

```
C(r, z, t=0) = C0 = 10 kg/m^3     para todo r, z
```

**Interpretacion fisica:** Al tiempo t = 0, el tubo esta completamente lleno de alimentacion fresca a concentracion uniforme. No existe aun capa de polarizacion por concentracion. Este es el estado antes de que comience la permeacion.

**Justificacion:** Una condicion inicial uniforme es la eleccion natural porque:
- Representa el llenado inicial del modulo con alimentacion.
- Es el punto de partida mas simple y fisicamente razonable.
- Permite observar el desarrollo completo de la polarizacion desde cero.

### 4.2 Campos que NO requieren condicion inicial

| Campo | Requiere IC | Razon |
|-------|-------------|-------|
| vz(r) | No | Estacionario; se calcula una sola vez |
| Jw(z) | No | Estacionario; se calcula una sola vez |
| Rf(z,t) | No | Rf = 0 (placeholder, sin fouling) |

---

## 5. Revision de Supuestos

### 5.1 Supuestos que permanecen validos sin modificacion

| # | Supuesto | Justificacion |
|---|----------|---------------|
| 1 | Fluido Newtoniano, propiedades constantes | D, mu, rho independientes de C y t |
| 2 | Flujo completamente desarrollado | L >> longitud de entrada |
| 3 | Axisimetria (sin dependencia en theta) | Geometria y condiciones axisimetricas |
| 4 | Sin fouling (Rf = 0) | Por definicion de esta version |
| 5 | TMP constante y uniforme | Sin acoplamiento presion-concentracion |
| 6 | Difusion axial despreciada (Pe >> 1) | Pe = 2.17e9, conveccion domina |
| 7 | Sin conveccion radial en el bulk | Efecto de Jw solo en la condicion de borde |
| 8 | Membrana con rechazo parcial (sigma = 0.95) | Propiedad de la membrana, independiente del tiempo |
| 9 | Re < 2300 (flujo laminar) | Re = 510 con los parametros actuales |

### 5.2 Supuesto modificado

| # | Supuesto Beta 1 | Supuesto Beta 2 | Razon del cambio |
|---|-----------------|-----------------|------------------|
| 10 | Campo de concentracion estacionario | Campo de concentracion transitorio | Objetivo principal de Beta 2: capturar la evolucion temporal de la polarizacion |

**Reformulacion:** "El campo de velocidad y el flujo de permeado son estacionarios. El campo de concentracion es transitorio y evoluciona desde una condicion inicial uniforme C0 hasta aproximarse al estado estacionario."

### 5.3 Supuesto que ya no es valido

| # | Supuesto de Beta 1 | Estado en Beta 2 |
|---|---------------------|------------------|
| - | "No se consideran transitorios de arranque" | Eliminado. El transitorio es ahora el objeto central de la simulacion. |

### 5.4 Nuevos supuestos requeridos para Beta 2

| # | Nuevo supuesto | Justificacion |
|---|----------------|---------------|
| 11 | Condicion inicial uniforme C(r,z,0) = C0 | Tubo lleno de alimentacion fresca al inicio |
| 12 | Velocidad estacionaria durante el transitorio de concentracion | Tiempo de establecimiento del flujo (~0.26 ms) << tiempos de concentracion (~1-10 s) |
| 13 | Permeado estacionario durante el transitorio | Sin fouling ni acoplamiento con presion osmotica |

---

## 6. Metodo Numerico

### 6.1 Estrategia General

Se evaluo las siguientes opciones para resolver la ecuacion transitoria:

| Metodo | Ventajas | Desventajas | Decision |
|--------|----------|-------------|----------|
| Metodo de Lineas + ode15s | Automatico, adaptativo | Nr*Nz = 10000 ODEs, costoso | Descartado |
| Diferencias finitas totalmente implicitas | Simple, estable | Sistema grande (10000x10000) | Descartado |
| Operator splitting (ADI) | Paralelo en r y z | Mas complejo de implementar | Descartado |
| **Euler implicito + marcha en z** | **Minima modificacion de Beta 1, estable, eficiente** | **Primer orden en tiempo** | **Seleccionado** |

### 6.2 Esquema Seleccionado: Euler Implicito con Marcha en z

El metodo seleccionado es una extension directa del esquema de Beta 1. Para cada paso temporal, se realiza una marcha completa en z resolviendo un sistema tridiagonal en r por estacion axial.

**Discretizacion temporal (Euler implicito / backward Euler):**

```
[C^{n+1}(i,j) - C^n(i,j)] / dt = RHS evaluado en n+1
```

**Discretizacion espacial (identica a Beta 1):**
- Upwind de primer orden en z para la conveccion
- Diferencias centradas en r para la difusion
- Regla de L'Hopital en r = 0
- Nodo fantasma para la condicion Robin en r = R

**Ecuacion discreta completa:**

```
[C^{n+1}(i,j) - C^n(i,j)] / dt + vz(i,j) * [C^{n+1}(i,j) - C^{n+1}(i,j-1)] / dz
    = D * L_r[C^{n+1}(i,j)]
```

Reorganizando:

```
(1/dt + vz(i,j)/dz) * C^{n+1}(i,j) - D * L_r[C^{n+1}(i,j)]
    = C^n(i,j)/dt + vz(i,j)/dz * C^{n+1}(i,j-1)
```

**Comparacion directa con Beta 1:**

| Termino | Beta 1 | Beta 2 |
|---------|--------|--------|
| Coeficiente diagonal | `vz(i,j)/dz` | `1/dt + vz(i,j)/dz` |
| RHS | `vz(i,j)/dz * C(i,j-1)` | `C^n(i,j)/dt + vz(i,j)/dz * C^{n+1}(i,j-1)` |
| Operador radial L_r | Sin cambio | Sin cambio |
| Condiciones de borde | Sin cambio | Sin cambio |

La unica diferencia en el sistema tridiagonal es la adicion del termino `1/dt` en la diagonal y `C^n(i,j)/dt` en el RHS. La estructura de la matriz tridiagonal es identica.

### 6.3 Estabilidad

El esquema es **incondicionalmente estable** porque:
- Euler implicito es incondicionalmente estable para la parte temporal.
- El esquema upwind es estable para conveccion en la direccion del flujo.
- Las diferencias centradas con esquema implicito son estables para difusion.

Esto permite usar pasos temporales mayores que el limite CFL explicito, priorizando precision sobre restriccion de estabilidad.

### 6.4 Parametros de Discretizacion

| Parametro | Valor | Justificacion |
|-----------|-------|---------------|
| Nr | 50 | Sin cambio respecto a Beta 1 |
| Nz | 200 | Sin cambio respecto a Beta 1 |
| dr | 1.02e-5 m | R / (Nr-1) |
| dz | 1.51e-3 m | L / (Nz-1) |
| dt | 5.0e-4 s | Sub-CFL (CFL = v_max*dt/dz = 0.66) para buena precision temporal |
| t_end | 10.0 s | ~17 tiempos de residencia, suficiente para estado estacionario |
| Nt (pasos) | 20000 | t_end / dt |
| Nt_save | 21 | Instantaneas guardadas (cada ~0.5 s) |

**Numero CFL:** `CFL = v_max * dt / dz = 1.0 * 5e-4 / 1.508e-3 = 0.33`. Al ser menor que 1, la precision del esquema upwind convectivo es buena.

### 6.5 Escalas Temporales del Problema

| Escala | Formula | Valor | Significado |
|--------|---------|-------|-------------|
| Residencia | L / v_avg | 0.6 s | Tiempo para que el fluido recorra el tubo |
| Difusion radial (tubo completo) | R^2 / D | 3623 s | Difusion a traves de todo el radio |
| Difusion radial (capa limite) | delta^2 / D | ~0.6 s | Difusion en la capa de polarizacion |
| Establecimiento del flujo | rho*R^2 / mu | 2.6e-4 s | Tiempo para perfil de Poiseuille |

Donde `delta = sqrt(D*L/v_avg) = 6.4e-6 m` es el espesor estimado de la capa de polarizacion.

La simulacion de 10 s cubre ~17 tiempos de residencia y ~17 tiempos de difusion de la capa limite, lo cual es ampliamente suficiente para alcanzar el estado estacionario.

### 6.6 Optimizaciones Implementadas

1. **Precomputo de matrices:** Las matrices tridiagonales no cambian entre pasos temporales (vz, Jw y la malla son estacionarios). Se construyen una sola vez y se reutilizan en cada paso temporal.
2. **RHS vectorizado:** El vector del lado derecho se calcula mediante operaciones vectoriales de MATLAB (`b = C_old(:,j)/dt + conv_coeff(:,j) .* C(:,j-1)`) sin bucles sobre nodos radiales.
3. **Coeficientes convectivos precomputados:** La matriz `vz/dz` se calcula una sola vez antes del bucle temporal.

### 6.7 Verificacion del Metodo

Al alcanzar el estado estacionario (`C^{n+1} ≈ C^n`), el termino temporal se anula y la ecuacion discreta se reduce exactamente a la de Beta 1. Por lo tanto, la solucion estacionaria de Beta 2 debe coincidir con la solucion de Beta 1. Esta propiedad sirve como verificacion interna del codigo.

---

## 7. Estructura del Codigo

```
beta2/
├── main.m                              % Script principal de ejecucion
├── generate_report.m                   % Generador de PNG para informe
├── params/
│   └── get_parameters.m                % Parametros del modelo (+ temporales)
├── solvers/
│   ├── compute_velocity_profile.m      % Perfil de Hagen-Poiseuille (sin cambio)
│   ├── compute_permeate_flux.m         % Flujo de permeado Darcy (sin cambio)
│   └── solve_concentration.m           % Solucionador transitorio C(r,z,t) [MODIFICADO]
├── plots/
│   ├── plot_velocity_profile.m         % Graficos de velocidad (sin cambio)
│   ├── plot_concentration.m            % Mapa 2D de concentracion (+ etiqueta t)
│   ├── plot_permeate_flux.m            % Flujo y perfiles radiales (+ etiqueta t)
│   ├── plot_fouling_placeholder.m      % Placeholder de fouling (sin cambio)
│   └── plot_temporal_evolution.m       % Evolucion temporal [NUEVO]
└── docs/
    └── informe_tecnico.md              % Este informe
```

### 7.1 Cambios por Archivo

**`params/get_parameters.m` — MODIFICADO:**
Agrega tres parametros temporales nuevos:
- `p.t_end = 10` [s]: Tiempo total de simulacion.
- `p.dt = 0.0005` [s]: Paso temporal.
- `p.Nt_save = 21` [-]: Numero de instantaneas a guardar.

**`solvers/solve_concentration.m` — REESCRITO:**
Cambio principal del proyecto. Pasa de resolver un problema estacionario (marcha simple en z) a un problema transitorio (bucle temporal que envuelve la marcha en z). Retorna `[C_all, t_save]` en lugar de solo `C`.

Estructura interna:
1. Precomputo de matrices tridiagonales para cada estacion z.
2. Precomputo de coeficientes convectivos.
3. Bucle temporal con Nt iteraciones.
4. En cada iteracion: almacenar C_old, aplicar BC de entrada, marchar en z resolviendo el sistema tridiagonal en cada estacion.
5. Guardar instantaneas a intervalos regulares.

**`main.m` — MODIFICADO:**
- Maneja la salida transitoria `[C_all, t_save]`.
- Extrae `C_final = C_all(:,:,end)` para los graficos existentes.
- Agrega llamada a `plot_temporal_evolution` (Figura 3).
- Actualiza mensajes de consola para Beta 2.

**`plots/plot_concentration.m` — MODIFICADO (menor):**
- Acepta parametro opcional `t_label` para indicar el tiempo en el titulo del grafico.
- Sin cambios en la logica de visualizacion.

**`plots/plot_permeate_flux.m` — MODIFICADO (menor):**
- Acepta parametro opcional `t_label` para el titulo de perfiles radiales.
- Sin cambios en la logica de visualizacion.

**`plots/plot_temporal_evolution.m` — NUEVO:**
Genera una figura con dos subplots:
1. Concentracion en la pared (r = R) vs tiempo en posiciones axiales seleccionadas.
2. Concentracion en la pared vs posicion axial en instantaneas temporales seleccionadas.

**Archivos sin cambio:**
- `solvers/compute_velocity_profile.m`
- `solvers/compute_permeate_flux.m`
- `plots/plot_velocity_profile.m`
- `plots/plot_fouling_placeholder.m`

---

## 8. Revision de Graficos y Visualizacion

### 8.1 Tratamiento de Graficos Existentes

| Grafico | Tipo | Estado Beta 2 | Accion |
|---------|------|---------------|--------|
| Perfil de velocidad vz(r) | Subplot 1 | Sin cambio | Ninguna (vz es estacionario) |
| Campo de velocidad 2D vz(r,z) | Subplot 2 | Sin cambio | Ninguna |
| Campo de concentracion 2D C(r,z) | Subplot 3 | Actualizado | Muestra C al tiempo final; titulo indica t |
| Placeholder fouling | Subplot 4 | Sin cambio | Ninguna |
| Flujo de permeado Jw(z) | Figura 2, izq. | Sin cambio | Ninguna (Jw es estacionario) |
| Perfiles radiales C(r) | Figura 2, der. | Actualizado | Muestra perfiles al tiempo final; titulo indica t |

### 8.2 Graficos Nuevos en Beta 2

| Grafico | Ubicacion | Descripcion |
|---------|-----------|-------------|
| Cw vs tiempo | Figura 3, izq. | Concentracion en la membrana en posiciones z seleccionadas como funcion del tiempo. Muestra como se desarrolla la polarizacion. |
| Cw vs z (instantaneas) | Figura 3, der. | Concentracion en la membrana a lo largo del modulo en diferentes instantes. Muestra la propagacion espacial del frente de polarizacion. |

### 8.3 Interpretacion Esperada de los Nuevos Graficos

**Concentracion en la pared vs tiempo (Cw(t)):**
- En t = 0, Cw = C0 = 10 kg/m^3 en todas las posiciones axiales.
- La concentracion en la pared aumenta rapidamente en las primeras decimas de segundo a medida que la membrana comienza a rechazar proteina.
- Las posiciones axiales mas avanzadas (mayor z) desarrollan la polarizacion mas lentamente porque el fluido necesita mas tiempo para llegar ahi.
- Todas las curvas deben converger a un valor estacionario, que corresponde a la solucion de Beta 1.

**Instantaneas de Cw vs z:**
- En t = 0, Cw es uniforme a C0.
- En tiempos tempranos, la polarizacion aparece primero cerca de la entrada (z pequeno) y se propaga aguas abajo.
- En el estado estacionario, Cw(z) crece monotonamente con z (mayor acumulacion hacia la salida).

---

## 9. Parametros Utilizados

| Parametro | Simbolo | Valor | Unidad | Justificacion |
|-----------|---------|-------|--------|---------------|
| Radio del tubo | R | 0.5 | mm | Tipico para modulos UF tubulares |
| Largo del modulo | L | 30 | cm | Escala laboratorio/piloto |
| Viscosidad | mu | 1.0e-3 | Pa*s | Suero lacteo acuoso a ~25 C |
| Densidad | rho | 1020 | kg/m^3 | Suero lacteo |
| Velocidad promedio | v_avg | 0.5 | m/s | Velocidad tipica de alimentacion |
| Presion transmembrana | dP_tm | 1.0 | bar | Rango tipico para UF de suero |
| Difusividad | D | 6.9e-11 | m^2/s | Beta-lactoglobulina en agua a 25 C |
| Concentracion entrada | C0 | 10 | kg/m^3 | ~1% p/v, suero lacteo tipico |
| Rechazo de membrana | sigma | 0.95 | - | Membrana UF 10-30 kDa MWCO |
| Resistencia de membrana | Rm | 1.0e12 | 1/m | Membrana UF limpia tipica |
| **Tiempo de simulacion** | **t_end** | **10** | **s** | **~17 tau, suficiente para estado estacionario** |
| **Paso temporal** | **dt** | **5.0e-4** | **s** | **CFL = 0.33, buena precision temporal** |
| **Instantaneas guardadas** | **Nt_save** | **21** | **-** | **Incluye t=0 y t=t_end** |

Los parametros en **negrita** son nuevos en Beta 2.

---

## 10. Supuestos y Simplificaciones (Lista Consolidada Beta 2)

1. **Velocidad estacionaria:** El perfil de Hagen-Poiseuille se establece instantaneamente respecto a las escalas temporales de la concentracion.
2. **Fluido Newtoniano, propiedades constantes:** D, mu, rho no dependen de C ni de t.
3. **Flujo completamente desarrollado:** Sin efectos de entrada hidrodinamicos.
4. **Sin fouling (Rf = 0):** La resistencia de la membrana es constante.
5. **TMP constante y uniforme:** Sin variacion axial de presion transmembrana.
6. **Difusion axial despreciada:** Pe = 2.17e9 >> 1.
7. **Sin conveccion radial en el bulk:** Efecto del permeado solo en la condicion de borde.
8. **Axisimetria:** Sin dependencia en theta.
9. **Membrana con rechazo parcial:** sigma = 0.95.
10. **Re < 2300 (flujo laminar):** Re = 510 con los parametros actuales.
11. **Condicion inicial uniforme:** C(r,z,0) = C0 (tubo lleno de alimentacion fresca). **(Nuevo)**
12. **Flujo de permeado estacionario durante el transitorio:** No se acopla Jw con C(t). **(Nuevo)**

---

## 11. Validacion y Verificacion

### 11.1 Consistencia con Beta 1

La verificacion principal es que la solucion de Beta 2 al tiempo final (t_end = 10 s) debe coincidir con la solucion estacionaria de Beta 1. Esto se cumple por construccion del esquema numerico: cuando `C^{n+1} = C^n`, la ecuacion discreta se reduce exactamente a la de Beta 1.

### 11.2 Conservacion de masa

Se puede verificar que la masa total de proteina en el dominio mas la masa que ha salido por el permeado y por la salida sea consistente con la masa que entra por la alimentacion.

### 11.3 No-negatividad

Se impone que la concentracion no sea negativa (`C_new(C_new < 0) = 0`). En condiciones normales de operacion, la concentracion debe ser siempre positiva, y este recorte es solo una proteccion numerica.

---

## 12. Hoja de Ruta de Implementacion

La implementacion de Beta 2 se realizo siguiendo estos pasos:

| Paso | Descripcion | Archivos afectados |
|------|-------------|--------------------|
| 1 | Crear estructura de carpetas beta2/ | Directorios |
| 2 | Agregar parametros temporales | get_parameters.m |
| 3 | Reescribir solucionador de concentracion | solve_concentration.m |
| 4 | Actualizar script principal | main.m |
| 5 | Actualizar graficos existentes (etiquetas t) | plot_concentration.m, plot_permeate_flux.m |
| 6 | Crear grafico de evolucion temporal | plot_temporal_evolution.m |
| 7 | Copiar archivos sin cambio | compute_velocity_profile.m, compute_permeate_flux.m, plot_velocity_profile.m, plot_fouling_placeholder.m |
| 8 | Actualizar generador de informe | generate_report.m |
| 9 | Escribir documentacion tecnica | informe_tecnico.md |

---

## 13. Instrucciones de Ejecucion

1. Abrir MATLAB.
2. Navegar a la carpeta `beta2/`.
3. Ejecutar en la consola:
   ```matlab
   >> main
   ```
4. El script ejecutara la simulacion transitoria y generara 3 figuras.
5. Para exportar graficos como PNG:
   ```matlab
   >> generate_report
   ```

**Tiempo estimado de ejecucion:** Con los parametros por defecto (20,000 pasos temporales, malla 50x200), la simulacion tarda del orden de decenas de segundos en un computador moderno.

**Requisitos:** MATLAB R2016b o superior. Sin toolboxes adicionales.

---

## 14. Extensiones Futuras

Las extensiones planificadas para versiones posteriores incluyen:

1. **Modelo de fouling (Beta 3):** `dRf/dt = kf * C_wall * Jw`, ahora factible gracias al transitorio.
2. **Presion osmotica acoplada:** `Jw = (dP_tm - delta_pi(C_wall)) / (mu * (Rm + Rf))`.
3. **Propiedades dependientes de concentracion:** `D(C)`, `mu(C)`.
4. **Acoplamiento de velocidad radial de permeacion.**
5. **Esquemas de mayor orden temporal** (Crank-Nicolson, BDF2) para mayor precision.
6. **Malla adaptativa en r** para mejor resolucion de la capa de polarizacion.

---

*Fin del informe tecnico.*
