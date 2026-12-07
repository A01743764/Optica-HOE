# Optica-HOE

Prototipo numérico de un elemento óptico holográfico reflectivo para reconstruir un logo a 2 m del observador, con geometría CAD del parabrisas, compensación de fase, propagación óptica multicapa y modelo volumétrico de difracción.

Proyecto desarrollado para el reto F2005B — Análisis de Fenómenos Ópticos del Tecnológico de Monterrey, en colaboración con Vitro.

## V2 — Modelo final integrado

Abrir la carpeta `V2/` del repositorio en MATLAB. Conservar juntos los scripts de diseño holográfico, validación numérica, extracción y validación STEP, aberraciones, multicapa, modelo volumétrico, propagación integrada e integración final.

Colocar copias locales autorizadas del STL original en milímetros como `parabrisas.stl`, del PNG original claro sobre fondo negro como `logo.png` y del STEP original del parabrisas para la extracción geométrica en FreeCAD.

El repositorio conserva las revisiones anteriores como historial de desarrollo. Los archivos de entrada propietarios y los resultados que incorporan información confidencial deben mantenerse locales o distribuirse mediante un canal privado autorizado.

La simulación conserva 532 nm, 30° de incidencia, HOE de 20 × 20 mm, pupila de 5 mm, logo de 50 mm, malla de 2048 × 2048, semilla 7 y 40 iteraciones convencionales más 40 con pupila en el diseño plano de referencia. El ojo queda a 600 mm de la superficie de referencia del parabrisas y el plano virtual a 1400 mm detrás de esta, a 2000 mm del ojo.

El modelo volumétrico nominal utiliza una capa activa de 16 µm, modulación del índice de refracción de 0.026 y contracción residual de 0 %.

### Ejecución del modelo final

La versión V2 separa el cálculo óptico en módulos independientes para conservar los resultados intermedios, verificar la consistencia de las entradas y evitar repetir simulaciones costosas al regenerar las figuras finales.

#### 1. Diseño holográfico plano de referencia

Desde la carpeta `V2/`, ejecutar en MATLAB:

```matlab
HOE_Final_CentroOriginal('parabrisas.stl','logo.png');
```

El código conserva la posición y cara de referencia del CAD original, invierte la normal según la orientación nominal hacia el habitáculo y genera el diseño escalar optimizado con pupila.

Los resultados se guardan en `resultados_Final_CentroOriginal/`.

El archivo `datos_HOE.mat` contiene el patrón de fase, los campos ópticos, las intensidades reconstruidas, las métricas de similitud y captura, y el barrido axial de referencia.

```matlab
matFile = fullfile(pwd, ...
    'resultados_Final_CentroOriginal','datos_HOE.mat');
```

Los archivos `HOE_Final.m` y `HOE_Final_Geometria.m` se conservan como variantes anteriores del diseño de referencia. No es necesario ejecutar las tres variantes.

#### 2. Validación numérica y convergencia

```matlab
HOE_Validacion_Fresnel(2048);

HOE_Convergencia('logo.png','completo');
```

La validación de Fresnel comprueba de manera independiente el operador de propagación utilizado en el diseño escalar.

El estudio de convergencia evalúa la influencia del tamaño de malla, el número de iteraciones y la semilla aleatoria sobre la similitud de amplitud y la captura de potencia.

También se pueden ejecutar los estudios por separado:

```matlab
HOE_Convergencia('logo.png','rapido');
HOE_Convergencia('logo.png','malla');
HOE_Convergencia('logo.png','semillas');
```

Los resultados del estudio completo se guardan en `resultados_Convergencia_completo/`. Conservar los archivos `comparacion_mallas.csv`, `comparacion_iteraciones.csv` y `comparacion_semillas.csv` para generar la figura de convergencia del integrador final.

Estos estudios corresponden al diseño plano de referencia y no sustituyen la prueba de convergencia de la propagación integrada.

#### 3. Extracción de la geometría STEP

Abrir el archivo STEP original del parabrisas en FreeCAD. Ejecutar `HOE_Extraccion_STEP.py` desde la consola de Python de FreeCAD:

```python
path = r'ruta/Optica-HOE/V2/HOE_Extraccion_STEP.py'
exec(compile(open(path, 'rb').read(), path, 'exec'))
```

El script extrae la geometría nominal directamente del CAD, sin depender exclusivamente de un ajuste cuadrático de los vértices del STL. Conserva el documento original y exporta los datos geométricos necesarios para la validación en MATLAB.

Las longitudes del CAD en FreeCAD se manejan en milímetros. Los archivos exportados indican sus unidades.

El script permite proporcionar referencias locales mediante las variables opcionales `HOE_CENTRO_MM`, `HOE_STL_PATH` y `HOE_N`. Utilizar las referencias correspondientes al CAD autorizado y a la ubicación nominal del HOE.

Conservar la carpeta `resultados_Extraccion_STEP_AAAAMMDD_HHMMSS/` dentro de `V2/` o indicar su ruta explícitamente.

#### 4. Validación de la geometría STEP

```matlab
G = HOE_Validacion_STEP( ...
    'ruta/carpeta_extraccion_STEP', ...
    'parabrisas.stl',2048);
```

Si la carpeta de extracción más reciente se encuentra junto al código, también se puede ejecutar:

```matlab
G = HOE_Validacion_STEP;
```

El STL es opcional para las visualizaciones de este módulo. La validación geométrica y la pantalla de fase se calculan a partir de los datos STEP.

El código guarda los resultados en `validacion_STEP_AAAAMMDD_HHMMSS/`, incluyendo `geometria_STEP_validada.mat`, las métricas de interpolación y las aberraciones geométricas.

Seleccionar el archivo `geometria_STEP_validada.mat` correspondiente a la ejecución nominal:

```matlab
stepFile = fullfile(pwd, ...
    'validacion_STEP_AAAAMMDD_HHMMSS', ...
    'geometria_STEP_validada.mat');
```

Sustituir `AAAAMMDD_HHMMSS` por la fecha y hora de la ejecución correspondiente.

#### 5. Análisis de aberraciones

```matlab
HOE_Aberraciones_V2(stepFile,matFile,'completo');
```

El análisis evalúa la sensibilidad del diseño escalar a perturbaciones de fase y altura superficial utilizando la geometría STEP nominal validada.

El integrador final requiere el barrido completo de 103 casos. La modalidad rápida no sustituye esta etapa.

Los resultados se guardan en `resultados_Aberraciones_V2_AAAAMMDD_HHMMSS/`, incluyendo `aberraciones.mat` y `fase_compensada_STEP.mat`.

```matlab
abDir = fullfile(pwd, ...
    'resultados_Aberraciones_V2_AAAAMMDD_HHMMSS');
```

Este estudio caracteriza la sensibilidad del modelo escalar. No constituye una validación de tolerancias industriales del HOE integrado ni del proceso de fabricación.

#### 6. Modelo multicapa

```matlab
M = HOE_Multicapa(stepFile,abDir);
```

El código calcula un presupuesto energético de primer paso considerando las interfaces del laminado, los coeficientes de Fresnel y las polarizaciones s y p.

El escenario nominal considera índices de refracción de 1.5261 para el vidrio, 1.48 para el PVB, 1.485 para el TAC y 1.505 para el fotopolímero activo.

Se considera una capa de TAC de 60 µm y una capa activa de 16 µm. La absorción nominal es cero.

Los resultados se guardan en `resultados_Multicapa_AAAAMMDD_HHMMSS/`, incluyendo `multicapa.mat`.

```matlab
multFile = fullfile(pwd, ...
    'resultados_Multicapa_AAAAMMDD_HHMMSS', ...
    'multicapa.mat');
```

El presupuesto multicapa no constituye un trazado exacto de rayos por interfaces curvas ni un modelo coherente de reflexiones múltiples.

#### 7. Modelo volumétrico

```matlab
V = HOE_Volumetrico(multFile, ...
    struct('dn',0.026,'d',16e-6,'shrink',0));
```

El código implementa un modelo central de dos ondas acopladas basado en la teoría de Kogelnik para una red holográfica reflectiva sinusoidal.

Calcula el vector de red, el periodo, las eficiencias para las polarizaciones s y p, y la selectividad angular, espectral y frente a contracción residual.

Los resultados se guardan en `resultados_Volumetrico_AAAAMMDD_HHMMSS/`, incluyendo `volumetrico.mat`.

```matlab
volFile = fullfile(pwd, ...
    'resultados_Volumetrico_AAAAMMDD_HHMMSS', ...
    'volumetrico.mat');
```

Conservar el archivo correspondiente al escenario nominal de 16 µm, modulación de índice de 0.026 y contracción residual de 0 %. Los barridos de sensibilidad no deben sustituir accidentalmente el escenario nominal.

La eficiencia volumétrica central no equivale a la eficiencia óptica global del dispositivo.

#### 8. Propagación óptica integrada

Ejecutar la propagación integrada utilizando el mismo archivo volumétrico nominal para los dos tamaños de padding:

```matlab
Q256 = HOE_Propagacion_Integrada(volFile, ...
    struct('padding',256));

Q512 = HOE_Propagacion_Integrada(volFile, ...
    struct('padding',512));
```

El modelo recalcula la propagación del campo desde el plano activo enterrado hasta la pupila y el plano virtual. Utiliza una aproximación híbrida de capas localmente paralelas y una pantalla de fase conformal derivada del STEP.

Se comparan cinco configuraciones:

- `plano_referencia`: diseño escalar plano.
- `integrado_sin_comp`: modelo integrado sin compensación.
- `integrado_cuadratico`: compensación mediante aproximación cuadrática.
- `integrado_STEP`: compensación con la geometría STEP.
- `integrado_STEP_precomp`: compensación STEP con precompensación integrada.

Cada ejecución genera una carpeta `resultados_Propagacion_Integrada_AAAAMMDD_HHMMSS/` con `propagacion_integrada.mat` y `metricas_integradas.csv`.

El padding aumenta el tamaño del dominio numérico utilizado en la propagación. La comparación entre 256 y 512 permite verificar la estabilidad de las métricas frente a este parámetro.

#### 9. Integración final de resultados

```matlab
intFile = fullfile(Q512.out, ...
    'propagacion_integrada.mat');

refFile = fullfile(Q256.out, ...
    'propagacion_integrada.mat');

opts = struct( ...
    'visible','on', ...
    'dpi',200, ...
    'saveFig',true, ...
    'requirePadding',true, ...
    'convergenceDir',fullfile(pwd, ...
        'resultados_Convergencia_completo'));

F = HOE_Final_V2(intFile,refFile, ...
    'parabrisas.stl',opts);
```

`HOE_Final_V2.m` es el integrador de resultados previamente calculados. No reoptimiza el holograma ni ejecuta nuevamente todos los módulos anteriores.

Comprueba la consistencia entre las geometrías, parámetros ópticos, fases, materiales, resultados volumétricos y archivos de propagación integrada. Verifica también los criterios nominales de desempeño y convergencia antes de generar las figuras y tablas finales.

La ejecución nominal original utiliza las carpetas:

- `resultados_Propagacion_Integrada_20261204_074236/`: padding 256.
- `resultados_Propagacion_Integrada_20261204_085317/`: padding 512.

Si se conservan estas carpetas y todas sus dependencias junto al código, se pueden utilizar las rutas predeterminadas de `HOE_Final_V2`.

Para nuevas simulaciones, utilizar las rutas explícitas de los archivos generados, como se muestra en el ejemplo anterior.

El integrador requiere los archivos MAT intermedios referenciados por las simulaciones. El archivo de salida `HOE_Final_V2.mat` no sustituye estos archivos de entrada.

### Orientación del parabrisas

La versión V2 utiliza la geometría nominal extraída del STEP y conserva la posición de referencia del HOE sobre el parabrisas.

Las filas de la matriz de rotación `R` representan los ejes locales x, y y la normal. Las coordenadas locales se obtienen mediante la transformación `(p-C)*R'`, donde `C` es el centro de referencia.

El sistema local conserva una base ortonormal con determinante +1. El eje +z apunta hacia el lado cóncavo del vidrio, aceptado como orientación nominal hacia el habitáculo. El ojo y la iluminación se encuentran del lado positivo y el plano virtual del lado negativo.

La elección del habitáculo continúa siendo una hipótesis geométrica nominal, ya que el CAD no contiene una referencia certificada del ensamblaje completo del vehículo.

A diferencia de RFinal.1, la compensación final incorpora la geometría STEP, el presupuesto multicapa, el modelo volumétrico central y la propagación integrada.

La geometría original del CAD no se modifica. Las trayectorias centrales dibujadas representan la configuración óptica nominal y no un trazado exacto por todas las interfaces curvas del parabrisas.

### Figuras y resultados

Cada ejecución del integrador guarda primero `HOE_Final_V2.mat`, las tablas CSV y `resumen_final.txt` en `resultados_Final_V2_AAAAMMDD_HHMMSS/`.

La exportación incluye 15 figuras independientes en PNG a 200 DPI y, opcionalmente, los archivos FIG editables en MATLAB.

| Figura | Descripción |
|---|---|
| `01_reconstruccion` | Comparación del objetivo con la reconstrucción final |
| `02_comparacion` | Comparación de las cinco configuraciones ópticas |
| `03_fase` | Patrón plano, perturbación STEP y fases compensadas |
| `04_profundidad` | Barridos axiales de similitud |
| `05_optimizacion` | Optimización plana de referencia |
| `06_geometria_STEP` | Geometría nominal, residuo cuadrático y aberraciones |
| `07_isometrica` | Vista isométrica del sistema óptico |
| `08_lateral` | Vista lateral y trayectorias centrales |
| `09_conductor` | Vista geométrica desde el ojo |
| `10_laminado` | Configuración propuesta del vidrio laminado |
| `11_red_volumetrica` | Representación ilustrativa de la red holográfica central |
| `12_Bragg` | Selectividad angular, espectral y frente a contracción |
| `13_energia` | Captura y presupuesto de potencia |
| `14_sensibilidad` | Sensibilidad escalar previa a perturbaciones |
| `15_resumen_convergencia` | Convergencia plana y resultado integrado final |

Las vistas 3D utilizan coordenadas físicas. Las líneas continuas representan trayectorias centrales de referencia y las discontinuas prolongaciones virtuales.

La cámara del conductor muestra la geometría desde el ojo y utiliza la intensidad reconstruida como textura del plano virtual. No constituye una simulación retinal.

La propuesta de laminado supone que las capas de TAC y fotopolímero sustituyen 76 µm de PVB para conservar el espesor exterior. Esta configuración es una hipótesis de integración, no una especificación industrial validada.

Si falla la exportación de alguna figura, los resultados numéricos permanecen guardados y el integrador registra el problema en `errores_figuras.txt`.

#### Resultados nominales finales

Ejecución del 4 de diciembre de 2026, guardada originalmente en `resultados_Final_V2_20261204_091916/`.

| Métrica | Resultado |
|---|---:|
| Longitud de onda | 532 nm |
| Incidencia | 30° |
| Distancia virtual desde el ojo | 2.000 m |
| Similitud de amplitud | 0.90078605 |
| Captura en pupila respecto a potencia incidente | 33.262036 % |
| Energía útil respecto a potencia incidente | 29.379206 % |
| Periodo central de la red | 179.3087 nm |
| Eficiencia central de Bragg s | 97.4911 % |
| Eficiencia central de Bragg p | 96.6699 % |
| Espesor activo | 16 µm |
| Modulación del índice | 0.026 |
| Contracción residual nominal | 0 % |
| Convergencia de padding 256–512 | Aprobada |

La captura en pupila y la energía útil incluyen el factor volumétrico nominal del modelo integrado. La energía útil considera adicionalmente la fracción de potencia correspondiente a la región de interés de la imagen reconstruida.

Las eficiencias de Bragg corresponden a la red central nominal y no representan la eficiencia global del sistema.

### Regenerar las figuras

Para abrir una figura guardada sin ejecutar nuevamente las simulaciones:

```matlab
openfig(fullfile(F.out, ...
    '07_isometrica.fig'),'visible');
```

También se puede indicar directamente la ruta de cualquier archivo FIG previamente exportado:

```matlab
openfig(fullfile( ...
    'resultados_Final_V2_20261204_091916', ...
    '09_conductor.fig'),'visible');
```

Para regenerar las figuras utilizando los resultados intermedios originales:

```matlab
F = HOE_Final_V2(intFile,refFile, ...
    'parabrisas.stl',opts);
```

Para ejecutar el integrador sin utilizar el STL:

```matlab
F = HOE_Final_V2(intFile,refFile,'',opts);
```

En ausencia del STL, las vistas geométricas muestran únicamente la región local obtenida del STEP.

Para reducir el tamaño de los resultados exportados o evitar abrir ventanas gráficas durante la ejecución:

```matlab
opts.visible = 'off';
opts.saveFig = false;
opts.dpi = 200;

F = HOE_Final_V2(intFile,refFile, ...
    'parabrisas.stl',opts);
```

Mantener locales las figuras que incorporen el CAD original, las matrices geométricas y los datos derivados de Vitro, salvo autorización expresa para compartirlos.

### Verificación y alcance

El integrador final comprueba la consistencia de las entradas y verifica los siguientes criterios nominales:

| Criterio | Umbral | Resultado final |
|---|---:|---:|
| Similitud de amplitud | ≥ 0.85 | 0.90078605 |
| Energía útil incidente | ≥ 26.57 % | 29.379206 % |
| Distancia de máxima similitud | 2.00 ± 0.05 m | 2.000 m |

Estos umbrales corresponden a los criterios implementados en el código. No constituyen especificaciones industriales certificadas por Vitro.

La prueba de convergencia de padding compara las cinco configuraciones para 256 y 512, utilizando exactamente las mismas entradas.

| Métrica de convergencia | Criterio |
|---|---:|
| Diferencia absoluta de similitud | < 0.001 |
| Diferencia de energía útil | < 0.1 puntos porcentuales |
| Diferencia de pico axial | ≤ 0.005 m |
| Diferencia de pico axial fino | ≤ 0.005 m, cuando está definido |

La ejecución nominal original aprobó la prueba de convergencia de padding en las cinco configuraciones. Los resultados se conservan en `convergencia_padding.csv`.

La validación del modelo es numérica y no experimental.

El modelo utiliza las siguientes aproximaciones:

- Propagación escalar híbrida con capas localmente paralelas y una pantalla STEP conformal.
- Sin trazado exacto por interfaces curvas enterradas ni variación espacial del espesor.
- Modelo central de Kogelnik sin red local variable, respuesta compleja ni eficiencia angular espacial.
- Índices y materiales nominales, absorción nula e iluminación plana uniforme.
- Sin reflexiones múltiples, fantasmas ópticos, dispersión ni polarización vectorial espacial.
- Contracción residual cero como condición de diseño; precompensación de grabación no demostrada.
- Observador fijo, sin caracterización industrial del eyebox ni prueba retinal.
- Orientación nominal hacia el habitáculo no certificada por el ensamblaje.
- Integración física y tolerancias de fabricación pendientes de validación experimental.
- Sustitución de 76 µm de PVB únicamente como hipótesis de empaquetado.
- Potencia relativa al área iluminada ideal, sin estimación de brillo absoluto ni certificación de seguridad láser.

## Requisitos, licencias y reproducibilidad de la entrega

- MATLAB reciente. Se recomienda MATLAB R2025a o posterior o MATLAB Online con acceso institucional vigente para la versión V2. La compatibilidad integral con versiones antiguas no ha sido comprobada.
- Se necesita una licencia válida de MATLAB o acceso autorizado a MATLAB Online.
- FreeCAD para la extracción de la geometría STEP mediante su consola de Python y las bibliotecas `FreeCAD` y `Part`.
- No se requiere Zemax ni CAD comercial para el flujo numérico descrito.
- El módulo de validación STEP no requiere PDE Toolbox.
- Memoria suficiente para almacenar matrices complejas, campos ópticos y propagaciones FFT de alta resolución.
- Código de entrega vigente: scripts contenidos en `V2/`. Las revisiones anteriores permanecen disponibles como historial y referencia.
- La verificación histórica opcional utiliza Python 3.10+ con NumPy y SciPy. Instalar mediante `python -m pip install -r requirements-verificacion.txt`.
- No se concede una licencia de redistribución del CAD, logo ni datos propietarios de Vitro. Mantener sus permisos originales y gestionar explícitamente el acceso del profesor y de Vitro.
- No cambiar la visibilidad del repositorio ni publicar archivos propietarios sin autorización.

El repositorio contiene el código y las instrucciones de ejecución. La reproducción exacta de los resultados nominales requiere los archivos originales autorizados y la generación o disponibilidad de todos los resultados intermedios compatibles.

### Ejemplo reproducible sin archivos privados

Desde la carpeta principal del repositorio, ejecutar en MATLAB:

```matlab
ejemplo_reproducible(false)  % genera STL y PNG sinteticos
out = ejemplo_reproducible(true);  % simulacion RFinal.1
```

El ejemplo genera un paraboloide de 240 × 160 mm, radio nominal 2000 mm y una imagen binaria HO de prueba; no utiliza datos de Vitro.

Utiliza 532 nm, 50 mm de ancho objetivo y las demás condiciones de RFinal.1. Los resultados quedan en `ejemplo_sintetico/resultados/`, separados de las ejecuciones reales.

Este ejemplo corresponde a la versión escalar histórica RFinal.1 y no reproduce por sí solo el flujo integrado V2.

La reproducción sintética completa de V2, incluyendo la geometría STEP y las etapas multicapa y volumétrica, queda pendiente de preparación y validación.

### Entradas y salidas

| Archivo o variable | Descripción y unidades |
|---|---|
| `parabrisas.stl` | Malla original del vidrio, mm; se convierte a m internamente |
| STEP original | Geometría nominal autorizada del parabrisas |
| `logo.png` | Intensidad objetivo relativa, figura clara sobre fondo oscuro |
| `lambda, W, D, eyeDist, x` | Longitud de onda, apertura, distancias y coordenadas, m |
| `theta, phi` | Ángulo de incidencia y fase, rad |
| `T, Te, images` | Intensidades y distribuciones ópticas calculadas |
| `capture0, capture` | Fracciones de potencia escalar relativa |
| `score0, score1` | Similitud de amplitud, adimensional |
| `center, R` | Centro local, m, y matriz de rotación |
| `Hessian, principalRadius_m` | Curvatura local y radios principales |
| `datos_HOE.mat` | Diseño holográfico plano de referencia |
| `geometria_STEP_validada.mat` | Geometría nominal y pantalla de fase STEP |
| `aberraciones.mat` | Estudio escalar completo de sensibilidad |
| `fase_compensada_STEP.mat` | Patrón compensado a partir de STEP |
| `multicapa.mat` | Parámetros del laminado y presupuesto de potencia |
| `volumetrico.mat` | Modelo central de difracción volumétrica |
| `propagacion_integrada.mat` | Campos, fases y métricas de propagación integrada |
| `padding` | Número de muestras adicionales del dominio numérico |
| `phiCompIntegrada` | Patrón de fase final integrado, rad |
| `K_m_inv` | Vector de red holográfica, m⁻¹ |
| `period_m` | Periodo central de la red, m |
| `eta_s, eta_p` | Eficiencias centrales de Bragg, fracciones de potencia |
| `FactorVol` | Factor energético de interfaces y difracción volumétrica |
| `Similitud` | Similitud de amplitud, adimensional |
| `Captura_escalar_pct` | Captura de potencia escalar, % |
| `Captura_incidente_pct` | Captura en pupila respecto a potencia incidente, % |
| `ROI_pct` | Fracción de potencia reconstruida en la región de interés, % |
| `EnergiaUtil_incidente_pct` | Energía útil respecto a potencia incidente, % |
| `Pico_m, PicoFino_m` | Distancias de máxima similitud, m |
| `paddingComparison` | Tabla de comparación entre padding 256 y 512 |
| `paddingPassed` | Indicador de aprobación de convergencia |
| `nominalOnly` | Indicador de alcance nominal del modelo |

El integrador genera los siguientes archivos finales:

- `HOE_Final_V2.mat`
- `metricas_finales.csv`
- `laminado_propuesto.csv`
- `convergencia_padding.csv`
- `sensibilidad_previa.csv`
- `presupuesto_volumetrico.csv`
- `resumen_final.txt`
- Figuras PNG y archivos FIG opcionales.

Los MAT intermedios conservan referencias a los archivos que utilizaron durante su ejecución. Para trasladar resultados entre computadoras, mantener la estructura de carpetas y revisar las rutas guardadas. Algunos módulos requieren que estas rutas continúen siendo accesibles.

### Pruebas y evidencia

Para comprobar nuevamente los módulos numéricos de V2:

```matlab
HOE_Validacion_Fresnel(2048);

HOE_Convergencia('logo.png','completo');

HOE_Aberraciones_V2(stepFile,matFile,'completo');

Q256 = HOE_Propagacion_Integrada(volFile, ...
    struct('padding',256));

Q512 = HOE_Propagacion_Integrada(volFile, ...
    struct('padding',512));
```

La propagación integrada debe realizarse con las mismas entradas nominales para ambas ejecuciones.

```matlab
F = HOE_Final_V2( ...
    fullfile(Q512.out,'propagacion_integrada.mat'), ...
    fullfile(Q256.out,'propagacion_integrada.mat'), ...
    'parabrisas.stl',opts);

disp(F.final);
disp(F.paddingComparison);
assert(F.paddingPassed);
```

El archivo `resumen_final.txt` conserva las métricas nominales, la procedencia del archivo integrado, la aprobación de convergencia y las limitaciones del modelo.

La verificación independiente en Python de las versiones escalares anteriores se conserva:

```bash
python -m pip install -r requirements-verificacion.txt
python verificar_resultados.py
python verificar_resultados.py resultados_Final_R1/ultima_ejecucion/datos_HOE.mat
```

La prueba histórica de Fresnel compara la convolución FFT con la suma directa en una malla sintética y verifica su adjunto. Obtuvo un error relativo de 6.30 × 10⁻¹⁶ y un error de adjunto de 7.86 × 10⁻¹⁶.

Con un MAT compatible, el script recalcula similitud, comprueba el máximo axial y reporta sensibilidad a profundidad. No recalcula captura desde intensidades normalizadas.

Esta verificación independiente corresponde al modelo escalar anterior y no debe interpretarse como una validación independiente del modelo integrado V2 completo.

Consultar [VERIFICACION.md](VERIFICACION.md) para la evidencia histórica, fuentes, limitaciones y criterios de éxito de las revisiones anteriores. Las métricas finales de V2 se documentan en los archivos exportados por `HOE_Final_V2.m`.

### Entrega al evaluador

Además del enlace al repositorio, adjuntar mediante el canal privado autorizado:

- STL y STEP originales del parabrisas.
- PNG original utilizado como objetivo.
- Archivos MAT intermedios correspondientes a la ejecución nominal.
- Resultados de propagación integrada para padding 256 y 512.
- Archivo `HOE_Final_V2.mat`.
- Resumen, tablas CSV y figuras de la última ejecución.
- Resultados de convergencia y evidencia de validación numérica.
- Diseño del interferómetro, cuando corresponda a la solución presentada.

Los archivos excluidos por confidencialidad o tamaño no estarán disponibles para un clon limpio del repositorio.

Confirmar que el evaluador tenga acceso al repositorio y a los archivos privados necesarios. El reporte técnico PDF se entrega en Canvas según la guía de la materia.

Repositorio del proyecto:

https://github.com/A01743764/Optica-HOE

## Historial de desarrollo

Las siguientes instrucciones son históricas y no son necesarias para ejecutar la versión final V2. Se conservan todos los scripts anteriores para documentar el desarrollo progresivo del modelo.

### RFinal.1

Abrir el repositorio en MATLAB Online o en MATLAB R2018b o posterior con Java habilitado. Conservar juntos `HOE_Final_R1.m`, `visualizar_HOE_Final.m`, `hoe_final_geometria.m` y `hoe_final_resultados.m`.

Colocar copias locales del STL original en milímetros como `parabrisas.stl` y del PNG original claro sobre fondo negro como `logo.png`.

```matlab
out = HOE_Final_R1;

% Con rutas explícitas y el signo de la normal hacia el habitáculo
out = HOE_Final_R1('ruta/parabrisas.stl','ruta/logo.png',-1);
```

La simulación conserva 532 nm, 30° de incidencia, HOE de 20 × 20 mm, pupila de 5 mm, logo de 50 mm, malla 2048 × 2048, semilla 7 y 40 iteraciones convencionales más 40 con pupila. El ojo queda a 600 mm del HOE y el plano virtual a 1400 mm del HOE, a 2000 mm del ojo.

#### Orientación del parabrisas

RFinal deriva la normal del orden de los vértices del triángulo cercano al centro del CAD. Para el STL local de Vitro, el signo histórico situaba el ojo y la iluminación por encima de todo el vidrio en el eje Z.

Con Z hacia arriba, la inclinación del parabrisas es coherente con el habitáculo en el lado de la normal hacia +X y −Z. RFinal.1 adopta `normalFlip=-1` con esa hipótesis. Usar `+1` si se confirma que la normal del triángulo ya apunta al interior en el montaje.

El STL carece de referencias del habitáculo, así que la elección queda indicada en el resumen y en las figuras.

El STL y la cara local de ajuste conservan sus coordenadas de origen. Cuando cambia el signo, los ejes locales x y z invierten su sentido y la base conserva determinante +1.

El ajuste usa los mismos puntos del vidrio y transforma la altura según `h_nueva(x,y) = -h_original(-x,y)`. El ojo y la fuente quedan en +z local y el plano virtual en −z.

El salto de fase usa las componentes normales de los vectores incidente y difractado, y el código comprueba el residuo de la compensación ideal.

#### Figuras y resultados

Cada ejecución guarda primero `datos_HOE.mat` y `resumen_resultados.txt` en `resultados_Final_R1/historial/AAAAMMDD_HHMMSS/`.

La exportación incluye 11 PNG de 3200 × 1800 píxeles a 300 DPI, PDF vectorial para profundidad y optimización y FIG para las cuatro vistas geométricas.

`resultados_Final_R1/ultima_ejecucion/` recibe una copia al completar todas las exportaciones. Si el dibujo se interrumpe, el historial conserva los datos y el resumen registra el problema.

Los PNG siguen el orden de reconstrucción, comparación óptica, fase, profundidad, optimización, curvatura, isométrica, lateral, conductor, alambre y detalle del logo desde la pupila.

Las vistas 3D están a escala. Las líneas continuas representan trayectorias físicas de referencia y las discontinuas prolongaciones virtuales. La cámara del conductor muestra la geometría desde el ojo. El detalle del logo usa la intensidad calculada desde la pupila.

```matlab
openfig(fullfile(out,'07_prototipo_isometrico.fig'),'visible');
```

El exportador utiliza [`exportgraphics` con tamaño de salida](https://www.mathworks.com/help/matlab/ref/exportgraphics.html) desde R2025a y `print` como alternativa para conservar el formato 16:9.

#### Regenerar las figuras

```matlab
% Usa el MAT de ultima_ejecucion y parabrisas.stl
visualizar_HOE_Final

% Usa datos ya calculados y guarda las figuras junto al MAT
visualizar_HOE_Final('ruta/datos_HOE.mat','ruta/parabrisas.stl');

% También acepta un MAT de R3 que corresponda al mismo STL
visualizar_HOE_Final( ...
    'resultados_HOE_R3_50mm/datos_HOE.mat','parabrisas.stl');
```

Se puede indicar la carpeta de destino como tercer argumento.

RFinal.1 verifica la huella SHA-256 del STL frente al MAT. Para R3, que carece de esa huella, compara el origen, la base y la fase por curvatura del CAD con los datos guardados. Si coinciden, las vistas usan la orientación histórica.

El MAT estándar de R3 omite la imagen de intensidad curva sin compensar. Su panel muestra las métricas si el muestreo es válido. El visualizador indica los archivos o variables requeridos cuando faltan.

#### Verificación y alcance

Referencia R3 para 50 mm: captura relativa de 37.68 %, similitud de amplitud de 0.901 y pico a 2.00 m.

Una reproducción independiente en Python con el STL y el PNG locales obtuvo 37.6784 %, 0.900817 y 2.00 m. El ajuste local tuvo un RMS de 2.975 µm y la compensación ideal un residuo relativo de 3.97 × 10⁻¹⁴.

Las imágenes de esa verificación se guardaron localmente en `Imagenes_Presentacion/`.

El modelo usa propagación escalar en aire, compensación idealizada y una sola pantalla de fase. La captura mide potencia relativa de la simulación. Cuando el paso de fase por curvatura supera π, se omite el caso sin compensar por submuestreo.

### R0 — Prototipo inicial

#### Ejecución

MATLAB R2018b o posterior. Colocar `parabrisas.stl` (solo el vidrio, unidades mm) y opcionalmente `logo.png` (figura clara sobre fondo oscuro) junto a `prototipo_HOE.m`.

Abrir la carpeta en MATLAB y ejecutar `prototipo_HOE`. Sin esos archivos se usan geometría ilustrativa y texto VITRO de prueba.

También se pueden indicar rutas:

```matlab
prototipo_HOE('parabrisas.stl','logo.png');
```

#### Resultados

La carpeta `resultados_HOE` contiene `reconstruccion.png`, `integracion_CAD.png` y `datos_HOE.mat`.

Parámetros iniciales: 532 nm, HOE de 20 mm de lado, ojo a 600 mm, plano virtual a 1400 mm detrás del HOE, incidencia a 30 grados. Gerchberg-Saxton y propagación escalar; la portadora oblicua se trata analíticamente.

### R1 — Optimización con pupila

Ejecutar `prototipo_HOE_R1` con los mismos archivos locales. Conserva R0.

Compara Gerchberg-Saxton reproducido con el mismo operador de propagación frente a optimización de fase con pupila y regularización de apertura completa (peso 0.15).

Guarda `resultados_HOE_R1/` con `reconstruccion.png`, `optimizacion.png`, `integracion_CAD.png` y `datos_HOE.mat`.

El barrido axial de 1.4 a 2.6 m compara similitud de amplitud en coordenadas físicas; su máximo es una estimación numérica, no una medición experimental.

El CAD sigue siendo tangente, sin corrección de curvatura ni refracción.

### R2 — Curvatura local (modelo simplificado)

Ejecutar `prototipo_HOE_R2` con el mismo STL y PNG y el archivo `resultados_HOE_R1/datos_HOE.mat`. Si no existe, ejecuta R1 automáticamente. Si cambian el STL o el logo, regenerar R1 antes.

R2 ajusta una superficie cuadrática a puntos locales del STL y aplica una pantalla de fase reflectiva en aire: `delta = -k(1+cos(theta))*h`.

Compara plano, curvo sin compensar y compensación ideal. La cancelación es algebraica por construcción, no una validación física independiente.

No modela refracción, capas, variación de eficiencia ni fabricación.

El STL debe tener suficientes puntos locales de una misma cara; si falla el ajuste, refinar la exportación. Si el paso de fase supera pi, el caso sin compensar está submuestreado y no es cuantitativo.

Revisar RMS, selección de cara y escala.

Resultados en `resultados_HOE_R2/`: `comparacion.png`, `curvatura.png`, `prototipo.png` y `datos_HOE.mat`.

### R2.1 — Presentación del prototipo

Ejecutar `prototipo_HOE_R21` después de R2, con el mismo STL en milímetros.

No recalcula ni modifica la física. Usa la intensidad reconstruida desde la pupila guardada en R2 como textura transparente en el plano virtual.

Vista global ampliada 25 veces (solo visualización); vista desde el ojo con escala física y zoom angular.

Se puede cambiar la ampliación con:

```matlab
prototipo_HOE_R21('parabrisas.stl',1);
```

Guarda figuras FIG y PNG en `resultados_HOE_R21/`.

El render no es una simulación retinal ni una validación independiente. Advierte si la fase curva no compensada está submuestreada.

### R3 — Prototipo de tamaño configurable

Ejecutar `prototipo_HOE_R3` (50 mm nominal) o `prototipo_HOE_R3(80)` (prueba de campo extendido, más memoria).

Requiere el mismo `parabrisas.stl`, `logo.png` y `resultados_HOE_R2/datos_HOE.mat` del mismo CAD para reutilizar el ajuste local.

Conserva 532 nm, 30°, HOE 20 × 20 mm, pupila 5 mm y distancias 0.6/1.4 m.

Recorta márgenes negros del PNG para definir el ancho físico del contenido. Propaga hasta la pupila con convolución lineal de Fresnel y mantiene el diseño iterativo con adjunto.

El ancho geométrico sin viñeteo es aproximadamente 55 mm; 80 mm es una prueba, no un resultado garantizado.

Salidas separadas en `resultados_HOE_R3_50mm/`, etc.

La visualización 3D usa la intensidad calculada a escala física; el zoom y gamma son solo visuales.

La curvatura compensada es ideal por construcción; no hay refracción multicapa ni modelo volumétrico. Se omite la comparación cuantitativa sin compensar si el paso de fase excede pi.

### V2 — Evolución hacia el modelo integrado

La versión final amplía el diseño escalar de las revisiones anteriores mediante:

- Conservación del centro original y revisión de la orientación geométrica.
- Validación independiente del operador de Fresnel.
- Estudios de convergencia numérica.
- Extracción de geometría nominal directamente del STEP.
- Compensación geométrica y análisis de aberraciones.
- Presupuesto energético multicapa.
- Modelo volumétrico central de Kogelnik.
- Propagación integrada desde el plano activo hasta el observador.
- Verificación de convergencia de padding e integración final de resultados.

La versión vigente para la entrega final es `HOE_Final_V2.m`, junto con sus módulos y dependencias documentados al inicio de este README.
