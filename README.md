# Optica-HOE

Prototipo numérico de un elemento óptico holográfico reflectivo para reconstruir un logo a 2 m del observador, con geometría CAD del parabrisas.

## RFinal.1

Abrir el repositorio en MATLAB Online o en MATLAB R2018b o posterior con Java habilitado. Conservar juntos `HOE_Final_R1.m`, `visualizar_HOE_Final.m`, `hoe_final_geometria.m` y `hoe_final_resultados.m`. Colocar copias locales del STL original en milímetros como `parabrisas.stl` y del PNG original claro sobre fondo negro como `logo.png`. El repositorio excluye ambos archivos de entrada y los resultados generados.

```matlab
out = HOE_Final_R1;
% Con rutas explícitas y el signo de la normal hacia el habitáculo
out = HOE_Final_R1('ruta/parabrisas.stl','ruta/logo.png',-1);
```

La simulación conserva 532 nm, 30° de incidencia, HOE de 20 × 20 mm, pupila de 5 mm, logo de 50 mm, malla 2048 × 2048, semilla 7 y 40 iteraciones convencionales más 40 con pupila. El ojo queda a 600 mm del HOE y el plano virtual a 1400 mm del HOE, a 2000 mm del ojo.

### Orientación del parabrisas

RFinal deriva la normal del orden de los vértices del triángulo cercano al centro del CAD. Para el STL local de Vitro, el signo histórico situaba el ojo y la iluminación por encima de todo el vidrio en el eje Z. Con Z hacia arriba, la inclinación del parabrisas es coherente con el habitáculo en el lado de la normal hacia +X y −Z. RFinal.1 adopta `normalFlip=-1` con esa hipótesis. Usar `+1` si se confirma que la normal del triángulo ya apunta al interior en el montaje. El STL carece de referencias del habitáculo, así que la elección queda indicada en el resumen y en las figuras.

El STL y la cara local de ajuste conservan sus coordenadas de origen. Cuando cambia el signo, los ejes locales x y z invierten su sentido y la base conserva determinante +1. El ajuste usa los mismos puntos del vidrio y transforma la altura según `h_nueva(x,y) = -h_original(-x,y)`. El ojo y la fuente quedan en +z local y el plano virtual en −z. El salto de fase usa las componentes normales de los vectores incidente y difractado, y el código comprueba el residuo de la compensación ideal.

### Figuras y resultados

Cada ejecución guarda primero `datos_HOE.mat` y `resumen_resultados.txt` en `resultados_Final_R1/historial/AAAAMMDD_HHMMSS/`. La exportación incluye 11 PNG de 3200 × 1800 píxeles a 300 DPI, PDF vectorial para profundidad y optimización y FIG para las cuatro vistas geométricas. `resultados_Final_R1/ultima_ejecucion/` recibe una copia al completar todas las exportaciones. Si el dibujo se interrumpe, el historial conserva los datos y el resumen registra el problema.

Los PNG siguen el orden de reconstrucción, comparación óptica, fase, profundidad, optimización, curvatura, isométrica, lateral, conductor, alambre y detalle del logo desde la pupila. Las vistas 3D están a escala. Las líneas continuas representan trayectorias físicas de referencia y las discontinuas prolongaciones virtuales. La cámara del conductor muestra la geometría desde el ojo. El detalle del logo usa la intensidad calculada desde la pupila.

```matlab
openfig(fullfile(out,'07_prototipo_isometrico.fig'),'visible');
```

El exportador utiliza [`exportgraphics` con tamaño de salida](https://www.mathworks.com/help/matlab/ref/exportgraphics.html) desde R2025a y `print` como alternativa para conservar el formato 16:9. Mantener locales el CAD y las figuras que lo incorporan salvo autorización para compartirlos.

### Regenerar las figuras

```matlab
% Usa el MAT de ultima_ejecucion y parabrisas.stl
visualizar_HOE_Final

% Usa datos ya calculados y guarda las figuras junto al MAT, en figuras_Final_R1
visualizar_HOE_Final('ruta/datos_HOE.mat','ruta/parabrisas.stl');

% También acepta un MAT de R3 que corresponda al mismo STL
visualizar_HOE_Final('resultados_HOE_R3_50mm/datos_HOE.mat','parabrisas.stl');
```

Se puede indicar la carpeta de destino como tercer argumento. RFinal.1 verifica la huella SHA-256 del STL frente al MAT. Para R3, que carece de esa huella, compara el origen, la base y la fase por curvatura del CAD con los datos guardados. Si coinciden, las vistas usan la orientación histórica. El MAT estándar de R3 omite la imagen de intensidad curva sin compensar. Su panel muestra las métricas si el muestreo es válido. El visualizador indica los archivos o variables requeridos cuando faltan.

### Verificación y alcance

Referencia R3 para 50 mm: captura relativa de 37.68 %, similitud de amplitud de 0.901 y pico a 2.00 m. Una reproducción independiente en Python con el STL y el PNG locales obtuvo 37.6784 %, 0.900817 y 2.00 m. El ajuste local tuvo un RMS de 2.975 µm y la compensación ideal un residuo relativo de 3.97 × 10⁻¹⁴. Las imágenes de esa verificación se guardaron localmente en `Imagenes_Presentacion/`. Queda pendiente validar la salida gráfica de MATLAB Online y cotejar el archivo PNG con la ejecución original de R3.

El modelo usa propagación escalar en aire, compensación idealizada y una sola pantalla de fase. La captura mide potencia relativa de la simulación. Cuando el paso de fase por curvatura supera π, se omite el caso sin compensar por submuestreo. `HOE_Final.m` se conserva como respaldo de RFinal y las revisiones anteriores permanecen en el repositorio.

## Requisitos, licencias y reproducibilidad de la entrega

- MATLAB R2018b o posterior (recomendado MATLAB Online con acceso institucional vigente). Se necesita una licencia válida de MATLAB o acceso autorizado a MATLAB Online. No se requiere Zemax, CAD comercial ni toolboxes adicionales para el código final; sí Java habilitado para las huellas y el historial. La conversión del STEP a STL se realiza previamente, conservando mm.
- Código de entrega: `HOE_Final_R1.m`, `visualizar_HOE_Final.m`, `hoe_final_geometria.m`, `hoe_final_resultados.m`. Las revisiones anteriores son históricas, no dependencias.
- La verificación opcional usa Python 3.10+ con NumPy y SciPy (software de libre acceso); instalar con `python -m pip install -r requirements-verificacion.txt`.
- Repositorio privado de uso académico. No se concede aquí una licencia de redistribución del CAD o del logo; mantener sus permisos originales. El acceso del profesor y Vitro debe gestionarse explícitamente. No cambiar la visibilidad del repositorio sin autorización.

### Ejemplo reproducible sin archivos privados

Desde la carpeta del repositorio, ejecutar en MATLAB:

```matlab
ejemplo_reproducible(false)  % genera STL y PNG sinteticos
out = ejemplo_reproducible(true);  % simulacion completa con los mismos algoritmos
```

El ejemplo genera un paraboloide de 240 × 160 mm, radio nominal 2000 mm, y una imagen binaria HO de prueba; no son datos de Vitro. Utiliza 532 nm, 50 mm de ancho objetivo y las demás condiciones de RFinal.1. Los resultados quedan en `ejemplo_sintetico/resultados/`, separados de las ejecuciones reales; los MAT y resúmenes identifican la procedencia sintética. El ejemplo se añadió para facilitar reproducción y todavía requiere una ejecución completa en MATLAB.

### Entradas y salidas

| Archivo o variable | Descripción y unidades |
|---|---|
| `parabrisas.stl` | Malla original del vidrio, mm; se convierte a m internamente |
| `logo.png` | Intensidad objetivo relativa, figura clara sobre fondo oscuro |
| `normalFlip` | +1 o −1; orientación del sistema local hacia el habitáculo |
| `outputRoot` | Carpeta opcional de resultados (cuarto argumento) |
| `lambda, W, D, eyeDist, x, xe` | Longitud de onda, apertura, distancias y coordenadas, m |
| `theta, phi, phiComp, phaseStep` | Ángulos y fases, rad |
| `T, Te, I, Ie, Ie0` | Intensidades normalizadas, adimensionales |
| `capture0, capture` | Fracción de potencia relativa (0 a 1; multiplicar por 100 para %) |
| `score0, score1, axial, axial0` | Similitud de amplitud, adimensional |
| `depths, bestDepth` | Barrido y máximo axial, m |
| `fitRMS, radius, h` | Error RMS del ajuste, radio de ajuste y altura local, m |
| `cadSHA, tipoDatos, cadEntrada, logoEntrada` | Identificación y procedencia de entradas |
| `curvedValid, compResidual` | Indicador de muestreo y residuo relativo de la compensación ideal |

### Pruebas y evidencia

```bash
python -m pip install -r requirements-verificacion.txt
python verificar_resultados.py
python verificar_resultados.py resultados_Final_R1/ultima_ejecucion/datos_HOE.mat
```

La primera prueba compara la convolución FFT con la suma directa de Fresnel en una malla sintética y verifica su adjunto. Se ejecutó y obtuvo error relativo 6.30e-16 y error de adjunto 7.86e-16. Con un MAT compatible, el script recalcula similitud, comprueba máximo axial y reporta sensibilidad a profundidad; no recalcula captura desde intensidades normalizadas. Se comprobó con los MAT históricos de 6 y 20 mm. Consulta [VERIFICACION.md](VERIFICACION.md) para resultados, fuentes, limitaciones, criterios de éxito y lista de cierre según la guía F2005B.

### Entrega al evaluador

Además del enlace a este repositorio, adjuntar por el canal privado autorizado el STL y PNG originales, MAT final de 50 mm, resumen y figuras de la última ejecución, y diseño del interferómetro si forma parte de la solución. Los archivos excluidos por confidencialidad o tamaño no están disponibles para un clon limpio: el ejemplo sintético sí es reproducible sin ellos, pero no reemplaza los datos originales. Confirmar que el evaluador tenga acceso al repositorio privado. El reporte PDF se entrega en Canvas según la guía de la materia.

## Historial de desarrollo

Las siguientes instrucciones son históricas y no son necesarias para ejecutar la versión final. Se conservan todos los scripts anteriores.

Prototipo de un elemento óptico holográfico reflectivo para generar una imagen virtual a 2 m del observador.

## Ejecución

MATLAB R2018b o posterior. Colocar `parabrisas.stl` (solo el vidrio, unidades mm) y opcionalmente `logo.png` (figura clara sobre fondo oscuro) junto a `prototipo_HOE.m`. Abrir la carpeta en MATLAB y ejecutar `prototipo_HOE`. Sin esos archivos se usan geometría ilustrativa y texto VITRO de prueba. También se pueden indicar rutas: `prototipo_HOE('parabrisas.stl','logo.png')`.

## Resultados

La carpeta `resultados_HOE` contiene reconstruccion.png, integracion_CAD.png y datos_HOE.mat. Parámetros iniciales: 532 nm, HOE de 20 mm de lado, ojo a 600 mm, plano virtual a 1400 mm detrás del HOE, incidencia a 30 grados. Gerchberg-Saxton y propagación escalar; la portadora oblicua se trata analíticamente.


## R1 — Optimización con pupila

Ejecutar `prototipo_HOE_R1` con los mismos archivos locales. Conserva R0. Compara Gerchberg-Saxton reproducido con el mismo operador de propagación frente a optimización de fase con pupila y regularización de apertura completa (peso 0.15). Guarda `resultados_HOE_R1/` con reconstruccion.png, optimizacion.png, integracion_CAD.png y datos_HOE.mat. El barrido axial de 1.4 a 2.6 m compara similitud de amplitud en coordenadas físicas; su máximo es una estimación numérica, no una medición experimental. El CAD sigue siendo tangente, sin corrección de curvatura ni refracción. R1 pendiente de ejecución en MATLAB.

## R2 — Curvatura local (modelo simplificado)

Ejecutar `prototipo_HOE_R2` con el mismo STL y PNG y el archivo `resultados_HOE_R1/datos_HOE.mat`. Si no existe, ejecuta R1 automáticamente. Si cambian el STL o el logo, regenerar R1 antes. R2 ajusta una superficie cuadrática a puntos locales del STL y aplica una pantalla de fase reflectiva en aire: delta = -k(1+cos(theta))*h. Compara plano, curvo sin compensar y compensación ideal. La cancelación es algebraica por construcción, no una validación física independiente. No modela refracción, capas, variación de eficiencia ni fabricación. El STL debe tener suficientes puntos locales de una misma cara; si falla el ajuste, refinar la exportación. Si el paso de fase supera pi, el caso sin compensar está submuestreado y no es cuantitativo. Revisar RMS, selección de cara y escala. Resultados en `resultados_HOE_R2/`: comparacion.png, curvatura.png, prototipo.png y datos_HOE.mat. R2 pendiente de ejecución en MATLAB con el STL real.

## R2.1 — Presentación del prototipo

Ejecutar `prototipo_HOE_R21` después de R2, con el mismo STL en milímetros. No recalcula ni modifica la física. Usa la intensidad reconstruida desde la pupila guardada en R2 como textura transparente en el plano virtual. Vista global ampliada 25 veces (solo visualización); vista desde el ojo con escala física y zoom angular. Se puede cambiar la ampliación con `prototipo_HOE_R21('parabrisas.stl',1)`. Guarda figuras FIG y PNG en `resultados_HOE_R21/`. El render no es una simulación retinal ni una validación independiente. Advierte si la fase curva no compensada está submuestreada. Pendiente de prueba en MATLAB Online.

## R3 — Prototipo de tamaño configurable

Ejecutar `prototipo_HOE_R3` (50 mm nominal) o `prototipo_HOE_R3(80)` (prueba de campo extendido, más memoria). Requiere el mismo `parabrisas.stl`, `logo.png` y `resultados_HOE_R2/datos_HOE.mat` del mismo CAD para reutilizar el ajuste local. Conserva 532 nm, 30°, HOE 20 × 20 mm, pupila 5 mm y distancias 0.6/1.4 m. Recorta márgenes negros del PNG para definir el ancho físico del contenido. Propaga hasta la pupila con convolución lineal de Fresnel, y mantiene el diseño iterativo con adjunto. El ancho geométrico sin viñeteo es aproximadamente 55 mm; 80 mm es una prueba, no un resultado garantizado. Salidas separadas en `resultados_HOE_R3_50mm/` etc. La visualización 3D usa la intensidad calculada a escala física; el zoom y gamma son solo visuales. La curvatura compensada es ideal por construcción; no hay refracción multicapa ni modelo volumétrico. Se omite la comparación cuantitativa sin compensar si el paso de fase excede pi. Pendiente de ejecución y convergencia en MATLAB Online.
