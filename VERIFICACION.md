# Verificación, validación y trazabilidad de la entrega

Materia F2005B — Análisis de Fenómenos Ópticos. Reto: Simulación de un elemento óptico holográfico integrado en vidrio laminado (Vitro).

## Requisitos frente a decisiones de diseño

El enunciado pide una imagen virtual a 2 m del observador, una longitud de onda, iluminación fija, área definida y posición fija del ojo. Permite escoger una longitud de onda visible. El equipo eligió 532 nm, 30°, HOE de 20 × 20 mm, ojo a 600 mm, pupila de 5 mm y logo de 50 mm de ancho. No son especificaciones de fabricación de Vitro. El criterio de profundidad numérico es que el máximo de similitud ocurra en el plano de 2 m dentro del barrido de 1.4 a 2.6 m con paso 0.05 m. La captura y la similitud se reportan como métricas de desempeño, sin umbrales industriales acordados.

## Evidencia disponible

| Caso | Captura relativa reportada (%) | Similitud de amplitud | Pico axial (m) | Procedencia |
|---|---:|---:|---:|---|
| R0, 6 mm | 2.3893 | — | — | MAT histórico; profundidad de referencia por construcción, no barrido |
| R1, 6 mm | 5.1808 | 0.791414 | 2.00 | MAT histórico (1), revisado con Python |
| R1, 20 mm | 12.1470 | 0.848486 | 2.00 | MAT histórico (2), revisado con Python |
| R3, 50 mm | 37.68 | 0.901 | 2.00 | Captura de pantalla de MATLAB Online |
| R3, 50 mm, reproducción Python | 37.6784 | 0.900817 | 2.00 | Registro previo en README; no se volvió a ejecutar en esta actualización |

Los MAT históricos contienen datos numéricos de la simulación; no son datos experimentales. La revisión independiente recalcula la similitud desde las matrices de intensidad normalizada y localiza el máximo del barrido guardado. No recalcula la captura desde dichas imágenes (la normalización elimina la potencia absoluta). Cambian el tamaño y el propagador entre R1 y R3; no atribuir toda la diferencia a una sola variable.

## Prueba independiente de la propagación

`verificar_resultados.py` usa un campo sintético de fase aleatoria de 64 × 64, semilla 7, lambda 532 nm, dx = 20 mm/2048, distancia 0.6 m. Compara la convolución por FFT utilizada en R3/RFinal.1 con la suma discreta directa separable del núcleo de Fresnel, en una región de salida de 17 × 17 muestras. Umbral de verificación: error relativo < 1e-10. También verifica la identidad del producto interno del adjunto.

Ejecución realizada en Python durante esta actualización: error relativo FFT/suma directa 6.30e-16, error adjunto 7.86e-16. Pasa ambos umbrales. Es una verificación de la implementación discreta en un caso sintético, no una validación experimental del modelo ni una prueba de ejecución de MATLAB.

## Sensibilidad axial comprobada con datos históricos

| Caso | Similitud a 1.90 m | Similitud a 2.00 m | Similitud a 2.10 m | Planos muestreados con ≥95 % del pico |
|---|---:|---:|---:|---|
| R1, 6 mm | 0.749091 | 0.791414 | 0.736821 | 1.95, 2.00, 2.05 m |
| R1, 20 mm | 0.784576 | 0.848486 | 0.755211 | 1.95, 2.00, 2.05 m |

El umbral de 95 % es descriptivo, no criterio de Vitro. El paso de 5 cm limita la localización del máximo; no equivale a una incertidumbre experimental ni garantiza una precisión de 5 cm. Para obtener estos mismos indicadores de la versión final ejecutar el verificador con el MAT de RFinal.1. La sensibilidad angular, espectral y de posición del ojo no ha sido caracterizada.

## Entradas y fuentes de datos

- Enunciado del reto y guía del reporte final de F2005B: documentos proporcionados por la materia.
- STL del vidrio: conversión del CAD facilitado por Vitro; unidades mm. Geometría suministrada, no medición experimental de un prototipo holográfico.
- PNG de Vitro: imagen objetivo seleccionada por el equipo.
- Fresnel y óptica de Fourier: notas del curso C17 (Difracción) y C18 (Integral de Difracción).
- Método de fase: Gerchberg–Saxton, seguido de optimización con pupila; ver implementación en HOE_Final_R1.m.
- Ajuste cuadrático local, hipótesis de fase ideal y parámetros de diseño: decisiones del equipo.

## Limitaciones y siguiente validación

La base local debe apuntar al habitáculo; el STL aislado no certifica la orientación instalada. El signo normalFlip=-1 es una hipótesis de montaje. La propagación es escalar, paraxial y en aire. La fase de portadora oblicua se trata analíticamente; el mapa calculado no es una máscara directamente fabricable. La compensación de fase curva es cancelación algebraica por construcción. El ajuste geométrico no demuestra precisión de fase óptica. Si phaseStep > pi, se omite la predicción cuantitativa sin compensar por submuestreo. No se simulan interfaces del laminado, selectividad de Bragg, polarización ni eficiencia volumétrica. El 37.68 % es captura relativa del campo ideal, no eficiencia de un holograma real.

Para una aplicación física se recomienda verificar orientación y propiedades del laminado, contrastar la geometría del interferómetro de grabación con el frente de onda diseñado, fabricar o caracterizar una muestra y medir reconstrucción y eficiencia bajo condiciones reales.

## Lista de cierre del entregable

- [x] Código final, auxiliares, revisiones anteriores y README.
- [x] Ejemplo reproducible con datos sintéticos generados por código (pendiente de ejecución completa en MATLAB).
- [x] Verificación independiente de la convolución y métricas históricas.
- [x] Exportación de figuras, MAT y resumen prevista en RFinal.1.
- [ ] Adjuntar STL y PNG originales autorizados a la entrega privada o facilitar acceso al evaluador.
- [ ] Adjuntar MAT, resumen y figuras de la ejecución final de 50 mm; ejecutar las comprobaciones sobre ese MAT.
- [ ] Adjuntar el diseño del interferómetro del equipo y sus parámetros, si constituye parte de la solución. No se encontró en este repositorio.
- [ ] Confirmar el acceso del evaluador al repositorio privado; incluir enlace y commit en el reporte.
- [ ] Entregar el reporte PDF en Canvas, con integrantes, objetivos, ecuaciones, resultados, conclusiones y fuentes, conforme a la guía de la materia.
