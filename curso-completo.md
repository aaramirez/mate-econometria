# Econometría

> La estadística de los datos económicos: el modelo lineal con sus restricciones y errores de especificación, mínimos cuadrados generalizados, heterocedasticidad, autocorrelación, variables instrumentales, modelos dinámicos, ecuaciones simultáneas, cointegración, VAR y datos de panel.

Autor: Alexander A. Ramírez M.. Licencia: CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es). Sitio: https://aaramirez.github.io/mate-econometria/

---

# Tabla de contenido

*Los 12 capítulos con sus secciones y sus laboratorios.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-econometria/temario.html.

El material de Matemática está en proceso de curado: puede tener errores.

## Parte 1 · El modelo y sus supuestos

El modelo lineal leído con ojos de economista: qué se estima, qué se restringe y qué se especifica mal.

### 01. Naturaleza de la econometría: del modelo económico al modelo econométrico

Qué agrega la econometría a la teoría económica y a la estadística, y con qué datos trabaja.

- Un modelo económico, una relación exacta; un modelo econométrico, una relación con error
- Datos de corte transversal, series de tiempo y paneles
- Datos observacionales: correlación, causalidad y el problema de la identificación
- Notación y supuestos básicos del curso
- Instrumentos y métodos: alcances y limitaciones
- Historia: de la Sociedad Econométrica a la crítica de Lucas

**Laboratorios**

- Datos simulados de oferta y demanda: mira por qué la nube de precios y cantidades no traza ninguna de las dos curvas
- Correlación sin causa: agrega una variable oculta que mueve a dos series y mira aparecer una correlación fuerte que desaparece al controlarla
- Tres formas de datos: mira el mismo conjunto como corte transversal, como serie de tiempo y como panel cambiando la dimensión que se fija
- La crítica de Lucas: cambia la regla de política en una economía simulada y mira romperse la regresión estimada con la regla anterior

**Prácticas**

- Descarga una serie pública de precios y consumo (por ejemplo, de FRED con `pandas_datareader`) y grafícala en niveles y en logaritmos. Qué observar: qué relaciones parecen lineales en logaritmos y no en niveles

**La idea clave:** La econometría estima relaciones económicas con datos que nadie diseñó, y por eso cada supuesto se vigila.

### 02. El modelo lineal con k variables en econometría

Mínimos cuadrados ordinarios y máxima verosimilitud aplicados, e interpretados como elasticidades y efectos parciales.

- El modelo clásico en forma matricial (la teoría completa está en Modelos lineales)
- Mínimos cuadrados ordinarios y máxima verosimilitud: cuándo coinciden
- El teorema de Frisch-Waugh-Lovell: qué significa controlar por una variable (demostración)
- Formas funcionales: lineal, log-log, semilog y la lectura como elasticidad
- Intervalos de confianza y pruebas de hipótesis sobre los coeficientes
- Variables ficticias y efectos estacionales

**Laboratorios**

- Frisch-Waugh-Lovell en vivo: residualiza y por la otra variable y mira que la pendiente coincide con la del modelo completo
- Cambia la forma funcional y mira cómo cambia la lectura del coeficiente del precio
- Calculadora matricial paso a paso: mira X'X, su inversa y X'y producir los coeficientes de la demanda
- Variables ficticias: activa los trimestres y mira desplazarse el intercepto de cada estación; incluye los cuatro con constante y mira la multicolinealidad perfecta
- MCO y máxima verosimilitud: cambia la distribución del error de normal a t de Student y mira cuándo los dos estimadores dejan de coincidir

**Prácticas**

- Estima una demanda log-log con `statsmodels.formula.api.ols`. Qué observar: el coeficiente del logaritmo del precio es la elasticidad, y su intervalo dice si la demanda es elástica

**La idea clave:** Un coeficiente de regresión múltiple es el efecto de una variable después de quitarle lo que explican las demás.

### 03. Estimación con restricciones y errores de especificación

Imponer y contrastar restricciones lineales, y lo que cuesta omitir o sobrar variables.

- Mínimos cuadrados restringidos (deducción con multiplicadores de Lagrange)
- La prueba F de restricciones lineales
- Wald, razón de verosimilitudes y multiplicador de Lagrange: tres pruebas para lo mismo
- Sesgo por variable omitida (demostración)
- Variables irrelevantes: sin sesgo, con más varianza
- Forma funcional equivocada: la prueba RESET de Ramsey
- Cambio estructural: la prueba de Chow

**Laboratorios**

- Quita una variable correlacionada con otra y mira cómo se sesga el coeficiente que queda, con la fórmula del sesgo al lado
- Rendimientos constantes a escala en una Cobb-Douglas: impón la restricción y mira el estadístico F
- Wald, razón de verosimilitudes y multiplicador de Lagrange sobre la misma restricción: mueve el tamaño de muestra y mira el orden entre los tres estadísticos
- Prueba de Chow: arrastra la fecha del quiebre y mira el estadístico F subir cuando coincide con el cambio verdadero
- RESET: ajusta una recta a datos curvos y mira las potencias de los valores ajustados delatar la forma funcional

**Prácticas**

- Contrasta en R con `car::linearHypothesis` que la suma de dos elasticidades vale uno. Qué observar: que el F coincide con el que se obtiene comparando las sumas de cuadrados del modelo restringido y del libre

**La idea clave:** Omitir una variable relevante sesga; agregar una irrelevante solo cuesta precisión.

## Parte 2 · Cuando los errores no son esféricos

Errores con varianza distinta o correlacionados entre sí: cómo detectarlos y cómo estimar bien a pesar de ellos.

### 04. Matrices de covarianzas no escalares y mínimos cuadrados generalizados

El estimador de Aitken y su versión factible cuando la matriz de covarianzas no es σ²I.

- Qué falla en MCO cuando Var(ε) = σ²Ω: sigue insesgado pero deja de ser eficiente
- El estimador de mínimos cuadrados generalizados y el teorema de Aitken (demostración)
- MCG como MCO sobre datos transformados
- Mínimos cuadrados generalizados factibles
- Errores estándar equivocados: el peligro real de ignorar Ω

**Laboratorios**

- Simula errores con covarianza Ω que tú eliges y compara la dispersión de los estimadores MCO y MCG en mil muestras
- MCG como MCO transformado: aplica la transformación paso a paso a los datos y mira la nube de residuos volverse esférica
- MCG factibles en dos pasos: estima Ω con los residuos de MCO y compara su eficiencia con la de MCG ideal según el tamaño de la muestra
- Errores estándar equivocados: compara el error estándar que reporta MCO con la dispersión real del estimador en mil simulaciones con semilla

**Prácticas**

- Estima con `statsmodels.GLS` un modelo con Ω conocida y compáralo con OLS. Qué observar: los coeficientes se parecen, los errores estándar no

**La idea clave:** Si se conoce la forma del error, se transforman los datos hasta que el error sea esférico y se aplica MCO.

### 05. Heterocedasticidad: pruebas y remedios

Errores cuya varianza cambia con las variables: cómo se detectan y cómo se corrigen los errores estándar.

- Causas habituales: escala, agregación y aprendizaje
- Pruebas de Goldfeld-Quandt, Breusch-Pagan, Glejser y White
- Mínimos cuadrados ponderados
- Errores estándar robustos de White (deducción del estimador sándwich)
- Qué hacer en la práctica: robustos siempre, ponderar cuando se conoce la forma

**Laboratorios**

- Ensancha la varianza con el ingreso y mira el abanico de residuos, el estadístico de Breusch-Pagan y la cobertura de los intervalos ingenuos
- Mínimos cuadrados ponderados: elige los pesos y mira la recta y su error estándar; con los pesos correctos, el error estándar es el menor
- El estimador sándwich armado paso a paso, pan, relleno y pan, con el error estándar robusto al lado del ingenuo
- Juego de detección: mira cinco gráficos de residuos, predice cuáles son heterocedásticos y compruébalo con las pruebas de White y de Goldfeld-Quandt

**Prácticas**

- Aplica `het_breuschpagan` y `het_white` de `statsmodels` a una regresión de gasto contra ingreso, y reestima con `cov_type='HC3'`. Qué observar: cuánto cambian los errores estándar y si cambia alguna conclusión

**La idea clave:** La heterocedasticidad no sesga los coeficientes: sesga la medida de su incertidumbre.

### 06. Autocorrelación de los errores

Errores que se arrastran de un período a otro: pruebas de Durbin-Watson y Breusch-Godfrey y estimación de Cochrane-Orcutt.

- Naturaleza y causas: inercia, variables omitidas y especificación dinámica
- Errores AR(1) y su matriz de covarianzas
- La prueba de Durbin-Watson y su zona de indecisión
- La prueba de Breusch-Godfrey
- Estimación de Cochrane-Orcutt y de Prais-Winsten
- Errores estándar de Newey-West

**Laboratorios**

- Mueve ρ del error AR(1) y mira los residuos ondular, el estadístico de Durbin-Watson alejarse de 2 y la cobertura de los intervalos caer
- Cochrane-Orcutt paso a paso: mira converger la estimación de ρ
- Zona de indecisión: mueve el estadístico de Durbin-Watson y mira dónde cae frente a dL y dU para distintos n y k
- Breusch-Godfrey frente a Durbin-Watson: agrega la dependiente rezagada como regresor y mira cuál de las dos pruebas sigue sirviendo
- Newey-West: mueve el número de rezagos del núcleo y mira cambiar el error estándar de la pendiente

**Prácticas**

- En R, aplica `lmtest::dwtest` y `lmtest::bgtest` a una regresión con series anuales y reestima con `sandwich::NeweyWest`. Qué observar: qué rezago elige la prueba y cuánto crecen los errores estándar

**La idea clave:** En series de tiempo, un residuo que se parece al anterior avisa de un error en el modelo antes que en el estimador.

## Parte 3 · Endogeneidad y dinámica

Variables explicativas correlacionadas con el error y relaciones que tardan en producirse.

### 07. Endogeneidad y el método de variables instrumentales

Cuando una variable explicativa está correlacionada con el error, MCO se sesga: los instrumentos lo arreglan.

- Tres fuentes de endogeneidad: errores de medida, simultaneidad y variables omitidas
- Inconsistencia de MCO (demostración)
- Qué es un instrumento: relevancia y exogeneidad
- El estimador de variables instrumentales y mínimos cuadrados en dos etapas para una ecuación
- Instrumentos débiles y la regla del F mayor que 10
- Prueba de Hausman de endogeneidad y prueba de Sargan de sobreidentificación
- El método generalizado de momentos como marco común

**Laboratorios**

- Mueve la correlación entre el regresor y el error y mira el sesgo de MCO frente a la estimación por instrumentos
- Debilita el instrumento y mira cómo la distribución del estimador IV se ensancha y se sesga
- Dos etapas animadas: primera etapa, valores ajustados y segunda etapa, con la pendiente final al lado de la de MCO
- Prueba de Hausman: vuelve exógeno o endógeno el regresor y mira el estadístico comparar MCO con variables instrumentales
- Contraejemplo: viola poco a poco la exogeneidad del instrumento y mira el estimador IV sesgarse más que MCO

**Prácticas**

- Con `linearmodels.iv.IV2SLS` en Python, estima los rendimientos de la educación con un instrumento de un conjunto público (por ejemplo, el de Card en `wooldridge`). Qué observar: el F de la primera etapa y la diferencia con MCO

**La idea clave:** Un instrumento mueve la variable explicativa sin tocar el error, y esa variación limpia es la que identifica el efecto.

### 08. Modelos dinámicos: rezagos distribuidos, expectativas y ajuste parcial

Efectos que se reparten en el tiempo y las especificaciones que los vuelven estimables.

- El papel del tiempo y de los rezagos en economía
- Rezagos distribuidos finitos: multiplicadores de impacto, intermedios y de largo plazo
- Rezagos de Koyck y polinomiales de Almon
- El modelo de expectativas adaptativas
- El modelo de ajuste parcial
- Dependiente rezagada con errores autocorrelacionados: por qué MCO es inconsistente y la h de Durbin
- Estimar con variables instrumentales

**Laboratorios**

- Mueve λ en la transformación de Koyck y mira el perfil de los pesos de los rezagos y el multiplicador de largo plazo
- Simula un modelo de ajuste parcial y mira la variable acercarse a su nivel deseado
- Rezagos de Almon: elige el grado del polinomio y mira la forma que impone a los pesos frente a los rezagos estimados libres
- Expectativas adaptativas: mueve el coeficiente de ajuste y mira la expectativa perseguir una serie que cambia de nivel
- Dependiente rezagada con error AR(1): simula con semilla y mira el sesgo de MCO que no desaparece al crecer la muestra, con la h de Durbin al lado

**Prácticas**

- Estima en `statsmodels` un modelo autorregresivo con rezagos distribuidos (ARDL) sobre consumo e ingreso. Qué observar: el multiplicador de largo plazo calculado a partir de los coeficientes

**La idea clave:** Una dependiente rezagada resume en un solo coeficiente una cola infinita de efectos pasados.

### 09. Modelos de ecuaciones simultáneas

Sistemas en los que las variables se determinan unas a otras: identificación y estimación.

- El problema de la simultaneidad: oferta y demanda
- Forma estructural y forma reducida
- El problema de la identificación
- Condiciones de orden y de rango (demostración de la de rango)
- Mínimos cuadrados indirectos
- Mínimos cuadrados en dos etapas en un sistema
- Estimación de sistema completo: tres etapas y máxima verosimilitud con información limitada

**Laboratorios**

- Desplaza la oferta con una variable exógena y mira cómo los equilibrios trazan la curva de demanda
- Marca qué variables excluye cada ecuación y mira si la condición de rango se cumple
- Forma reducida: mueve los coeficientes estructurales y mira recalcularse los de la forma reducida; vuelve atrás con mínimos cuadrados indirectos cuando la ecuación está exactamente identificada
- Sesgo de simultaneidad: compara la pendiente de la demanda estimada por MCO y por dos etapas en mil mercados simulados

**Prácticas**

- Estima con `linearmodels.system.IV3SLS` un sistema de oferta y demanda simulado con parámetros conocidos. Qué observar: que MCO ecuación por ecuación se sesga y tres etapas recupera los parámetros

**La idea clave:** Una ecuación de un sistema se identifica por las variables que excluye y que las otras sí incluyen.

## Parte 4 · Series no estacionarias y paneles

Relaciones de largo plazo entre series que crecen, y datos que siguen a muchas unidades en el tiempo.

### 10. Regresión espuria, cointegración y corrección de errores

Dos series que crecen sin relación parecen relacionadas; dos que comparten tendencia lo están de verdad.

- La regresión espuria de Granger y Newbold (los procesos integrados y la prueba de raíz unitaria están en Series de tiempo)
- Cointegración para dos variables: una combinación lineal estacionaria
- El procedimiento de Engle-Granger
- El teorema de representación de Granger y el mecanismo de corrección de errores
- Relación de largo plazo y dinámica de corto plazo

**Laboratorios**

- Genera dos paseos aleatorios independientes y mira cómo la regresión entre ellos da un R² alto y un t significativo
- Dos series cointegradas: mueve la velocidad de ajuste y mira el residuo volver a cero
- Engle-Granger paso a paso: regresión de largo plazo, residuo, prueba de raíz unitaria con valores críticos ajustados y veredicto
- Juego de predicción: mira pares de series, apuesta si están cointegradas y compruébalo con su residuo
- Largo y corto plazo: mueve la elasticidad de impacto y la de largo plazo y mira la trayectoria de la demanda tras un cambio permanente del precio

**Prácticas**

- Aplica `statsmodels.tsa.stattools.coint` a dos series de precios relacionadas. Qué observar: el valor p y si el residuo de la regresión parece estacionario

**La idea clave:** Series no estacionarias pueden tener una relación estable: lo estacionario es la distancia entre ellas.

### 11. Vectores autorregresivos, VECM y el método de Johansen

Generalización a n variables: cuántas relaciones de cointegración hay y cómo se estiman.

- El modelo VAR: estimación ecuación por ecuación
- Causalidad en el sentido de Granger
- Funciones de impulso-respuesta y descomposición de la varianza
- Del VAR en niveles al modelo de corrección de errores vectorial
- El rango de cointegración
- El método de Johansen: pruebas de la traza y del máximo valor propio

**Laboratorios**

- Aplica un choque a una variable de un VAR y mira la respuesta de las demás en el tiempo
- Tres series con una o dos relaciones de cointegración: mira cómo cambian los valores propios de Johansen
- Causalidad de Granger: activa y desactiva los rezagos cruzados de un VAR simulado y mira la prueba F detectar la dirección
- Descomposición de la varianza: cambia el orden de las variables en la factorización de Cholesky y mira cambiar el reparto
- Del VAR al VECM: elige los vectores de ajuste y de cointegración y mira armarse la matriz de largo plazo Π = αβ' y su rango

**Prácticas**

- En R, aplica `urca::ca.jo` a tres tasas de interés de distinto plazo. Qué observar: cuántos vectores de cointegración acepta la prueba y qué combinación de tasas representa cada uno

**La idea clave:** El rango de la matriz de largo plazo cuenta las relaciones de equilibrio entre las series.

### 12. Datos de panel: efectos fijos y aleatorios

Muchas unidades observadas varios años: controlar lo que no se ve pero no cambia.

- Estructura de un panel y el modelo agrupado
- El efecto individual no observado
- Efectos fijos: la transformación intra-grupos y las primeras diferencias
- Efectos aleatorios como mínimos cuadrados generalizados
- La prueba de Hausman para elegir entre ambos
- Diferencias en diferencias
- Errores estándar agrupados

**Laboratorios**

- Cinco unidades con interceptos distintos: mira cómo el modelo agrupado da la pendiente equivocada y efectos fijos la corrige
- Intra-grupos y primeras diferencias: aplica cada transformación a los datos y mira desaparecer los interceptos individuales
- Diferencias en diferencias: mueve el efecto del tratamiento y la tendencia común; luego rompe las tendencias paralelas y mira sesgarse el estimador
- Errores estándar agrupados: sube la correlación dentro de los grupos y mira cuánto se quedan cortos los errores estándar ingenuos
- Hausman en panel: correlaciona el efecto individual con el regresor y mira separarse efectos fijos y aleatorios

**Prácticas**

- Con `linearmodels.panel` estima un panel público de salarios (por ejemplo, `wagepan` de `wooldridge`) con efectos fijos y aleatorios y aplica la prueba de Hausman. Qué observar: qué coeficientes cambian más entre ambos

**La idea clave:** Seguir a la misma unidad en el tiempo permite borrar todo lo que de ella no cambia.
