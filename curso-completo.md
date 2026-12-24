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
- Zona de indecisión: mueve el estadístico de Durbin-Watson y mira dónde cae frente a dL y dU para distintos n y k
- Breusch-Godfrey frente a Durbin-Watson: agrega la dependiente rezagada como regresor y mira cuál de las dos pruebas sigue sirviendo
- Cochrane-Orcutt paso a paso: mira converger la estimación de ρ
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
- Dos etapas animadas: primera etapa, valores ajustados y segunda etapa, con la pendiente final al lado de la de MCO
- Debilita el instrumento y mira cómo la distribución del estimador IV se ensancha y se sesga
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
- Rezagos de Almon: elige el grado del polinomio y mira la forma que impone a los pesos frente a los rezagos estimados libres
- Expectativas adaptativas: mueve el coeficiente de ajuste y mira la expectativa perseguir una serie que cambia de nivel
- Simula un modelo de ajuste parcial y mira la variable acercarse a su nivel deseado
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

- Causalidad de Granger: activa y desactiva los rezagos cruzados de un VAR simulado y mira la prueba F detectar la dirección
- Aplica un choque a una variable de un VAR y mira la respuesta de las demás en el tiempo
- Descomposición de la varianza: cambia el orden de las variables en la factorización de Cholesky y mira cambiar el reparto
- Del VAR al VECM: elige los vectores de ajuste y de cointegración y mira armarse la matriz de largo plazo Π = αβ' y su rango
- Tres series con una o dos relaciones de cointegración: mira cómo cambian los valores propios de Johansen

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
- Hausman en panel: correlaciona el efecto individual con el regresor y mira separarse efectos fijos y aleatorios
- Diferencias en diferencias: mueve el efecto del tratamiento y la tendencia común; luego rompe las tendencias paralelas y mira sesgarse el estimador
- Errores estándar agrupados: sube la correlación dentro de los grupos y mira cuánto se quedan cortos los errores estándar ingenuos

**Prácticas**

- Con `linearmodels.panel` estima un panel público de salarios (por ejemplo, `wagepan` de `wooldridge`) con efectos fijos y aleatorios y aplica la prueba de Hausman. Qué observar: qué coeficientes cambian más entre ambos

**La idea clave:** Seguir a la misma unidad en el tiempo permite borrar todo lo que de ella no cambia.

---

# Naturaleza de la econometría: del modelo económico al modelo econométrico

*La teoría dice que la demanda de café baja cuando sube el precio, pero la regresión de los 120 trimestres del mercado nacional da una pendiente de +0,300: la demanda parece subir con el precio. No es un error de cálculo: es el ingreso, que sube con los años y arrastra al precio y al consumo. En el mercado semanal de La Capital pasa algo peor: la pendiente es −0,345, que no es la demanda (−0,90) ni la oferta (+0,60) sino un promedio de las dos. El capítulo demuestra por qué ocurre, explica qué es identificar una relación y presenta el mapa de supuestos que recorre el curso. Los datos son ficticios.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html.

El material de Matemática está en proceso de curado: puede tener errores.

Este curso empieza donde terminan dos libros: **Modelos lineales** (mínimos cuadrados, el teorema de Gauss-Markov, las pruebas t y F) y **Series de tiempo** (estacionariedad, procesos **ARIMA**, *autoregressive integrated moving average*, autorregresivos integrados de media móvil, y raíces unitarias). Aquí no se repiten: se usan para una pregunta distinta. **Econometría** (*econometrics*) es el conjunto de técnicas que combinan la teoría económica, las matemáticas y la estadística para estimar relaciones entre variables económicas y contrastar hipótesis sobre ellas, con datos que nadie diseñó.

> **Imagínalo así.** Una astrónoma puede observar los planetas con toda la precisión que quiera, pero no puede moverlos para ver qué pasa. Un químico, en cambio, prepara dos tubos que difieren en una sola cosa. La economía se parece a la astronomía: casi nunca se puede subir el precio del café a la mitad de los consumidores «al azar» para comparar. Los datos llegan como llegan, con todo mezclado. La econometría es el oficio de separar lo mezclado con supuestos explícitos, y por eso cada capítulo del curso es una forma de vigilar un supuesto.

El hilo del curso es **el mercado del café de un país inventado**, el mismo de *Análisis multivariante* y *Series de tiempo*: unos 20 millones de habitantes, tres regiones (Norte cálido y seco, Centro rico con La Capital, Sur fresco y lluvioso) y una moneda, el peso. **Todo es ficticio**: ningún dato del curso, salvo los que se dicen públicos, describe a un país o a una empresa reales. Seis tablas, publicadas con el módulo `eco.py`, lo recorren. Una función de demanda que empieza como una regresión simple termina, doce capítulos después, como un sistema de oferta y demanda con cointegración.

*Diagrama: **El ciclo del trabajo econométrico.** Seis pasos, con el café de los 120 trimestres como ejemplo: la teoría da los signos esperados, el modelo agrega un error, los datos fijan lo que se puede estimar, la estimación da $\hat\beta_1=-0{,}393$ (cap. 2), el diagnóstico encuentra un estadístico de **Durbin-Watson** (*Durbin-Watson statistic*, que mide si el error de un trimestre arrastra al del siguiente) de $1{,}02$ (algo falta, cap. 6) y el uso final es predecir, contrastar o decidir. La flecha de vuelta, del diagnóstico al modelo, es la que recorre el curso.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html#01-diagrama-1))

## Un modelo económico, una relación exacta; un modelo econométrico, una relación con error

La teoría económica habla en relaciones exactas. La **ley de la demanda** dice que, con todo lo demás igual, la cantidad demandada baja cuando sube el precio, y se escribe como una función, por ejemplo $q=a-bp$: a cada precio le corresponde una cantidad, y solo una. Esa relación es un **modelo económico** (*economic model*). Es útil porque fija las variables que importan y el signo de cada efecto (la teoría dice $b>0$, y que el ingreso tiene signo positivo en un bien normal). No dice cuánto vale $b$ ni cómo se aleja un dato real de la recta.

Los datos no son exactos. En la encuesta de 600 hogares de 2024, el gasto mensual en café contra el ingreso da una nube. La recta de mínimos cuadrados es $\text{gasto}=9{,}347+0{,}003795\,\text{ingreso}$, con $R^2=0{,}392$: 1 000 pesos más de ingreso al mes se asocian con unos 3,80 pesos más de gasto. Un hogar con 2 000 pesos de ingreso «debería» gastar $16{,}94$; los que hay gastan más y menos.

**Definición 1.1** (modelo econométrico). Un **modelo econométrico** (*econometric model*) es un modelo económico al que se le agrega un **error** (*error term* o *disturbance*) $\varepsilon$ con una distribución de probabilidad. En su forma más simple, $y=f(x;\beta)+\varepsilon$: la variable que se explica $y$ es una función de las explicativas $x$ y de parámetros $\beta$ por estimar, más un error que recoge lo que el modelo no explica.

El error no es una excusa: es lo que permite aplicar estadística. Reúne cuatro cosas: las **variables omitidas** (el gusto de cada hogar por el café), los **errores de medida** (el gasto declarado no es el verdadero), el **azar** de la conducta humana y una **forma funcional** imperfecta (una recta donde la relación es curva). Cada una rompe un supuesto distinto, y de ahí sale la estructura del curso.

*Diagrama: **Una relación exacta y una relación con error.** A la izquierda, el modelo económico: una recta que asigna un gasto a cada ingreso. A la derecha, los 600 hogares de la encuesta alrededor de esa recta, con el error $\varepsilon$ de un hogar marcado como la distancia vertical a la recta. La recta es la misma; lo que cambia es que ahora se admite que ningún hogar cae justo sobre ella.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html#01-diagrama-2))

La econometría une tres cosas que por separado no bastan. La **teoría económica** dice qué variables y qué signos, pero no cuánto valen los parámetros. Las **matemáticas** dan el lenguaje (matrices, probabilidad). La **estadística** da la estimación y la inferencia, pero no sabe que un precio y una cantidad se determinan a la vez, ni que el ingreso de un país crece con los años. La econometría agrega eso: **conocimiento de cómo se generan los datos económicos**.

En el café, el modelo de partida es

$$
q_t=\beta_0+\beta_1\,p_t+\beta_2\,y_t+\varepsilon_t,\tag{1.1}
$$

con $q_t$ el logaritmo del consumo por persona en el trimestre $t$, $p_t$ el del precio y $y_t$ el del ingreso. Con logaritmos, $\beta_1$ y $\beta_2$ son elasticidades (el capítulo 2 lo demuestra). La teoría dice $\beta_1<0$ y $\beta_2>0$; los datos dirán cuánto. El capítulo 2 estima este modelo, el 3 lo restringe y diagnostica, y los demás lo van rehaciendo a medida que falla.

## Datos de corte transversal, series de tiempo y paneles

Antes de estimar, hay que saber cómo se ordenaron los datos, porque cada orden trae sus propios problemas.

**Definición 1.2** (las tres formas de datos). Un **corte transversal** (*cross-section*) observa muchas unidades (hogares, empresas, provincias) en un solo momento. Una **serie de tiempo** (*time series*) observa una unidad en muchos momentos. Un **panel** (*panel data* o *longitudinal data*) observa las mismas $N$ unidades en $T$ momentos: $N\times T$ observaciones. Un panel con las mismas unidades se llama **balanceado**; si cada momento trae unidades distintas, es un corte repetido.

Las tres son rebanadas del mismo cubo de unidades por tiempo por variables.

*Diagrama: **El cubo de los datos.** Las tres dimensiones son las unidades, el tiempo y las variables. El corte transversal fija el momento (la encuesta de 600 hogares de 2024), la serie de tiempo fija la unidad (los 120 trimestres del mercado nacional, 1995T1 a 2024T4) y el panel no fija ninguna (24 provincias durante 15 años, 360 observaciones).* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html#01-diagrama-3))

Las tablas del curso son un ejemplo de cada una, y en cada caso la forma de los datos anticipa el problema que domina el capítulo en que se usa:

| tabla | forma | tamaño | problema típico | capítulo |
|---|---|---|---|---|
| `hogares` | corte transversal | 600 hogares, 2024 | la varianza del error crece con el ingreso (heterocedasticidad, *heteroskedasticity*) | 4 y 5 |
| `empresas` | corte transversal | 150 tostadoras, 2024 | restricciones sobre los parámetros (rendimientos a escala) | 3 |
| `trimestral` | serie de tiempo | 120 trimestres, 1995 a 2024 | errores que arrastran de un trimestre a otro y series que crecen | 6, 8 y 10 |
| `semanal` | serie de tiempo | 312 semanas, 2019 a 2024 | oferta y demanda se determinan a la vez | 7 y 9 |
| `tasas` | serie de tiempo | 300 meses, 2000 a 2024 | relaciones de largo plazo entre tasas | 10 y 11 |
| `provincias` | panel | 24 provincias × 15 años | un efecto propio de cada provincia que no se ve | 12 |

Tres advertencias valen para las tres formas. Casi todo está **medido con error** y **agregado**: el consumo por persona de un trimestre es un promedio nacional, no el de nadie. Las magnitudes en dinero se **deflactan**: el precio y el ingreso del curso están en pesos de 2024, porque un peso de 1995 y uno de 2024 no son comparables. Y la **frecuencia** importa: el café se toma más en los trimestres fríos (el consumo medio es $1{,}183$ kg por persona en el primero, $1{,}131$ en el segundo, $1{,}114$ en el tercero y $1{,}188$ en el cuarto), y una regresión trimestral que lo ignora mezcla estación con efecto del precio.

> **Laboratorio interactivo: Tres formas de datos: el mismo conjunto como corte transversal, como serie de tiempo y como panel**
>
> Con el panel de 24 provincias y 15 años (2010 a 2024), eliges qué se fija. Si fijas un año, ves un corte transversal de 24 observaciones; si fijas una provincia, una serie de 15; si no fijas nada, el panel entero de 360, mirado como una matriz de unidades por años. La recta cambia con la porción que miras. ¿Qué pendiente da cada año? ¿Y cada provincia? ¿Cuánto se parece la del panel agrupado a la de efectos fijos?
>
> El mismo conjunto de datos, 24 provincias observadas durante 15 años (2010–2024), mirado según la dimensión que se fije. Cada punto es una provincia en un año: ingreso por persona al mes (pesos) y consumo de café (kg por persona al año). Las celdas fuera de la porción se dibujan tenues. Datos ficticios.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html#01-lab-3

## Datos observacionales: correlación, causalidad y el problema de la identificación

Un **experimento** asigna el «tratamiento» al azar: si el precio del café se fijara por sorteo en cada tienda, la diferencia de consumo entre tiendas sería efecto del precio, porque el sorteo es independiente de todo lo demás ([Diseño de experimentos](https://aaramirez.github.io/mate-diseno-de-experimentos/01-metodo-experimental.html) lo desarrolla). Los datos económicos casi siempre son **observacionales** (*observational data*): los precios los fijan las empresas, los gobiernos y los mercados por razones que también mueven el consumo. Esas razones son el problema. Dos formas clásicas de confundir correlación con causalidad se demuestran aquí.

### Primera forma: una causa común

**Proposición 1.3** (la correlación de dos efectos de una misma causa). Sean $U$, $e_1$ y $e_2$ variables aleatorias de media cero, con varianza finita y no correlacionadas entre sí, y sean

$$
X=b_XU+e_1,\qquad Y=b_YU+e_2.\tag{1.2}
$$

Entonces $\operatorname{Cov}(X,Y)=b_Xb_Y\operatorname{Var}(U)$. Además, la pendiente de la regresión de $Y$ sobre $X$ es $b_Xb_Y\operatorname{Var}(U)\big/\bigl(b_X^2\operatorname{Var}(U)+\operatorname{Var}(e_1)\bigr)$, distinta de cero aunque $X$ no tiene ningún efecto sobre $Y$.

**Demostración · [Proposición 1.3](https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html#eco01-causa).** Como las medias son cero, $\operatorname{Cov}(X,Y)=E[XY]=E[(b_XU+e_1)(b_YU+e_2)]$. Al desarrollar el producto,

$$
E[XY]=b_Xb_YE[U^2]+b_XE[Ue_2]+b_YE[e_1U]+E[e_1e_2].
$$

Los tres últimos términos son covarianzas entre variables no correlacionadas, es decir, cero, y $E[U^2]=\operatorname{Var}(U)$. Luego $\operatorname{Cov}(X,Y)=b_Xb_Y\operatorname{Var}(U)$. Por el mismo argumento, $\operatorname{Var}(X)=b_X^2\operatorname{Var}(U)+\operatorname{Var}(e_1)$, y la pendiente de la regresión simple de $Y$ sobre $X$ es $\operatorname{Cov}(X,Y)/\operatorname{Var}(X)$. $\blacksquare$

∎

Basta que $U$ mueva a las dos en el mismo sentido ($b_Xb_Y>0$) para que aparezca una correlación positiva sin que $X$ cause nada. Se arregla **controlando** por $U$: si se observa y se incluye, el coeficiente de $X$ vuelve a cero, porque al quitar de cada variable lo que explica $U$ quedan $e_1$ y $e_2$, no correlacionadas (el capítulo 2 lo demuestra: teorema de Frisch-Waugh-Lovell).

*Diagrama: **El grafo de la causa común.** $U$ mueve a $X$ con $b_X$ y a $Y$ con $b_Y$; no hay flecha de $X$ a $Y$, pero la covarianza es $b_Xb_Y\operatorname{Var}(U)$. A la derecha, al fijar $U$ (controlarla) los dos caminos se cierran. El ejemplo del café es exacto: $U$ es el ingreso, $X$ el precio y $Y$ el consumo.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html#01-diagrama-5))

La tabla trimestral lo muestra. En los 120 trimestres, el ingreso por persona crece un $77{,}2\,\%$ (de 1 400 a 2 480,8 pesos) y el precio un $33{,}5\,\%$ (de 6,00 a 8,013); la correlación de sus logaritmos es $0{,}744$. La regresión simple del logaritmo del consumo sobre el del precio da una pendiente de **$+0{,}300$** (**error estándar**, *standard error*, la desviación típica con que se estima la pendiente: $0{,}050$; $R^2=0{,}234$). Con el ingreso, la pendiente del precio pasa a **$-0{,}165$**, y con los trimestres además, a **$-0{,}393$** (el modelo del capítulo 2). La correlación del precio con el consumo es $+0{,}484$ en bruto y $-0{,}303$ después de quitar al ingreso de las dos.

*Diagrama: **La demanda que parece subir.** Los 120 trimestres, logaritmo del consumo contra logaritmo del precio, con el color de cada década. La recta de mínimos cuadrados sube ($+0{,}300$) porque las décadas se apilan hacia arriba y a la derecha: el ingreso de cada época arrastra a las dos variables. La pendiente de la demanda verdadera, con el ingreso fijo, es negativa.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html#01-diagrama-6))

> **Laboratorio interactivo: Correlación sin causa: agrega una variable oculta que mueve a dos series y mira aparecer una correlación fuerte que desaparece al controlarla**
>
> Simulas $X=b_XU+e_1$ y $Y=b_YU+e_2$ con 200 observaciones (semilla 2026) y mueves cuánto empuja $U$ a cada una. Sin controlar, la pendiente de $Y$ sobre $X$ sale como dice la proposición; al controlar por $U$, cae a cero. Antes de revelar, apuesta qué pasa. Luego cambias a los datos del café y controlas por el ingreso y por los trimestres: la pendiente pasa de $+0{,}300$ a $-0{,}393$. ¿Qué pasa si $b_X$ y $b_Y$ tienen signos opuestos?
>
> Simulado: X = b_XU + e_1 y Y = b_YU + e_2, con U, e_1 y e_2 normales independientes de varianza 1 y 200 observaciones (semilla 2026); X no mueve a Y en ningún sentido. Café: el logaritmo del consumo contra el del precio en los 120 trimestres; «controlar» es restar de las dos variables lo que explican las de control (así se calcula el efecto de una variable «dejando fijas» las otras: lo demuestra el capítulo 2).
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html#01-lab-2

### Segunda forma: la simultaneidad

La segunda forma es peor, porque aquí no hay una variable que olvidamos: **dos relaciones** generan los mismos datos. En un mercado, el precio y la cantidad que se observan son el cruce de una oferta y una demanda que se mueven. La regresión de la cantidad sobre el precio estima una mezcla.

Sean, con precio $p$ y cantidad $q$ en logaritmos medidos desde su nivel medio,

$$
\text{demanda: } q=d+\delta\,p,\qquad \text{oferta: } q=s+\sigma\,p,\qquad \delta<0<\sigma,\tag{1.3}
$$

donde $d$ y $s$ son todo lo que desplaza cada curva (el clima, el ingreso, el azar) con varianzas $V_d$ y $V_s$ y covarianza $c$. Lo que se observa es el equilibrio, el cruce de las dos curvas.

**Proposición 1.4** (la regresión sobre equilibrios es un promedio de las dos pendientes). En el sistema [(1.3)](https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html#eq:eco01-sistema), si $\operatorname{Var}(d)=V_d$, $\operatorname{Var}(s)=V_s$ y $\operatorname{Cov}(d,s)=c$, con $V_d>c$ y $V_s>c$, la pendiente de la regresión de $q$ sobre $p$ en los equilibrios es

$$
b=\frac{\sigma\,(V_d-c)+\delta\,(V_s-c)}{(V_d-c)+(V_s-c)},\tag{1.4}
$$

un promedio ponderado de $\sigma$ y $\delta$ con pesos positivos. Con choques independientes ($c=0$), $b=\dfrac{\sigma V_d+\delta V_s}{V_d+V_s}$: la oferta pesa tanto como se mueve la demanda.

**Demostración · [Proposición 1.4](https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html#eco01-equilibrio).** Igualando las dos curvas, $d+\delta p=s+\sigma p$, de donde $p=(d-s)/(\sigma-\delta)$ y, sustituyendo en la demanda, $q=d+\delta p=(\sigma d-\delta s)/(\sigma-\delta)$. La pendiente de la regresión por mínimos cuadrados ordinarios (MCO, *ordinary least squares*) es $\operatorname{Cov}(p,q)/\operatorname{Var}(p)$, y el factor $(\sigma-\delta)^{-2}$ aparece en ambas y se cancela:

$$
b=\frac{\operatorname{Cov}(d-s,\ \sigma d-\delta s)}{\operatorname{Var}(d-s)}.
$$

El numerador es $\sigma V_d-\delta c-\sigma c+\delta V_s=\sigma(V_d-c)+\delta(V_s-c)$. El denominador es $V_d+V_s-2c=(V_d-c)+(V_s-c)$. Como $V_d>c$ y $V_s>c$, los dos pesos son positivos y suman uno al dividir. $\blacksquare$

∎

Si se mueve sobre todo la **demanda** (grande $V_d$), los equilibrios recorren la **oferta**, que se queda quieta, y la nube dibuja $\sigma$; si se mueve la oferta, dibuja la demanda; con las dos moviéndose sale algo intermedio. En el mercado semanal de La Capital la regresión simple de $\log q$ sobre $\log p$ da **$-0{,}345$** ($R^2=0{,}379$): ni la demanda verdadera ($-0{,}90$) ni la oferta ($+0{,}60$). Los desplazadores tienen varianzas $V_d=0{,}01470$ y $V_s=0{,}03178$ y covarianza $c=-0{,}00963$ (el clima de los dos lados se mueve en estaciones contrarias), y la fórmula da $(0{,}60\cdot0{,}02433-0{,}90\cdot0{,}04141)/0{,}06574=-0{,}345$ exacto.

*Diagrama: **La nube de equilibrios.** Los 312 equilibrios semanales, con las tres rectas por el punto medio: la demanda verdadera ($-0{,}90$), la oferta verdadera ($+0{,}60$) y la recta de mínimos cuadrados ($-0{,}345$), que no coincide con ninguna. Cada punto es el cruce de una oferta y una demanda que esa semana estaban en otro lugar.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html#01-diagrama-4))

> **Laboratorio interactivo: Datos simulados de oferta y demanda: mira por qué la nube de precios y cantidades no traza ninguna de las dos curvas**
>
> Simulas 150 semanas de un mercado con una demanda y una oferta cuyas pendientes tú eliges y cuyos desplazamientos aleatorios también (semilla 2026). Antes de revelar, apuesta qué recta aparecerá. Con «Solo se mueve la demanda» la nube traza la oferta, y con «Solo se mueve la oferta», la demanda. ¿Qué pasa con la recta si se mueven por igual? ¿Y si la oferta es vertical (σ muy chico) o casi horizontal?
>
> Cada semana la demanda se desplaza por un choque d y la oferta por un choque s (normales con la dispersión de los deslizadores): la demanda es q = d + δp y la oferta q = s + σp, con p y q en logaritmos y medidos desde su nivel medio. Solo se observa el cruce de las dos curvas. Con semilla 2026 y 150 semanas.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html#01-lab-1

### Identificar: encontrar la variación que separa

Un parámetro está **identificado** (*identified*) cuando cada valor posible produce una distribución distinta de lo observable; si dos valores producen la misma, ningún dato, por grande que sea la muestra, los distingue. La **identificación** (*identification*) es una propiedad del modelo y de la variación de los datos, no del método de estimación.

**Proposición 1.5** (la nube de equilibrios no identifica las curvas). En el sistema [(1.3)](https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html#eq:eco01-sistema) con $d$ y $s$ independientes y de media cero, lo que se observa del par $(p,q)$ (si es normal) se resume en tres números: $\operatorname{Var}(p)$, $\operatorname{Cov}(p,q)$ y $\operatorname{Var}(q)$. Los parámetros son cuatro: $\delta$, $\sigma$, $V_d$ y $V_s$. Hay, por lo tanto, infinitas estructuras con los mismos momentos.

**Demostración · [Proposición 1.5](https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html#eco01-identificacion).** De $p=(d-s)/(\sigma-\delta)$ y $q=(\sigma d-\delta s)/(\sigma-\delta)$ salen, con $D=(\sigma-\delta)^2$,

$$
\operatorname{Var}(p)=\frac{V_d+V_s}{D},\quad \operatorname{Cov}(p,q)=\frac{\sigma V_d+\delta V_s}{D},\quad \operatorname{Var}(q)=\frac{\sigma^2V_d+\delta^2V_s}{D}.
$$

Son tres ecuaciones para cuatro incógnitas. Un ejemplo explícito: con $\delta=-0{,}90$, $\sigma=0{,}60$ y $V_d=V_s=0{,}01$ los tres momentos valen $0{,}008889$, $-0{,}001333$ y $0{,}005200$. Una segunda estructura con $\delta=-0{,}70$, $\sigma=0{,}8727$, $V_d=0{,}00769$ y $V_s=0{,}01430$ da **exactamente** los mismos tres números (se comprueba sustituyendo). La primera tiene una demanda más elástica y una oferta más rígida; la segunda, al revés; los datos no las distinguen. $\blacksquare$

∎

La salida es **información de fuera de la nube**: algo que mueva una curva y deje quieta a la otra. En el mercado semanal, la **lluvia** de la zona cafetera mueve la oferta (más lluvia, menos cosecha esa semana) y no entra en la demanda. Si se agrupan las semanas por poca, media y mucha lluvia, el centro de cada grupo sube por la curva de demanda, y la pendiente que los une es $-0{,}92$, cerca de la verdadera ($-0{,}90$), mientras que la regresión simple de toda la nube da $-0{,}345$ (con la cantidad corregida por la temperatura, que sí mueve la demanda). Ese razonamiento se vuelve método en el capítulo 7 (variables instrumentales) y en el 9 (sistemas). Aquí basta la idea: **identificar es encontrar variación que separe una curva de la otra.**

*Diagrama: **Cómo la lluvia identifica la demanda.** Los equilibrios semanales con el color según la lluvia: poca, media o mucha. Con más lluvia la oferta se desplaza a la izquierda y el equilibrio sube por la curva de demanda. Los tres centros de gravedad se alinean con pendiente $-0{,}92$, cerca de la demanda verdadera ($-0{,}90$, discontinua).* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html#01-diagrama-7))

**Causalidad** (*causality*) en econometría significa **efecto de una intervención**: qué pasaría con $y$ si se cambiara $x$ dejando lo demás igual (el **contrafactual**, *counterfactual*). La regresión compara unidades que difieren en $x$, y eso coincide con el efecto solo bajo los supuestos del capítulo. Y no hay método universal de identificación: cada solución (instrumentos, un experimento natural, un panel, una exclusión que da la teoría) es un argumento sobre la economía del problema.

## Notación y supuestos básicos del curso

Todo el curso usa el **modelo de regresión lineal**

$$
y=X\beta+\varepsilon,\tag{1.5}
$$

con $y$ un vector de $n$ observaciones de la variable que se explica, $X$ la matriz de $n\times k$ de las variables explicativas (con una columna de unos para la constante), $\beta$ el vector de $k$ parámetros y $\varepsilon$ el vector de errores. Los **MCO** dan $\hat\beta$, los **residuos** son $e=y-X\hat\beta$, la **suma de cuadrados de los residuos** (SCR, *sum of squared residuals*) es $e^\top e$ y $\hat\sigma^2=\text{SCR}/(n-k)$. Con $P_X=X(X^\top X)^{-1}X^\top$ y $M_X=I-P_X$, los ajustados son $P_Xy$ y los residuos $M_Xy$. Las matrices de covarianzas de los errores se escriben $\operatorname{Var}(\varepsilon)=\sigma^2\Omega$.

| símbolo | significa | en el café |
|---|---|---|
| $n,\ k$ | observaciones y parámetros | $n=120$, $k=3$ o $6$ |
| $q_t,\ p_t,\ y_t,\ w_t$ | logaritmos del consumo, el precio, el ingreso y el costo | en el código, `lq`, `lp`, `ly`, `lw` |
| $y$ (en las demostraciones) | la variable dependiente genérica | no es el ingreso |
| $\beta,\ \hat\beta$ | parámetros y estimador MCO | elasticidades |
| $e,\ \hat\sigma^2$ | residuos y varianza estimada | $\hat\sigma=0{,}0204$ en el cap. 2 |
| $\operatorname{Var}(\varepsilon)=\sigma^2\Omega$ | covarianzas del error | $\Omega=I$ en el modelo clásico |

Ojo con los nombres: en la demanda del café la dependiente es el consumo $q$ y **el ingreso se llama $y_t$**; en las demostraciones generales la dependiente es $y$.

**Definición 1.6** (los cinco supuestos del modelo clásico). El **modelo lineal clásico** (*classical linear model*) supone: **S1**, linealidad: $y=X\beta+\varepsilon$ con $\beta$ fijo. **S2**, rango completo: las $k$ columnas de $X$ son linealmente independientes (así $X^\top X$ tiene inversa). **S3**, exogeneidad: $E(\varepsilon\mid X)=0$, el error no depende de las explicativas. **S4**, errores esféricos: $\operatorname{Var}(\varepsilon\mid X)=\sigma^2I$, varianza común y sin correlación entre errores. **S5**, normalidad: $\varepsilon\mid X\sim N(0,\sigma^2I)$ (solo para la inferencia exacta en muestras pequeñas).

Con S1 a S4, el teorema de Gauss-Markov dice que MCO es el mejor estimador lineal insesgado; la demostración está en [Modelos lineales](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html) y aquí se cita. Lo importante para el curso es la lectura contraria: **cada supuesto describe una forma en que los datos económicos suelen portarse mal**, y cada capítulo del curso estudia qué pasa cuando uno falla.

*Diagrama: **El mapa del curso.** Cada fila es un supuesto del modelo clásico y dice en qué capítulos se relaja. S1 y S2 se tratan en los capítulos 2 y 3. S3, la exogeneidad, es el centro de los capítulos 3, 7 y 9. S4, los errores esféricos, ocupa los capítulos 4, 5, 6 y 12. S5 cierra el capítulo 2. La última fila es el tiempo: rezagos, cointegración y **VAR** (*vector autoregression*, vectores autorregresivos: varias series que se explican entre sí; capítulos 8, 10 y 11).* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html#01-diagrama-8))

Para las series, el operador de retardo (*lag operator*) se escribe $L$ y la diferencia $\Delta=1-L$ (Series de tiempo usa $B$ y $\nabla$; el capítulo 8 lo recuerda), e $I(d)$ (*integrated of order d*) es el orden de integración: cuántas veces hay que diferenciar una serie para volverla estacionaria.

> **Laboratorio interactivo: La crítica de Lucas: cambia la regla de política en una economía simulada y mira romperse la regresión estimada con la regla anterior**
>
> Una economía donde el producto responde a la inflación **sorpresa** (semilla 2026). Con el régimen anterior estimas una recta de producto contra inflación. El gobierno sube la inflación media; tú decides cuánta de la gente ajusta sus expectativas. Antes de revelar, apuesta cuánto cambia el producto. Con 100 % de ajuste, la recta vieja falla por completo; con 0 %, sirve. ¿Qué parámetro de la recta cambió, el de la pendiente o el del intercepto?
>
> Economía simulada (semilla 2026): el producto es y = 3 + 0,5·(π − π^e) + e, donde π es la inflación (en %), π^e la que la gente esperaba y e un error de desviación 0,5. En el régimen anterior la inflación es 2 + z con z de desviación 1,5 y todos esperan 2. En el nuevo es (2 + alza) + z; una fracción λ ajusta su expectativa a la nueva media y el resto sigue esperando 2. La regresión del producto sobre la inflación se estima con el régimen anterior.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html#01-lab-4

## Instrumentos y métodos: alcances y limitaciones

La caja de herramientas de este curso tiene una herramienta por cada supuesto que falla. La siguiente tabla es el programa del curso en una página.

| el problema | qué rompe | la herramienta | capítulo |
|---|---|---|---|
| variable omitida, forma funcional equivocada | S1, S3 | pruebas de especificación (**RESET** (*regression specification error test*) de Ramsey; Chow), restricciones | 3 |
| errores con varianza distinta | S4 | mínimos cuadrados generalizados, ponderados y errores robustos | 4 y 5 |
| errores que se arrastran en el tiempo | S4 | Durbin-Watson, Cochrane-Orcutt, Newey-West | 6 |
| regresor correlacionado con el error | S3 | variables instrumentales, mínimos cuadrados en dos etapas (MC2E, *two-stage least squares*), método generalizado de momentos (MGM, *generalized method of moments*) | 7 |
| efectos que tardan en producirse | dinámica | rezagos distribuidos, ajuste parcial | 8 |
| variables que se determinan a la vez | S3 | sistemas de ecuaciones simultáneas | 9 |
| series que crecen sin volver a la media | estacionariedad | cointegración y corrección de errores | 10 |
| muchas series que se afectan entre sí | dinámica | VAR y método de Johansen | 11 |
| unidades con efectos propios invisibles | S3 | efectos fijos y aleatorios, diferencias en diferencias | 12 |

Dónde vive hoy cada herramienta. En **Python**, `statsmodels` (`OLS`, `GLS`, las pruebas de diagnóstico, `VAR`, `VECM`, `coint_johansen`, `ARDL`) y `linearmodels` (`IV2SLS`, `IV3SLS`, `PanelOLS`). En **R**, `lmtest`, `sandwich`, `car`, `AER`, `urca`, `vars` y `plm`. Los datos vienen de los bancos centrales, los institutos de estadística y plataformas abiertas como **FRED** (*Federal Reserve Economic Data*, datos económicos de la Reserva Federal de San Luis) y el Banco Mundial. En la industria, la elasticidad precio orienta los precios y las promociones del consumo masivo; la cointegración sostiene el *trading* de pares de [Finanzas cuantitativas](https://aaramirez.github.io/finanzas-cuantitativas/temario.html); y las elasticidades de los planes y de la energía se estiman en telecomunicaciones y eléctricas.

Los límites hay que decirlos con la misma claridad. **Los supuestos no se verifican del todo**: la exogeneidad no se puede probar con los mismos datos con que se estima, y por eso la identificación es siempre un argumento de teoría. **Buscar hasta encontrar**: si se prueban cien especificaciones y se publica la que sale significativa, el valor $p$ deja de significar lo que dice. **Extrapolar**: un modelo estimado con precios entre 5,0 y 8,5 pesos no dice nada fiable de qué pasa con 20. **Predecir no es explicar**: un modelo puede predecir bien sin que sus coeficientes tengan lectura causal. Y **la economía cambia con la política que se prueba**: la crítica de la sección siguiente.

> **En la práctica.** **Quién estima elasticidades y para qué.** Una empresa de consumo masivo estima la elasticidad precio de un producto para decidir cuánto subirlo; una empresa eléctrica, la de la demanda a la tarifa. En los dos casos el número sirve solo si el modelo identifica el efecto del precio y no el de todo lo que se movió con él: la pregunta del analista es «¿de dónde viene la variación del precio en mis datos?».

### Práctica (en la terminal): Crea la carpeta de prácticas del curso, instala las bibliotecas y mira una serie pública en niveles y en logaritmos

Todas las prácticas del curso usan la carpeta `econometria` y su entorno virtual. Aquí la creas, bajas `eco.py` con los datos del curso y descargas una serie pública real (el consumo de los hogares de un país y su índice de precios) de la **API** (*application programming interface*, interfaz de programación: la puerta por la que un programa le pide datos a otro) abierta del Banco Mundial, sin registro. Solo lee y dibuja. **Todo lo del curso es ficticio, salvo estos datos del Banco Mundial.**

```
# Windows
cd $HOME
mkdir econometria
cd econometria
python -m venv .venv
.venv\Scripts\activate

# macOS y Linux
cd ~
mkdir econometria
cd econometria
python3 -m venv .venv
source .venv/bin/activate
```

1. Instala las bibliotecas (una sola vez).

```
pip install numpy scipy pandas matplotlib statsmodels linearmodels wooldridge pandas-datareader
```

2. Descarga el módulo con los datos ficticios del curso.

```
# Windows
curl.exe -O https://aaramirez.github.io/mate-econometria/datos/eco.py

# macOS y Linux
curl -O https://aaramirez.github.io/mate-econometria/datos/eco.py
```

3. Guarda este programa como `naturaleza.py`.

```
"""Cap. 1: una serie pública en niveles y en logaritmos, y un vistazo a las tablas del curso.
Uso: python naturaleza.py   (en la carpeta econometria, con el entorno activado; escribe naturaleza.png)"""
import json
import urllib.request

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from eco import hogares, provincias, trimestral

PAIS = "COL"

def banco_mundial(indicador):
    """Serie anual del Banco Mundial (interfaz pública, sin registro): índice = año."""
    url = f"https://api.worldbank.org/v2/country/{PAIS}/indicator/{indicador}?format=json&per_page=100"
    with urllib.request.urlopen(url, timeout=30) as r:
        filas = json.load(r)[1]
    s = pd.Series({int(f["date"]): f["value"] for f in filas if f["value"] is not None}).sort_index()
    return s.astype(float)

consumo = banco_mundial("NE.CON.PRVT.KN")       # consumo de los hogares, moneda local constante
precios = banco_mundial("FP.CPI.TOTL")          # índice de precios al consumidor (2010 = 100)
d = pd.DataFrame({"consumo": consumo / 1e12, "precios": precios}).dropna()
print(f"{PAIS}: {d.index.min()} a {d.index.max()}, {len(d)} años")
for col in d:
    crec = np.log(d[col]).diff().mean()
    print(f"{col:>8}: de {d[col].iloc[0]:,.2f} a {d[col].iloc[-1]:,.2f}; crecimiento medio {100 * crec:.2f} % al año")

def r2_recta(x, y):
    b = np.polyfit(x, y, 1)
    e = y - np.polyval(b, x)
    return 1 - e.var() / y.var()

anio = d.index.values.astype(float)
for col in d:
    print(f"{col:>8}: R² de la recta contra el año, en niveles {r2_recta(anio, d[col].values):.3f}, en logaritmos {r2_recta(anio, np.log(d[col].values)):.3f}")

fig, ejes = plt.subplots(2, 2, figsize=(10, 6.2))
for j, col in enumerate(d):
    ejes[0, j].plot(d.index, d[col], lw=1.6)
    ejes[0, j].set_title(f"{col}: niveles")
    ejes[1, j].plot(d.index, np.log(d[col]), lw=1.6)
    ejes[1, j].set_title(f"{col}: logaritmos")
plt.tight_layout()
plt.savefig("naturaleza.png", dpi=120)
plt.show()

print("\nLas tablas del curso (todo es ficticio):")
t, h, p = trimestral(), hogares(), provincias()
print(f"trimestral: {t.shape[0]} filas ({t.index[0]} a {t.index[-1]}) y columnas {list(t.columns)}")
print(f"hogares: {h.shape[0]} filas (corte transversal de 2024) y columnas {list(h.columns)}")
print(f"provincias: {p.shape[0]} filas = {p.provincia.nunique()} provincias x {p.anio.nunique()} años (panel)")
```

4. Córrelo.

```
# Windows
python naturaleza.py

# macOS y Linux
python3 naturaleza.py
```

5. Prueba otro país (`"USA"`, `"MEX"`) u otro indicador. En FRED, `web.DataReader("CPIAUCSL", "fred")` de `pandas_datareader` o el **CSV** (*comma-separated values*, valores separados por comas: una tabla en un archivo de texto) `https://fred.stlouisfed.org/graph/fredgraph.csv?id=CPIAUCSL` con `pd.read_csv` hacen lo mismo si FRED responde desde tu red (donde se probó este capítulo no respondió, y por eso se usa el Banco Mundial).

**Qué observar:** que el consumo (un $3{,}86\,\%$ al año en promedio) y los precios (mucho más rápido) crecen de forma casi exponencial, y que por eso la recta contra el año se ajusta mejor en logaritmos que en niveles: el $R^2$ del consumo sube de $0{,}916$ a $0{,}982$ y el de los precios de $0{,}842$ a $0{,}946$. Una tasa de crecimiento constante es una recta en logaritmos: por eso casi todo el curso los usa. Y que las tablas del curso tienen la forma del capítulo: 600 filas (corte), 120 (serie) y 360 (24 × 15, panel).

## Historia: de la Sociedad Econométrica a la crítica de Lucas

El noruego **Ragnar Frisch** usó la palabra en 1926 (en francés, *économétrie*), y en **1930** se fundó la **Sociedad Econométrica** (*Econometric Society*), para unir teoría, matemáticas y estadística. En **1933** salió el primer número de su revista, *Econometrica*. La **Comisión Cowles** (de 1932, ligada después a las universidades de Chicago y Yale) fue el centro de la disciplina en los años cuarenta y cincuenta. En **1944**, **Trygve Haavelmo** propuso que un modelo econométrico es un modelo probabilístico del que los datos son una realización: de ahí vienen los sistemas de ecuaciones simultáneas del capítulo 9. Frisch y **Jan Tinbergen** recibieron en 1969 el primer premio Nobel de economía (en rigor, el Premio del Banco de Suecia en memoria de Alfred Nobel), y Haavelmo el de 1989.

*Diagrama: **Una línea del tiempo.** Desde la palabra «econometría» (1926) hasta los premios Nobel de 2021, con los hitos que el curso va a encontrar: la regresión espuria (1974), la crítica de Lucas (1976), los VAR (1980) y la cointegración (1987).* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html#01-diagrama-9))

Tres críticas, en menos de una década, definieron el rumbo del curso. En **1974**, **Clive Granger** y **Paul Newbold** mostraron que la regresión entre series independientes que crecen da $R^2$ alto y estadísticos t enormes: la **regresión espuria**, que el capítulo 10 demuestra y que condujo a la cointegración de **Robert Engle** y Granger (1987; premio Nobel 2003). En **1976**, **Robert Lucas** observó algo más profundo. En **1980**, **Christopher Sims** criticó las «restricciones increíbles» que sostenían los grandes modelos de ecuaciones simultáneas y propuso el **vector autorregresivo** (VAR) del capítulo 11 (premio Nobel 2011, con Thomas Sargent). Vinieron después los errores robustos de **Halbert White** (1980) y el método generalizado de momentos de **Lars Hansen** (1982), de los capítulos 5 y 7, y, desde los noventa, la «revolución de la credibilidad», con los experimentos naturales de **David Card**, **Joshua Angrist** y **Guido Imbens** (Nobel 2021): una vuelta a la identificación.

La crítica de Lucas dice que los parámetros estimados de una relación entre variables económicas dependen de las **expectativas** de la gente, y estas dependen de la **regla de política** vigente; si la regla cambia, cambian los parámetros, y el modelo estimado con la regla vieja no sirve para evaluar la nueva. Se puede ver en un ejemplo completo.

**Ejemplo 1.7** (una relación entre inflación y producto que depende de la regla). Una economía donde el producto es $y=\alpha+\beta(\pi-\pi^e)+e$: sube solo con la inflación **inesperada**, la diferencia entre la inflación $\pi$ y la que la gente esperaba, $\pi^e$. Con $\alpha=3$ y $\beta=0{,}5$. Bajo el régimen anterior, la inflación es $\pi=m_A+z$ con $m_A=2$, y todos esperan $\pi^e=m_A$. Un analista regresa $y$ sobre $\pi$ y encuentra

$$
y=(\alpha-\beta m_A)+\beta\,\pi=2+0{,}5\,\pi.
$$

El gobierno sube la inflación media a $m_B=6$ para aumentar el producto: la recta predice $2+0{,}5\cdot6=5$. Pero ahora la gente espera $\pi^e=m_B$ y el producto medio es $\alpha+\beta(m_B-\pi^e)=3$: la predicción falla por $2$.

En general, si una fracción $\lambda$ ajusta sus expectativas y el resto sigue esperando $m_A$, $\pi^e=(1-\lambda)m_A+\lambda m_B$. El error de la recta vieja es

**Proposición 1.8** (el error de la recta vieja). $\text{predicción}-\text{realidad}=\beta\,\lambda\,(m_B-m_A)$.

**Demostración · [Proposición 1.8](https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html#eco01-error-lucas).** La recta vieja es $y=(\alpha-\beta m_A)+\beta\pi$, y con $E\pi=m_B$ predice $\alpha-\beta m_A+\beta m_B=\alpha+\beta(m_B-m_A)$. La realidad es $E[y]=\alpha+\beta(E\pi-\pi^e)=\alpha+\beta\bigl(m_B-(1-\lambda)m_A-\lambda m_B\bigr)=\alpha+\beta(1-\lambda)(m_B-m_A)$. Restando, queda $\beta(m_B-m_A)-\beta(1-\lambda)(m_B-m_A)=\beta\lambda(m_B-m_A)$. $\blacksquare$

∎

Con $\lambda=1$ vale $\beta(m_B-m_A)=2$ (el ejemplo); con $\lambda=0$, cero; con $\lambda=0{,}5$, $1$. La lección no es que la econometría no sirva: un coeficiente estimado es una **propiedad de la economía bajo cierta regla**. La disciplina respondió estimando **parámetros profundos** (preferencias, tecnología) que no dependen de la regla, o usando experimentos que cambien la regla de verdad.

*Diagrama: **La crítica de Lucas con números exactos.** La regla de política $m$ fija las expectativas, y estas el intercepto de la relación estimada ($\alpha-\beta m$). Con $m=2$ la relación es $2+0{,}5\pi$; con $m=6$ y todos esperándolo, $0+0{,}5\pi$. La recta vieja predice un producto de 5 con inflación 6; el producto es 3.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html#01-diagrama-10))

## Ejercicios

**Ejercicio 1.1** ★☆☆. En la regresión de los 600 hogares, $\widehat{\text{gasto}}=9{,}347+0{,}003795\,\text{ingreso}$. (a) ¿Cuánto más gasta en café, en promedio, un hogar con 1 000 pesos más de ingreso al mes? (b) ¿Qué gasto predice la recta para un hogar con 2 000 pesos? (c) Un hogar gasta 22 pesos con ese ingreso: ¿cuánto vale su error estimado y qué dice ese error del modelo?

**Pista.** El coeficiente es el cambio en el gasto por cada peso de ingreso; multiplícalo por 1 000. El error es el gasto observado menos el predicho.

**Solución.** (a) $0{,}003795\cdot1\,000=3{,}80$ pesos. (b) $9{,}347+0{,}003795\cdot2\,000=16{,}94$. (c) $22-16{,}94=5{,}06$ pesos: el hogar gasta más de lo que predice el modelo, por motivos que el modelo no incluye (gusto, tamaño del hogar, región). Ese error es el residuo, la estimación del $\varepsilon$ del modelo.

**Ejercicio 1.2** ★★☆. Generaliza la proposición de la causa común al caso en que $e_1$ y $e_2$ tienen covarianza $c$: demuestra que $\operatorname{Cov}(X,Y)=b_Xb_Y\operatorname{Var}(U)+c$. ¿Qué signo debería tener $c$ para que la correlación de $X$ e $Y$ sea nula aunque $b_Xb_Y>0$?

**Pista.** Repite el desarrollo de $E[XY]$ y no canceles el último término.

**Solución.** En $E[XY]=b_Xb_YE[U^2]+b_XE[Ue_2]+b_YE[e_1U]+E[e_1e_2]$, los dos términos del medio siguen siendo cero y el último vale $c$. Luego $\operatorname{Cov}(X,Y)=b_Xb_Y\operatorname{Var}(U)+c$. Para que sea cero hace falta $c=-b_Xb_Y\operatorname{Var}(U)<0$: un efecto oculto que compensa exactamente a la causa común, un caso patológico pero posible.

**Ejercicio 1.3** ★★☆. Con $\delta=-0{,}90$ y $\sigma=0{,}60$ en la proposición del equilibrio y choques independientes, calcula la pendiente de la regresión cuando (a) $V_d=V_s$, (b) $V_d=3V_s$, (c) $V_d=0$. Interpreta cada caso.

**Pista.** Usa $b=(\sigma V_d+\delta V_s)/(V_d+V_s)$ y divide por $V_s$.

**Solución.** (a) $(0{,}60-0{,}90)/2=-0{,}15$: casi horizontal, ni demanda ni oferta. (b) $(3\cdot0{,}60-0{,}90)/4=0{,}225$: la demanda se mueve más y la nube se parece a la oferta. (c) $-0{,}90$: si la demanda no se mueve, la oferta es la única que se desplaza y la nube traza la demanda, que sí se identifica.

**Ejercicio 1.4** ★★☆. En el ejemplo de la crítica de Lucas con $\alpha=3$, $\beta=0{,}5$, $m_A=2$ y $m_B=6$, calcula el error de la recta vieja si $\lambda=0{,}5$ y si $\lambda=0{,}25$. ¿Qué intercepto tendría la recta del régimen nuevo con $\lambda=0{,}5$?

**Pista.** Usa el error $\beta\lambda(m_B-m_A)$ y el intercepto $\alpha-\beta\pi^e$ con $\pi^e=(1-\lambda)m_A+\lambda m_B$.

**Solución.** Los errores son $0{,}5\cdot0{,}5\cdot4=1$ y $0{,}5\cdot0{,}25\cdot4=0{,}5$. Con $\lambda=0{,}5$, $\pi^e=0{,}5\cdot2+0{,}5\cdot6=4$ y el intercepto de la recta del régimen nuevo es $\alpha-\beta\pi^e=3-2=1$, contra $2$ del régimen anterior: cambió el intercepto, no la pendiente.

**Ejercicio 1.5** ★★★. Demuestra que si $V_d<c$ y $V_s>c$ en la proposición del equilibrio, la pendiente puede quedar fuera del intervalo $[\delta,\sigma]$. Da un ejemplo numérico con $\delta=-0{,}90$ y $\sigma=0{,}60$, y explica qué pasa con el peso de cada curva.

**Pista.** La fórmula $b=[\sigma(V_d-c)+\delta(V_s-c)]/[(V_d-c)+(V_s-c)]$ sigue valiendo, pero un peso es negativo. Un ejemplo con $V_d=1$, $V_s=4$ y $c=1{,}5$ cumple $c^2\le V_dV_s$.

**Solución.** Con $V_d=1$, $V_s=4$ y $c=1{,}5$ (válido porque $c^2=2{,}25\le4$), los «pesos» son $-0{,}5$ y $2{,}5$, que suman $2$, y $b=(0{,}60\cdot(-0{,}5)+(-0{,}90)\cdot2{,}5)/2=-1{,}275$, fuera de $[-0{,}90;\,0{,}60]$. Si los desplazadores se mueven juntos con mucha fuerza, el promedio deja de serlo: otra razón para no leer la regresión sobre equilibrios como una curva.

**Ejercicio 1.6** ★★★. **Identificación.** Verifica que las dos estructuras de la demostración de la identificación dan los mismos tres momentos: calcula $\operatorname{Var}(p)$, $\operatorname{Cov}(p,q)$ y $\operatorname{Var}(q)$ para $(\delta,\sigma,V_d,V_s)=(-0{,}70;\ 0{,}8727;\ 0{,}00769;\ 0{,}01430)$. ¿Qué información adicional (una variable que desplace solo una de las curvas) rompería la igualdad?

**Pista.** Usa $D=(\sigma-\delta)^2=1{,}5727^2$ y las tres fórmulas.

**Solución.** $D=2{,}473$; $\operatorname{Var}(p)=0{,}02199/2{,}473=0{,}00889$; $\operatorname{Cov}(p,q)=(0{,}8727\cdot0{,}00769-0{,}70\cdot0{,}01430)/2{,}473=-0{,}00133$; $\operatorname{Var}(q)=(0{,}8727^2\cdot0{,}00769+0{,}49\cdot0{,}01430)/2{,}473=0{,}00520$: los mismos números. Una variable $z$ que mueva la oferta y no la demanda (la lluvia) agrega los momentos $\operatorname{Cov}(p,z)$ y $\operatorname{Cov}(q,z)$, cuyo cociente es la pendiente de la demanda: ahora las dos estructuras difieren y los datos eligen.

## Con la IA

### Prompt para la IA: Mi pregunta, ¿causal o solo asociada?

```
Te describo una relación que quiero estimar: la variable que explico, la que me interesa, los datos y cómo se determinó la que me interesa. Dime, en este orden: tres variables omitidas que podrían mover a las dos; si la que me interesa podría estar determinada por la que explico; qué variación de mis datos podría separar los efectos; y qué tendría que creer para leer mi coeficiente como efecto causal.
```

## La idea clave

La econometría estima relaciones con **datos que nadie diseñó**. Un modelo econométrico es un modelo económico más un error, y el curso vigila cinco supuestos sobre ese error. Los datos observacionales confunden por dos vías demostradas: una causa común da $\operatorname{Cov}(X,Y)=b_Xb_Y\operatorname{Var}(U)$ sin que $X$ cause $Y$ (el café: $+0{,}300$ contra $-0{,}393$ con el ingreso y los trimestres), y la simultaneidad hace de la regresión un promedio de la oferta y la demanda ($-0{,}345$ entre $-0{,}90$ y $+0{,}60$). Separarlas exige identificación: variación externa que mueva solo a una curva. Y todo coeficiente vale mientras la regla de juego no cambie, como dice la crítica de Lucas.

*La econometría estima relaciones económicas con datos que nadie diseñó, y por eso cada supuesto se vigila.*

## Pruébate

### Pruébate

- **¿Qué agrega el error a un modelo económico?**
  Respuesta: Lo vuelve probabilístico: recoge variables omitidas, errores de medida, azar y forma imperfecta.
- **Si $X=b_XU+e_1$ e $Y=b_YU+e_2$, ¿cuánto vale $\operatorname{Cov}(X,Y)$?**
  Respuesta: $b_Xb_Y\operatorname{Var}(U)$, aunque $X$ no tenga efecto sobre $Y$.
- **¿Por qué la regresión del consumo de café sobre el precio da $+0{,}300$?**
  Respuesta: Porque el ingreso, que sube con los años, mueve al precio y al consumo en el mismo sentido: es una causa común.
- **¿Qué estima la regresión de la cantidad sobre el precio en equilibrios?**
  Respuesta: Un promedio ponderado de las pendientes de la oferta y la demanda.
- **¿Qué significa que un parámetro esté identificado?**
  Respuesta: Que valores distintos dan distribuciones distintas de lo observable.
- **¿Qué dice la crítica de Lucas?**
  Respuesta: Que los parámetros estimados dependen de las expectativas, y estas de la regla de política.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es el enfoque de resultados potenciales de Rubin y cómo se relaciona con el efecto causal que se estima con una regresión?
   Pista: busca «potential outcomes framework average treatment effect».
2. ¿Qué son los grafos acíclicos dirigidos de Judea Pearl y para qué sirve el criterio de la puerta trasera?
   Pista: busca «directed acyclic graph backdoor criterion».
3. ¿Qué es un experimento natural y qué ejemplos célebres hay en la economía?
   Pista: busca «natural experiment economics examples».
4. ¿Qué es el preregistro de hipótesis y qué son las correcciones por pruebas múltiples?
   Pista: busca «pre-registration multiple testing correction Bonferroni».

## Para saber más

### Para saber más

- [Econometrics with R](https://www.econometrics-with-r.org/) · de Hanck, Arnold, Gerber y Schmelzer: libro libre en línea, con código de R, para repasar los temas del curso en la práctica
- [Econometrics (Wikipedia)](https://en.wikipedia.org/wiki/Econometrics) · la definición, la historia y los métodos, en inglés
- [Lucas critique (Wikipedia)](https://en.wikipedia.org/wiki/Lucas_critique) · el argumento y sus consecuencias para la política, en inglés
- [The Econometric Society](https://www.econometricsociety.org/) · la sociedad fundada en 1930 y su revista, Econometrica
- [The Sveriges Riksbank Prize in Economic Sciences 2021](https://www.nobelprize.org/prizes/economic-sciences/2021/summary/) · el premio a Card, Angrist e Imbens por el análisis de datos observacionales y experimentos naturales
- [statsmodels: regresión lineal](https://www.statsmodels.org/stable/regression.html) · los modelos lineales de Python que usa el curso
- [linearmodels](https://bashtage.github.io/linearmodels/) · variables instrumentales, sistemas y paneles en Python
- [Banco Mundial: indicadores](https://datahelpdesk.worldbank.org/knowledgebase/articles/889392-about-the-indicators-api-documentation) · la API abierta que usa la práctica
- [wooldridge (PyPI)](https://pypi.org/project/wooldridge/) · los conjuntos de datos del libro de Wooldridge en Python, que usan las prácticas de los capítulos 7 y 12

---

# El modelo lineal con k variables en econometría

*Con el ingreso y los trimestres en el modelo, el consumo de café ya no sube con el precio: el coeficiente del logaritmo del precio pasa de +0,300 a −0,3928, una elasticidad con intervalo de −0,443 a −0,342. El capítulo explica por qué «controlar» es quitar de cada variable lo que explican las demás (teorema de Frisch-Waugh-Lovell), cuándo mínimos cuadrados y máxima verosimilitud dan lo mismo y cuándo no, cómo cambia la lectura del coeficiente con la forma funcional y por qué cuatro ficticias con constante rompen la estimación. Los datos son ficticios.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html.

El material de Matemática está en proceso de curado: puede tener errores.

El capítulo anterior terminó con una regresión que mentía: el consumo de café contra su precio daba $+0{,}300$. Aquí se arregla. El estimador de mínimos cuadrados se **usa** y se **interpreta**; su teoría completa (proyección, Gauss-Markov, distribución de los estadísticos) está en [Modelos lineales](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html) y no se repite. Lo nuevo es el ángulo del economista: qué significa «el efecto de una variable con las demás constantes», cómo se lee un coeficiente en logaritmos y qué pasa cuando los supuestos del modelo normal fallan.

Una convención, para no confundirse. En las demostraciones generales la variable explicada se llama $y$ y las explicativas forman la matriz $X$. En el café la explicada es el **consumo** por persona $q$ (en logaritmos, $\ln q$) y el **ingreso** se llama $y_t$ en la teoría y `ly` (su logaritmo) en los datos. Cuando la variable es el ingreso se escribe «ingreso»; cuando es la explicada, $y$.

## El modelo clásico en forma matricial

Con $n$ observaciones y $k$ columnas en $X$ (la primera, de unos, es la constante), el **modelo lineal clásico** (*classical linear model*) es

$$
y=X\beta+\varepsilon,\qquad E[\varepsilon\mid X]=0,\qquad \operatorname{Var}(\varepsilon\mid X)=\sigma^2I_n,\qquad \operatorname{rango}(X)=k.\tag{2.1}
$$

Los cinco supuestos del capítulo anterior aparecen aquí en su forma más simple: linealidad, exogeneidad, errores esféricos y ausencia de **multicolinealidad perfecta** (*perfect multicollinearity*: una columna de $X$ que es combinación de las otras). El estimador de **mínimos cuadrados ordinarios** (MCO, *ordinary least squares*) minimiza $\sum e_i^2=\|y-Xb\|^2$ y resuelve las **ecuaciones normales** $X^\top Xb=X^\top y$:

$$
\hat\beta=(X^\top X)^{-1}X^\top y,\qquad e=y-X\hat\beta,\qquad \hat\sigma^2=\frac{e^\top e}{n-k},\qquad \widehat{\operatorname{Var}}(\hat\beta)=\hat\sigma^2(X^\top X)^{-1}.\tag{2.2}
$$

La condición de rango $k$ es la que permite invertir $X^\top X$.

*Diagrama: Las 120 observaciones del café como $y=X\beta+\varepsilon$: un vector de 120 por 1, una matriz de 120 por 6 y un vector de 6 coeficientes* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html#02-diagrama-1))

El modelo de demanda del curso es

$$
\ln q_t=\beta_0+\beta_1\ln p_t+\beta_2\ln y_t+\beta_3T2_t+\beta_4T3_t+\beta_5T4_t+\varepsilon_t,\tag{2.3}
$$

con $n=120$ y $k=6$ (la constante, el precio, el ingreso y tres ficticias de trimestre). Estimado con los 120 trimestres de 1995 a 2024:

| variable | coeficiente | error estándar | $t$ |
|---|---|---|---|
| constante | $-3{,}722$ | $0{,}108$ | $-34{,}5$ |
| $\ln p$ (precio) | $-0{,}3928$ | $0{,}0254$ | $-15{,}5$ |
| $\ln y$ (ingreso) | $0{,}6195$ | $0{,}0189$ | $32{,}8$ |
| T2 | $-0{,}0698$ | $0{,}0055$ | $-12{,}7$ |
| T3 | $-0{,}0953$ | $0{,}0057$ | $-16{,}8$ |
| T4 | $-0{,}0010$ | $0{,}0053$ | $-0{,}2$ |

Cada **error estándar** (*standard error*, abreviado e.e.) es la desviación típica estimada de su coeficiente, y $t$ es el cociente entre el coeficiente y su e.e. Además, $R^2=0{,}9316$, $R^2$ ajustado $0{,}9286$ y $\hat\sigma=0{,}0204$ ($114$ grados de libertad). El coeficiente del precio es la **elasticidad precio de la demanda**: $-0{,}39$, una demanda inelástica. Es un resultado importante, pero trae una advertencia: los valores verdaderos con que se generaron los datos, que se revelan aquí, son $-0{,}45$ y $0{,}70$, y la estimación no los recupera. Se vuelve a ello en la sección 5.

> **Laboratorio interactivo: Calculadora matricial paso a paso: X, X′X, su inversa, X′y y los coeficientes de la demanda**
>
> Con $k=3$ (constante, precio, ingreso) o $k=6$ (más las ficticias) avanzas un paso a la vez: la matriz $X$, el producto $X^\top X$, su inversa por Gauss-Jordan, el vector $X^\top y$ y el producto que da $\hat\beta$. Con el deslizador usas solo los primeros $n$ trimestres. ¿Qué pasa con la inversa y con los errores estándar cuando $n$ se acerca a $k$?
>
> Cada paso muestra la matriz que se calcula: X con una fila por trimestre, X′X (k × k), su inversa por Gauss-Jordan, X′y y, al multiplicarlas, el vector de coeficientes. El deslizador usa solo los primeros n trimestres de 1995: con pocos datos y todas las columnas, X′X casi no tiene inversa y los coeficientes se disparan. Datos del café.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html#02-lab-3

## Mínimos cuadrados ordinarios y máxima verosimilitud: cuándo coinciden

MCO se define por una distancia; la **máxima verosimilitud** (MV, *maximum likelihood*) por una distribución. Si $\varepsilon\sim N(0,\sigma^2I)$, la densidad de $y$ es normal con media $X\beta$ y la log-verosimilitud es

$$
\ell(\beta,\sigma^2)=-\frac n2\ln(2\pi\sigma^2)-\frac{1}{2\sigma^2}\|y-X\beta\|^2.\tag{2.4}
$$

**Proposición 2.1** (MCO y máxima verosimilitud con errores normales). En el modelo con errores normales, el estimador de máxima verosimilitud de $\beta$ es el de mínimos cuadrados, $\hat\beta_{MV}=(X^\top X)^{-1}X^\top y$, y el de $\sigma^2$ es $\hat\sigma^2_{MV}=e^\top e/n$, que difiere del insesgado $e^\top e/(n-k)$ en el factor $(n-k)/n$.

**Demostración · [Proposición 2.1](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html#eco02-mco-mv).** Para $\sigma^2$ fija, $\ell$ es una constante menos $\|y-X\beta\|^2/(2\sigma^2)$: maximizarla en $\beta$ es minimizar la suma de cuadrados, cuyo mínimo es $\hat\beta=(X^\top X)^{-1}X^\top y$ para cualquier $\sigma^2$. Sustituyendo, $\ell(\hat\beta,\sigma^2)=-\frac n2\ln(2\pi\sigma^2)-e^\top e/(2\sigma^2)$, y al derivar en $\sigma^2$,

$$
-\frac{n}{2\sigma^2}+\frac{e^\top e}{2\sigma^4}=0\quad\Longrightarrow\quad\hat\sigma^2_{MV}=\frac{e^\top e}{n}.
$$

La segunda derivada es negativa en ese punto, así que es un máximo. Como $E[e^\top e]=\sigma^2(n-k)$ ([Modelos lineales](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html)), $E[\hat\sigma^2_{MV}]=\sigma^2(n-k)/n$: es sesgado hacia abajo, aunque consistente. $\blacksquare$

∎

Con el café, la suma de cuadrados de los residuos es $0{,}04762$, así que $\hat\sigma^2_{MV}=0{,}04762/120=0{,}000397$ y el insesgado vale $0{,}04762/114=0{,}000418$: el primero es un $5\,\%$ menor. Con 120 observaciones el sesgo casi no importa; con 20 y $k=6$ sería de un $30\,\%$.

**Cuando el error no es normal**, la coincidencia se rompe. Sea $\varepsilon_i$ con densidad $\frac1\sigma f(\varepsilon_i/\sigma)$ y **puntaje** (*score*) $\psi=-f'/f$. El estimador de MV de $\beta$ resuelve $\sum_i x_i\,\psi(e_i/\sigma)=0$.

**Proposición 2.2** (la función de puntaje y por qué MCO deja de ser eficiente). Si $f$ es normal, $\psi(r)=r$ y las condiciones de primer orden son $\sum x_ie_i=0$, las ecuaciones normales de MCO. Si $f$ es la $t$ de Student con $\nu$ grados de libertad, $\psi(r)=\dfrac{(\nu+1)\,r}{\nu+r^2}$, y MV es un estimador distinto de MCO. MCO sigue siendo insesgado, pero su varianza es mayor que la de MV. Si $\nu>2$ (para $\nu\le2$ la varianza del error no existe y la razón carece de sentido), la razón asintótica entre las dos varianzas es $\nu(\nu+1)/\bigl((\nu-2)(\nu+3)\bigr)$.

**Demostración · [Proposición 2.2](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html#eco02-mv-t).** La log-verosimilitud de una observación es $\ln f(r)$ con $r=(y_i-x_i^\top \beta)/\sigma$, y su derivada en $\beta$ es $x_i\,\psi(r)/\sigma$ con $\psi=-f'/f$ (el signo menos viene de $\partial r/\partial\beta=-x_i/\sigma$). Para la normal, $\ln f=-r^2/2+c$ y $\psi=r$. Para la $t$, $\ln f(r)=-\frac{\nu+1}{2}\ln(1+r^2/\nu)+c$, cuya derivada con signo cambiado es $\psi(r)=\dfrac{(\nu+1)r/\nu}{1+r^2/\nu}=\dfrac{(\nu+1)r}{\nu+r^2}$. Las dos curvas son iguales cerca de cero (la segunda vale $\frac{\nu+1}{\nu}r$) pero para $|r|$ grande la $t$ **decrece hacia cero**: una observación atípica pesa cada vez menos. Reescrita como $\sum w_ix_ie_i=0$ con pesos $w_i=(\nu+1)/(\nu+e_i^2/\sigma^2)$, es MCO ponderado con pesos que dependen de los residuos (se resuelve iterando). Para las varianzas se supone $\nu>2$ y que $\operatorname{plim}X^\top X/n=Q$ existe y es invertible, con $\varepsilon_i=\sigma T_i$ y $T_i\sim t_\nu$, de modo que $\operatorname{Var}(\varepsilon_i)=\sigma^2\nu/(\nu-2)$. La varianza asintótica de MCO es $\sigma^2\frac{\nu}{\nu-2}\,Q^{-1}$. La de MV es la inversa de la información de Fisher: como el puntaje de una observación es $x_i\psi(r)/\sigma$ con $E[\psi(T)]=0$, la información es $\frac{1}{\sigma^2}E[\psi(T)^2]\,Q$ y la varianza asintótica de MV vale $\sigma^2Q^{-1}/E[\psi(T)^2]$. Falta calcular $E[\psi^2]$. Con $T=Z/\sqrt{V/\nu}$, $Z\sim N(0,1)$ y $V\sim\chi^2_\nu$ independientes, $B=T^2/(\nu+T^2)=Z^2/(Z^2+V)$ tiene distribución beta de parámetros $\frac12$ y $\frac\nu2$, y $1-B=\nu/(\nu+T^2)$. Entonces $\psi(T)^2=(\nu+1)^2\,T^2/(\nu+T^2)^2=(\nu+1)^2B(1-B)/\nu$. Para una beta de parámetros $a$ y $b$, $E[B(1-B)]=ab/\bigl((a+b)(a+b+1)\bigr)$, que aquí es $\frac{\nu/4}{\frac{\nu+1}{2}\cdot\frac{\nu+3}{2}}=\frac{\nu}{(\nu+1)(\nu+3)}$. Luego

$$
E[\psi(T)^2]=\frac{(\nu+1)^2}{\nu}\cdot\frac{\nu}{(\nu+1)(\nu+3)}=\frac{\nu+1}{\nu+3},
$$

y la varianza asintótica de MV es $\sigma^2\frac{\nu+3}{\nu+1}\,Q^{-1}$. El cociente de las dos varianzas es $\dfrac{\nu/(\nu-2)}{(\nu+3)/(\nu+1)}=\dfrac{\nu(\nu+1)}{(\nu-2)(\nu+3)}$. $\blacksquare$

∎

*Diagrama: A la izquierda, la contribución de cada residuo al puntaje con errores normales y con errores $t$; a la derecha, la varianza relativa de MCO según los grados de libertad* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html#02-diagrama-6))

Con $\nu=3$ la razón vale $2$: la varianza de MCO es el doble de la de MV. Con $\nu=5$ vale $1{,}25$, con $10$, $1{,}06$, y con $30$ casi $1$. En el laboratorio, con 500 muestras de $n=40$ y semilla 2026, la desviación típica de la pendiente de MCO es $0{,}288$ y la de MV con la $t$ de 3 grados de libertad, $0{,}209$ (la razón de varianzas es $1{,}91$); con errores normales las dos son $0{,}163$ y coinciden en cada muestra.

> **Laboratorio interactivo: MCO y máxima verosimilitud: cambia el error de normal a t de Student y mira cuándo los dos estimadores dejan de coincidir**
>
> Con 500 muestras de $y=1+2x+\varepsilon$ y semilla 2026, ves la pendiente de MCO y la de MV en cada una. Con errores normales caen sobre la diagonal; con colas pesadas los puntos se abren y la nube de MV es más angosta. ¿Con cuántos grados de libertad la diferencia deja de importar?
>
> Monte Carlo con semilla 2026: 500 muestras de y = 1 + 2x + ε, con x normal y ε normal o t de Student con la distribución elegida (sin reescalar). La máxima verosimilitud conoce los grados de libertad y estima el centro de la recta y la escala por el algoritmo de pesos (cada observación pesa (ν+1)/(ν+r²/s²), y las atípicas pesan menos); con errores normales los pesos son todos 1 y el estimador es el de MCO.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html#02-lab-5

## El teorema de Frisch-Waugh-Lovell: qué significa controlar por una variable

En una regresión con varias variables, ¿qué quiere decir «el efecto del precio, con el ingreso y los trimestres constantes»? El teorema de Frisch-Waugh-Lovell (**FWL**, por las iniciales de sus tres autores: Frisch, Waugh y Lovell) lo dice con una receta. Se separa $X=[X_1\;X_2]$ en las variables de interés ($X_2$; en el café, el precio) y los **controles** $X_1$ (constante, ingreso y ficticias). Sea $M_1=I-X_1(X_1^\top X_1)^{-1}X_1^\top$, la matriz que **deja los residuos** de regresar sobre $X_1$: $M_1v$ es lo que queda de $v$ al quitarle lo que explican los controles.

**Teorema 2.3** (de Frisch-Waugh-Lovell). En la regresión $y=X_1\beta_1+X_2\beta_2+\varepsilon$ con $X=[X_1\;X_2]$ de rango completo, el estimador MCO de $\beta_2$ es

$$
\hat\beta_2=(X_2^\top M_1X_2)^{-1}X_2^\top M_1y,\tag{2.5}
$$

es decir, la regresión de $M_1y$ sobre $M_1X_2$. Los residuos de las dos regresiones son idénticos.

**Demostración · [Teorema 2.3](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html#eco02-fwl).** Las ecuaciones normales por bloques son

$$
X_1^\top X_1\hat\beta_1+X_1^\top X_2\hat\beta_2=X_1^\top y,\qquad X_2^\top X_1\hat\beta_1+X_2^\top X_2\hat\beta_2=X_2^\top y.
$$

De la primera, $\hat\beta_1=(X_1^\top X_1)^{-1}X_1^\top (y-X_2\hat\beta_2)$. Al sustituir en la segunda y agrupar, $X_2^\top \bigl[I-X_1(X_1^\top X_1)^{-1}X_1^\top \bigr](y-X_2\hat\beta_2)=0$, esto es, $X_2^\top M_1(y-X_2\hat\beta_2)=0$, de donde $X_2^\top M_1X_2\hat\beta_2=X_2^\top M_1y$ y sigue la fórmula (la inversa existe porque $X$ tiene rango completo: si $M_1X_2c=0$, entonces $X_2c$ estaría en el espacio de $X_1$ y las columnas de $X$ serían dependientes). Como $M_1$ es simétrica e idempotente, $X_2^\top M_1y=(M_1X_2)^\top (M_1y)$ y $X_2^\top M_1X_2=(M_1X_2)^\top (M_1X_2)$: es la regresión MCO de $M_1y$ sobre $M_1X_2$. Para los residuos, $e=y-X_1\hat\beta_1-X_2\hat\beta_2=M_1y-M_1X_2\hat\beta_2$, que es el residuo de la regresión de $M_1y$ sobre $M_1X_2$. $\blacksquare$

∎

Con el café la receta funciona. Se regresan $\ln q$ y $\ln p$ sobre la constante, el ingreso y las ficticias, y se guardan los residuos. Entre ellos hay una correlación de $-0{,}823$, y la pendiente de la regresión del primero sobre el segundo es exactamente $-0{,}3928$, el coeficiente del modelo completo. El ingreso explica gran parte del precio (el $R^2$ de $\ln p$ sobre los controles es $0{,}642$): lo que queda del precio, tras quitarlo, es la variación que **no** se parece a la del ingreso.

*Diagrama: Dos caminos a la misma pendiente: la regresión completa y la regresión entre residuos, tras quitar los controles* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html#02-diagrama-3))

*Diagrama: Mínimos cuadrados como proyección ortogonal: el vector de datos, su proyección sobre el espacio de las columnas de X y el residuo perpendicular* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html#02-diagrama-2))

El teorema también explica la nube original: sin el ingreso, la pendiente del precio absorbe lo que el ingreso mueve. Con el ingreso solo (sin las ficticias), los coeficientes son $-0{,}1649$ para el precio y $0{,}4877$ para el ingreso ($R^2=0{,}688$): ya negativo, pero con el trimestre omitido, que correlaciona con el precio, todavía sesgado. Cada control que se agrega es una nueva «limpieza» de las dos variables.

*Diagrama: El gráfico de regresión parcial: residuo del consumo contra residuo del precio, con la recta de pendiente −0,3928* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html#02-diagrama-4))

Dos advertencias. Primera: el error estándar de la regresión entre residuos, $0{,}0249$, no es el del modelo completo ($0{,}0254$): usa $n-1$ grados de libertad en la práctica (sin constante) o $n-2$ con constante, en vez de $n-k$, y el programa no sabe que ya se estimaron los controles. FWL da el coeficiente, no la inferencia. Segunda: el $R^2$ parcial del precio, $0{,}677$, se calcula a partir de su $t$ como $t^2/(t^2+n-k)=239{,}4/353{,}4$.

> **Laboratorio interactivo: Frisch-Waugh-Lovell en vivo: residualiza el consumo y el precio, y mira que la pendiente coincide con la del modelo completo**
>
> Con los 120 trimestres, quitas del consumo y del precio lo que explican el ingreso (y los trimestres) en tres pasos, y regresas un residuo sobre el otro. La pendiente final es la del precio en la regresión completa, y el laboratorio la compara con esta. ¿Qué pasa si solo controlas por el ingreso?
>
> Datos del café, 120 trimestres. Paso 1: se regresa el logaritmo del consumo sobre los controles y se guarda el residuo. Paso 2: lo mismo con el logaritmo del precio. Paso 3: se regresa el primer residuo sobre el segundo. El teorema de Frisch-Waugh-Lovell dice que esa pendiente es exactamente la del precio en la regresión con todas las variables. Con «el ingreso» solo, la comparación es con el modelo sin trimestres (−0,165).
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html#02-lab-1

## Formas funcionales: lineal, log-log, semilog y la lectura como elasticidad

La teoría dice si la relación es lineal; los datos y el uso, cómo se mide. Cuatro formas cubren casi todo, y cada una cambia lo que significa el coeficiente del precio ($p$) sobre el consumo ($q$).

| forma | modelo | lectura del coeficiente $\beta_1$ | café |
|---|---|---|---|
| lineal | $q=\beta_0+\beta_1p+\cdots$ | $\Delta q=\beta_1\Delta p$ | $-0{,}0573$ kg por peso |
| log-log | $\ln q=\beta_0+\beta_1\ln p+\cdots$ | elasticidad $=\beta_1$ | $-0{,}3928$ |
| semilog | $\ln q=\beta_0+\beta_1p+\cdots$ | $100(e^{\beta_1}-1)\,\%$ por peso | $-4{,}70\,\%$ |
| lineal-log | $q=\beta_0+\beta_1\ln p+\cdots$ | $\Delta q\approx\beta_1\,\%\Delta p/100$ | $-0{,}0047$ kg por $1\,\%$ |

La **elasticidad** (*elasticity*) del consumo respecto del precio es $\varepsilon_{q,p}=\dfrac{\partial q}{\partial p}\cdot\dfrac pq=\dfrac{\partial\ln q}{\partial\ln p}$: el cambio porcentual de $q$ por cada $1\,\%$ de cambio de $p$. En el modelo lineal depende del punto; en el log-log es constante.

**Proposición 2.4** (la elasticidad en el modelo log-log). En $\ln q=\beta_0+\beta_1\ln p+\gamma^\top z+\varepsilon$ la elasticidad de $q$ respecto de $p$ (con $z$ fijo) es constante e igual a $\beta_1$.

**Demostración · [Proposición 2.4](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html#eco02-elasticidad).** Con $\varepsilon$ fijo, $q=e^{\beta_0+\gamma^\top z+\varepsilon}\,p^{\beta_1}=Ap^{\beta_1}$ con $A$ independiente de $p$. Luego $\partial q/\partial p=\beta_1Ap^{\beta_1-1}$ y

$$
\varepsilon_{q,p}=\frac{\partial q}{\partial p}\cdot\frac pq=\beta_1Ap^{\beta_1-1}\cdot\frac{p}{Ap^{\beta_1}}=\beta_1.\qquad\blacksquare
$$

∎

En el semilog, $\ln q=\beta_0+\beta_1p+\cdots$, el coeficiente es una **semielasticidad** (*semi-elasticity*: el cambio porcentual de $q$ por cada unidad de $p$), y la lectura «$100\beta_1\,\%$ por unidad» es una aproximación que falla cuando $\beta_1$ no es pequeño.

**Proposición 2.5** (el efecto exacto en el modelo semilog). En $\ln q=\beta_0+\beta_1p+\cdots$ un aumento de una unidad de $p$ multiplica $q$ por $e^{\beta_1}$: el cambio porcentual exacto es $100(e^{\beta_1}-1)\,\%$, que difiere de $100\beta_1\,\%$ en el término $100(\beta_1^2/2+\cdots)$. Para un cambio $\Delta p$ el factor es $e^{\beta_1\Delta p}$.

**Demostración · [Proposición 2.5](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html#eco02-semilog).** La razón entre los consumos antes y después, con todo lo demás fijo, es $q_1/q_0=e^{\beta_0+\beta_1(p+1)+\cdots}/e^{\beta_0+\beta_1p+\cdots}=e^{\beta_1}$, de modo que el cambio relativo es $e^{\beta_1}-1$. El desarrollo $e^{\beta_1}-1=\beta_1+\beta_1^2/2+\beta_1^3/6+\cdots$ muestra la diferencia con la aproximación $\beta_1$. $\blacksquare$

∎

Con $\beta_1=-0{,}0481$ (error estándar $0{,}0036$) el efecto exacto es $100(e^{-0{,}0481}-1)=-4{,}70\,\%$ y la aproximación da $-4{,}81\,\%$: casi igual. Pero con $\Delta p=5$ pesos, $e^{-0{,}2405}-1=-21{,}4\,\%$, no $-24{,}1\,\%$. La forma lineal tiene coeficiente $-0{,}0573$ y elasticidad en las medias ($p=7{,}053$, $q=1{,}154$) $-0{,}0573\cdot7{,}053/1{,}154=-0{,}350$, parecida al $-0{,}393$ del log-log: las cuatro formas dicen casi lo mismo cerca del centro, y las $R^2$ ($0{,}934$ lineal, $0{,}932$ log-log, $0{,}928$ semilog, $0{,}934$ lineal-log) no discriminan. Un $R^2$ solo se compara entre modelos con la misma variable explicada: el log-log y el semilog explican $\ln q$, los otros $q$ (con $\operatorname{corr}^2(q,e^{\widehat{\ln q}})=0{,}934$ queda en el mismo nivel). Se elige por la interpretación, por la forma de los datos (una elasticidad constante es una hipótesis) y, si hace falta, con la prueba RESET (*regression specification error test*) del capítulo 3.

*Diagrama: Las cuatro formas funcionales sobre los mismos datos del café: casi la misma curva, cuatro lecturas* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html#02-diagrama-5))

*Diagrama: Cómo se lee el coeficiente del precio en cada forma funcional, con las cifras del café* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html#02-diagrama-10))

Una curva de Engel con los hogares muestra la forma lineal. En la regresión del gasto en café sobre el ingreso mensual, el número de personas, la región (base: Centro) y la zona urbana, cada peso más de ingreso aumenta el gasto en $0{,}00297$ (error estándar $0{,}00014$) y cada persona más en $2{,}53$; el Norte gasta $1{,}89$ menos que el Centro, el Sur $4{,}93$ más, y los urbanos $1{,}70$ más ($R^2=0{,}714$). La elasticidad-ingreso en las medias es $0{,}383$: el café es un bien necesario, y un $10\,\%$ más de ingreso aumenta el gasto un $3{,}8\,\%$.

> **Laboratorio interactivo: Cambia la forma funcional y mira cómo cambia la lectura del coeficiente del precio**
>
> Eliges lineal, log-log, semilog o lineal-log para la demanda de café, el precio en que evalúas y el tamaño del alza. El laboratorio muestra la curva ajustada, el efecto en porcentaje y la elasticidad en ese punto. ¿En qué precio las cuatro formas más se parecen y cuándo más se separan?
>
> Las cuatro regresiones llevan el ingreso (en el nivel que corresponde a la forma) y las ficticias de trimestre; la curva es el consumo ajustado variando el precio, con el ingreso en su media y los trimestres en proporciones iguales. Los puntos son lo observado ajustado a esas mismas condiciones. Datos: 120 trimestres.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html#02-lab-2

## Intervalos de confianza y pruebas de hipótesis sobre los coeficientes

Con errores normales, $(\hat\beta_j-\beta_j)/\text{e.e.}(\hat\beta_j)$ sigue una $t$ de $n-k$ grados de libertad ([Modelos lineales](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html) lo demuestra), y de ahí el **intervalo de confianza** (*confidence interval*, el rango de valores del parámetro compatibles con los datos al nivel elegido) $\hat\beta_j\pm t_{1-\alpha/2,\,n-k}\text{e.e.}(\hat\beta_j)$. Con $n-k=114$ el valor crítico del $95\,\%$ es $1{,}981$ (casi el $1{,}96$ normal). Para la elasticidad precio, $-0{,}3928\pm1{,}981\cdot0{,}0254$ da $[-0{,}4431;\,-0{,}3425]$; para el ingreso, $[0{,}5821;\,0{,}6570]$.

Ese intervalo permite contestar preguntas **de economía**:

- ¿La demanda es elástica? Es elástica si $\beta_1<-1$. Con $t=(-0{,}3928+1)/0{,}0254=23{,}92$ ($p=3\cdot10^{-46}$) se rechaza que valga $-1$: es inelástica, con certeza.
- ¿El consumo crece menos que el ingreso? Con $\beta_2=0{,}6195$ y $t=(0{,}6195-1)/0{,}0189=-20{,}1$, el café es un bien necesario.
- ¿Existe efecto estacional? La $F$ de que T2, T3 y T4 sean cero a la vez vale $135{,}4$ ($p=2\cdot10^{-37}$): sí, y mucho.

Pero también hay una advertencia, y sale de comparar con los valores verdaderos, que se revelan aquí. Los coeficientes con que se generaron los datos son $-0{,}45$ y $0{,}70$, y el intervalo del precio, $[-0{,}443;\,-0{,}342]$, **no contiene** el $-0{,}45$: el contraste da $t=(-0{,}3928+0{,}45)/0{,}0254=2{,}255$ ($p=0{,}026$), y el del ingreso, $t=(0{,}6195-0{,}70)/0{,}0189=-4{,}255$. La regresión estática se queda corta porque omite la **dinámica**: el consumo de hoy depende del de ayer. La estimación es precisa, pero apunta cerca y no en el blanco. Una pregunta sobre sesgo no se responde con un intervalo de confianza, que solo mide el azar de muestreo. El capítulo 8 lo arregla con rezagos y el 10 explica el porqué.

Las pruebas conjuntas dependen de que las dos estimaciones están correlacionadas. Entre $\hat\beta_1$ y $\hat\beta_2$ la covarianza es $-0{,}000374$ y la correlación $-0{,}779$: las dos estimaciones se compensan: si el precio sale más elástico, el ingreso sale más elástico (un coeficiente de precio más negativo va con un coeficiente de ingreso mayor). La región de confianza conjunta del $95\,\%$ es una elipse inclinada, no el rectángulo de los dos intervalos, y el punto $(-0{,}45;\,0{,}70)$ queda fuera.

*Diagrama: La elipse de confianza conjunta del 95 % de las dos elasticidades, el rectángulo de los intervalos individuales y el punto verdadero fuera de los dos* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html#02-diagrama-7))

Para varias restricciones a la vez se usa la $F$; sus tres versiones (la de **Wald**, la **razón de verosimilitudes** o LR, *likelihood ratio*, y el **multiplicador de Lagrange** o LM, *Lagrange multiplier*) son el tema del capítulo 3.

## Variables ficticias y efectos estacionales

Una **variable ficticia** (*dummy variable*) vale $1$ si se cumple una condición y $0$ si no. Para una variable con $m$ categorías (cuatro trimestres) se incluyen $m-1$ ficticias y la constante; la categoría omitida es la **base**. En la demanda, la base es el primer trimestre y los coeficientes son diferencias con él: T2 $-0{,}0698$, T3 $-0{,}0953$, T4 $-0{,}0010$. En logaritmos, el efecto exacto es $100(e^b-1)$: el segundo trimestre consume un $6{,}74\,\%$ menos que el primero, el tercero un $9{,}09\,\%$ menos y el cuarto, igual ($-0{,}10\,\%$, no distinto de cero). Esto concuerda con los consumos medios: $1{,}183$, $1{,}131$, $1{,}114$ y $1{,}188$ kg.

Lo que hace una ficticia es **desplazar el intercepto**: cada trimestre tiene su propia constante y la misma pendiente. Quitar las ficticias importa: sin ellas la elasticidad precio es $-0{,}1649$, no $-0{,}3928$, porque el trimestre se confunde con el precio.

*Diagrama: Los efectos de cada trimestre respecto del primero, con su intervalo, y el consumo medio por trimestre* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html#02-diagrama-8))

¿Por qué $m-1$ y no $m$? La razón es una propiedad de $X$.

**Proposición 2.6** (la trampa de las variables ficticias). Si $X$ contiene la constante y las $m$ ficticias de una variable con $m$ categorías exhaustivas y excluyentes, sus columnas son linealmente dependientes: $\operatorname{rango}(X)<k$, la matriz $X^\top X$ es singular y las ecuaciones normales tienen infinitas soluciones. Sin la constante (o sin una ficticia), el rango es completo.

**Demostración · [Proposición 2.6](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html#eco02-ficticias).** En cada fila exactamente una ficticia vale $1$ y las demás $0$, de modo que $D_1+\cdots+D_m=\mathbf 1$, la columna de unos. Entonces $\mathbf 1-D_1-\cdots-D_m=0$ es una combinación lineal no trivial de las columnas, y $\operatorname{rango}(X)\le k-1$. Si $X^\top Xc=0$ entonces $c^\top X^\top Xc=\|Xc\|^2=0$, luego $Xc=0$ y el núcleo de $X^\top X$ es el de $X$: no vacío, de modo que $X^\top X$ no es invertible. Si $\hat\beta$ resuelve las ecuaciones normales, también $\hat\beta+\lambda c$ con $Xc=0$ para cualquier $\lambda$, y todas dan el mismo ajuste $X\hat\beta$. Quitando una columna, el rango se recupera si las restantes son independientes, que es el caso con la constante y $m-1$ ficticias. $\blacksquare$

∎

*Diagrama: La trampa de las ficticias: la columna de unos es la suma de las cuatro ficticias, y las dos salidas* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html#02-diagrama-9))

Con los datos, el modelo completo con la constante, el precio, el ingreso y las cuatro ficticias tiene $k=7$ columnas, pero su rango es $6$: la inversa de $X^\top X$ no existe y el programa avisa con un error o devuelve una inversa inestable (condición del orden de $10^{16}$). La salida sin constante da los **niveles** de cada trimestre: $-3{,}722$, $-3{,}792$, $-3{,}817$, $-3{,}723$ (los de la base más cada diferencia). Es el mismo ajuste, con otra parametrización.

> **Laboratorio interactivo: Variables ficticias: activa los trimestres y mira desplazarse el intercepto de cada estación, e incluye los cuatro con constante**
>
> Marcas la constante y los trimestres que quieres. Con tres ficticias, la constante y la base, el ajuste es el del capítulo; con las cuatro y constante, el programa detecta que $X^\top X$ no tiene inversa y muestra el rango. ¿Cuál es el nivel de cada trimestre en el modelo sin constante?
>
> Cada modelo incluye el logaritmo del precio y del ingreso. T1 es enero a marzo y T4 octubre a diciembre. Con la constante y las cuatro ficticias, T1 + T2 + T3 + T4 = 1 = constante: una columna es combinación de las otras, el rango de X es k − 1 y X′X no tiene inversa. Sin constante, cada ficticia es directamente el intercepto de su trimestre.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html#02-lab-4

> **En la práctica.** Con datos trimestrales, un modelo sin estación suele estar mal especificado. Agrega las ficticias de trimestre y compara con la regresión sin ellas: si el coeficiente del precio cambia mucho, la estación estaba contaminando el efecto. Y desconfía de un programa que no se queja de $m$ ficticias con constante: probablemente descartó una por su cuenta.

### Práctica (en la terminal): Estima la demanda de café log-log con `statsmodels.formula.api.ols`, lee el intervalo de la elasticidad y comprueba Frisch-Waugh-Lovell

Trabajas en la carpeta `econometria` del [cap. 1](https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html), con su entorno virtual activado; si llegas directo, crea la carpeta y el entorno como dice el cap. 1. El programa estima el modelo con la fórmula `lq ~ lp + ly + C(trim)`, imprime la tabla de coeficientes, el intervalo del $95\,\%$ y los contrastes de que la elasticidad vale $-1$ y $-0{,}45$, hace la regresión entre residuos de FWL y cuenta el rango de la matriz con la constante y las cuatro ficticias. Todo es ficticio.

```
# Windows
cd $HOME\econometria
.venv\Scripts\activate
curl.exe -O https://aaramirez.github.io/mate-econometria/datos/eco.py

# macOS y Linux
cd ~/econometria
source .venv/bin/activate
curl -O https://aaramirez.github.io/mate-econometria/datos/eco.py
```

1. Guarda este programa como `demanda.py`.

```
"""Cap. 2: demanda log-log del café con statsmodels, intervalo de la elasticidad, FWL y la trampa de las ficticias.
Uso: python demanda.py   (en la carpeta econometria, con el entorno activado; escribe demanda.png)"""
import matplotlib.pyplot as plt
import numpy as np
import statsmodels.api as sm
import statsmodels.formula.api as smf

from eco import trimestral

t = trimestral()
t = t.assign(trim=t.index.quarter)

m = smf.ols("lq ~ lp + ly + C(trim)", data=t).fit()
print(m.summary().tables[1])
print(f"\nR² {m.rsquared:.4f}, R² ajustado {m.rsquared_adj:.4f}, sigma {np.sqrt(m.scale):.4f}, grados de libertad {int(m.df_resid)}")

ic = m.conf_int().loc["lp"]
print(f"\nElasticidad precio {m.params['lp']:.4f}, IC del 95 % [{ic[0]:.4f}; {ic[1]:.4f}]")
print("¿El intervalo contiene -1?", ic[0] < -1 < ic[1])
print("Contraste de que la elasticidad vale -1:", m.t_test("lp = -1"))
print("Contraste de que vale -0,45 (el valor verdadero del modelo):", m.t_test("lp = -0.45"))

# Frisch-Waugh-Lovell: residualizar y y lp por los controles da la misma pendiente
ctl = "ly + C(trim)"
ry = smf.ols(f"lq ~ {ctl}", data=t).fit().resid
rp = smf.ols(f"lp ~ {ctl}", data=t).fit().resid
fwl = sm.OLS(ry, rp).fit()
print(f"\nFWL: pendiente entre residuos {fwl.params.iloc[0]:.4f} (modelo completo {m.params['lp']:.4f})")

# Cuatro ficticias con la constante: X'X no tiene inversa
X = np.column_stack([np.ones(len(t))] + [(t.trim == k).astype(float) for k in (1, 2, 3, 4)])
print(f"\nConstante y cuatro ficticias: columnas {X.shape[1]}, rango {np.linalg.matrix_rank(X)}")

fig, ejes = plt.subplots(1, 2, figsize=(10, 4))
ejes[0].scatter(rp, ry, s=10, alpha=0.7)
xs = np.linspace(rp.min(), rp.max(), 2)
ejes[0].plot(xs, fwl.params.iloc[0] * xs, color="C3")
ejes[0].set_title("Regresión parcial: residuo de lq contra residuo de lp")
ejes[1].plot(t.index.to_timestamp(), t.lq, label="observado")
ejes[1].plot(t.index.to_timestamp(), m.fittedvalues, label="ajustado")
ejes[1].legend()
ejes[1].set_title("Logaritmo del consumo")
plt.tight_layout()
plt.savefig("demanda.png", dpi=120)
plt.show()
```

2. Córrelo.

```
# Windows
python demanda.py

# macOS y Linux
python3 demanda.py
```

3. Cambia la fórmula a `lq ~ lp` y a `lq ~ lp + ly` y mira cómo se mueve el coeficiente del precio.

**Qué observar:** que el coeficiente de `lp` es la elasticidad ($-0{,}3928$) y que su intervalo, de $-0{,}443$ a $-0{,}342$, está lejos de $-1$: la demanda es inelástica. Que la pendiente entre residuos es la misma que la del modelo completo. Que sin controles el coeficiente es $+0{,}300$ y con el ingreso solo $-0{,}165$. Y que la matriz de solo la constante y las cuatro ficticias tiene 5 columnas y rango 4.

## Ejercicios

**Ejercicio 2.1** ★☆☆. Con la elasticidad $-0{,}3928$ de la demanda, (a) ¿en cuánto cambia el consumo si el precio sube un $10\,\%$? Da la aproximación lineal y el valor exacto con $(1{,}10)^{-0{,}3928}-1$. (b) ¿Y con el ingreso $0{,}6195$ si baja un $5\,\%$?

**Pista.** La aproximación es $\beta\cdot\%\Delta$; el valor exacto, el factor elevado a $\beta$ menos uno.

**Solución.** (a) La aproximación da $-3{,}93\,\%$; el exacto, $e^{-0{,}3928\ln1{,}1}-1=e^{-0{,}03744}-1=-3{,}67\,\%$. (b) $0{,}6195\cdot(-5)=-3{,}10\,\%$ aproximado, y $0{,}95^{0{,}6195}-1=-3{,}13\,\%$ exacto.

**Ejercicio 2.2** ★☆☆. El intervalo de confianza de T3 es $-0{,}0953\pm1{,}981\cdot0{,}0057$. Calcúlalo y conviértelo en un intervalo del efecto en porcentaje con $100(e^b-1)$. ¿Incluye el cero?

**Pista.** Convierte los dos extremos con la exponencial, no el centro más o menos algo.

**Solución.** El intervalo es $[-0{,}1066;\,-0{,}0840]$. En porcentaje, $100(e^{-0{,}1066}-1)=-10{,}11\,\%$ y $100(e^{-0{,}0840}-1)=-8{,}06\,\%$. No incluye el cero: el tercer trimestre consume entre $8\,\%$ y $10\,\%$ menos que el primero.

**Ejercicio 2.3** ★★☆. En el modelo lineal, con $\hat\beta_1=-0{,}0573$, precio medio $7{,}053$ y consumo medio $1{,}154$, calcula la elasticidad en las medias. En el semilog, con $\hat\beta_1=-0{,}0481$, calcula la elasticidad en el precio medio. ¿Por qué las dos difieren del $-0{,}3928$?

**Pista.** En el lineal, $\hat\beta_1p/q$; en el semilog, $\hat\beta_1p$.

**Solución.** Lineal: $-0{,}0573\cdot7{,}053/1{,}154=-0{,}350$. Semilog: $-0{,}0481\cdot7{,}053=-0{,}339$. Difieren porque cada forma impone una curva distinta (la elasticidad del lineal crece con el precio, la del semilog también, la del log-log es constante) y solo coinciden cerca del centro de los datos.

**Ejercicio 2.4** ★★☆. Prueba que, en un modelo con constante, los residuos de MCO suman cero y son ortogonales a cada regresor. Usa las ecuaciones normales.

**Pista.** Las ecuaciones normales son $X^\top e=0$; ¿qué fila de $X^\top$ corresponde a la constante?

**Solución.** De $X^\top X\hat\beta=X^\top y$ sigue $X^\top (y-X\hat\beta)=X^\top e=0$: cada columna de $X$ es ortogonal a $e$. La primera columna es de unos, y $\mathbf 1^\top e=\sum e_i=0$.

**Ejercicio 2.5** ★★☆. El $R^2$ parcial del precio se calcula como $t^2/(t^2+n-k)$. Con $t=-15{,}47$ y $114$ grados de libertad, calcula su valor y compáralo con el cuadrado de la correlación $-0{,}823$ entre los residuos del consumo y del precio.

**Pista.** $15{,}47^2\approx239{,}4$. La correlación entre residuos, al cuadrado, es el $R^2$ de la regresión entre residuos.

**Solución.** $239{,}4/(239{,}4+114)=0{,}677$. Y $0{,}823^2=0{,}677$: coinciden, porque por FWL el $t$ del precio es el de la regresión entre residuos (salvo los grados de libertad) y su $R^2$ es el parcial.

**Ejercicio 2.6** ★★★. Con errores normales, $\hat\sigma^2_{MV}=e^\top e/n$. Demuestra que $E[\hat\sigma^2_{MV}]=\sigma^2(n-k)/n$ y calcula cuántas veces menor es con $n=20$, $k=6$. ¿Es consistente?

**Pista.** Usa $e=M\varepsilon$ con $M=I-X(X^\top X)^{-1}X^\top$ y $E[\varepsilon^\top M\varepsilon]=\sigma^2\operatorname{tr}M$.

**Solución.** $e^\top e=\varepsilon^\top M\varepsilon$ y $E[\varepsilon^\top M\varepsilon]=\sigma^2\operatorname{tr}M=\sigma^2(n-k)$ porque $\operatorname{tr}M=n-\operatorname{tr}[(X^\top X)^{-1}X^\top X]=n-k$. Luego $E[\hat\sigma^2_{MV}]=\sigma^2(n-k)/n$; con $n=20$ y $k=6$ vale $0{,}7\sigma^2$, un $30\,\%$ menos. Es consistente porque $(n-k)/n\to1$.

**Ejercicio 2.7** ★★★. Demuestra que en el modelo con constante y $m-1$ ficticias el coeficiente de una ficticia es la diferencia entre la media de su categoría y la de la base, cuando no hay más regresores. Compruébalo con los consumos medios de T1 ($1{,}1827$) y T3 ($1{,}1143$) en kilogramos.

**Pista.** Sin otros regresores, el ajuste de cada categoría es su media muestral. Escribe $\hat\beta_0$ y $\hat\beta_0+\hat\beta_3$.

**Solución.** Con $X=[\mathbf1,D_2,\dots,D_m]$ el espacio de columnas contiene las ficticias de las $m$ categorías (la base es $\mathbf 1-\sum D_j$), y la proyección de $y$ sobre ese espacio da en cada categoría su media. Entonces $\hat\beta_0=\bar y_{\text{base}}$ y $\hat\beta_0+\hat\beta_j=\bar y_j$. Con las medias de consumo, la diferencia de T3 con T1 es $1{,}1143-1{,}1827=-0{,}0684$ kg, un $-5{,}8\,\%$; con las ficticias y los controles de la demanda, en logaritmos, es $-0{,}0953$, pues ahora el precio y el ingreso también varían entre trimestres.

## Con la IA

### Prompt para la IA: Lee mis coeficientes

```
Te paso la tabla de una regresión (variable explicada, forma funcional, coeficientes, errores estándar, $n$ y $k$). Dime, en este orden: cómo se lee cada coeficiente según la forma funcional y las unidades; cuáles tienen un intervalo del 95 % que incluye el cero; qué variable «controla» a cuál (qué variaciones comparo); y qué dos cosas en mis datos podrían hacer que esa lectura fuera engañosa. Que ninguna lectura sea causal salvo que lo justifiques.
```

## La idea clave

El modelo $y=X\beta+\varepsilon$ se estima con $\hat\beta=(X^\top X)^{-1}X^\top y$, que con errores normales es también el de máxima verosimilitud (con $e^\top e/n$ para la varianza, un poco sesgado) y que deja de ser el más eficiente con colas pesadas. El teorema de Frisch-Waugh-Lovell dice qué es «controlar»: cada coeficiente es la pendiente entre los residuos de $y$ y de esa variable, tras quitarles lo que explican las demás. En el café, controlar por el ingreso y los trimestres cambia el $+0{,}300$ en $-0{,}3928$. La lectura depende de la forma funcional: en log-log es la elasticidad, en semilog el efecto es $100(e^b-1)\,\%$. Y una ficticia por categoría **más** la constante hace singular a $X^\top X$.

*Un coeficiente de regresión múltiple es el efecto de una variable después de quitarle lo que explican las demás.*

## Pruébate

### Pruébate

- **¿Qué resuelven las ecuaciones normales?**
  Respuesta: $X^\top Xb=X^\top y$: hacen que el residuo sea ortogonal a todas las columnas de $X$.
- **¿Cuándo coinciden MCO y MV?**
  Respuesta: Con errores normales, donde la verosimilitud es una constante menos la suma de cuadrados.
- **¿Qué dice Frisch-Waugh-Lovell?**
  Respuesta: Que el coeficiente de $X_2$ es la pendiente de $M_1y$ sobre $M_1X_2$, con $M_1$ la matriz que quita los controles.
- **¿Cómo se lee el coeficiente en un modelo log-log?**
  Respuesta: Es la elasticidad: el cambio porcentual de la explicada por un $1\,\%$ de la explicativa.
- **¿Cuál es el efecto exacto de una unidad en un semilog?**
  Respuesta: $100(e^{\beta}-1)\,\%$.
- **¿Por qué no pueden entrar la constante y las cuatro ficticias?**
  Respuesta: Porque su suma es la columna de unos: $X$ pierde rango y $X^\top X$ no tiene inversa.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es la regresión cuantílica y qué ventaja tiene sobre MCO cuando hay valores atípicos?
   Pista: busca «quantile regression Koenker Bassett».
2. ¿Qué es la transformación de Box-Cox y cómo elige entre lineal y log?
   Pista: busca «Box-Cox transformation regression».
3. ¿Cómo se interpretan los coeficientes de una regresión con logaritmo cuando la variable vale cero?
   Pista: busca «log of zero regression inverse hyperbolic sine».

## Para saber más

### Para saber más

- [Modelos lineales: el modelo como proyección](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html) · la teoría completa del estimador MCO, de la que este capítulo usa los resultados
- [Modelos lineales: Gauss-Markov](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html) · MCO es el mejor estimador lineal insesgado y coincide con la MV normal
- [Modelos lineales: variables cualitativas](https://aaramirez.github.io/mate-modelos-lineales/10-variables-cualitativas.html) · las ficticias y su codificación desde el ángulo estadístico
- [Frisch-Waugh-Lovell (Wikipedia)](https://en.wikipedia.org/wiki/Frisch%E2%80%93Waugh%E2%80%93Lovell_theorem) · el teorema y su historia, en inglés
- [statsmodels: fórmulas](https://www.statsmodels.org/stable/example_formulas.html) · la sintaxis de ols con fórmulas, como la de la práctica
- [Econometrics with R: regresión múltiple](https://www.econometrics-with-r.org/6-rmwmr.html) · el tema del capítulo con código de R

---

# Estimación con restricciones y errores de especificación

*La teoría económica casi siempre dice algo sobre los coeficientes: que dos elasticidades suman uno, que un efecto es cero, que la función no cambió de un año a otro. Este capítulo enseña a imponer esas restricciones, a contrastarlas con una F (en la Cobb-Douglas de 150 tostadoras, la suma de elasticidades vale 1,0075 y F = 0,194, p = 0,660: se mantienen los rendimientos constantes) y a ver que Wald, razón de verosimilitudes y multiplicador de Lagrange son tres lecturas de una misma diferencia de sumas de cuadrados, siempre en el orden Wald ≥ razón de verosimilitudes ≥ multiplicador de Lagrange. Luego mira lo que cuesta especificar mal: omitir las personas del hogar infla la pendiente del ingreso de 0,003017 a 0,003795; omitir el ingreso de la demanda de café vuelve positiva la elasticidad precio (de −0,393 a +0,255); agregar una variable irrelevante apenas ensancha el error estándar. Cierra con la prueba RESET para la forma funcional y la prueba de Chow para el cambio estructural.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html.

El material de Matemática está en proceso de curado: puede tener errores.

El [capítulo 2](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html) estimó la demanda de café con mínimos cuadrados ordinarios (MCO, *ordinary least squares*) y leyó cada coeficiente como una elasticidad. Falta decidir qué creer de esos números. La teoría suele afirmar algo concreto sobre ellos, y cada afirmación es una **restricción** (*restriction*) sobre el vector de coeficientes. Además, el modelo mismo puede estar mal escrito: faltarle una variable, sobrarle otra, tener la forma equivocada o cambiar de coeficientes a mitad de la muestra. Aquí se aprende a imponer restricciones, a contrastarlas y a vigilar la especificación. La teoría general de la hipótesis lineal está en [Modelos lineales](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html); este capítulo la usa con el ojo del econometrista y le suma lo que ese curso no hace: las tres pruebas asintóticas, los errores de especificación y las pruebas que los detectan.

> **Imagínalo así.** Un arquitecto que dibuja una casa tiene dos fuentes de error. Puede exigirle al plano una regla que no se cumple (que los dos pisos midan igual cuando uno es más largo), o puede olvidar un muro de carga. Contrastar una restricción es medir si la regla cabe en el plano. Vigilar la especificación es recorrer la obra buscando muros que faltan, muros que sobran y vigas torcidas. El plano siempre se ve bien en el papel (el R² es alto): hay que ir a la obra.

*Diagrama: **Las pruebas de especificación, en orden.** Se estima; se contrastan las restricciones que pide la teoría; se revisa si falta o sobra alguna variable; se contrasta la forma funcional (RESET, *regression specification error test*) y la estabilidad de los coeficientes (Chow); y solo entonces se usa el modelo. Debajo de cada paso, lo que sale con los datos del café. La flecha de vuelta indica que una prueba fallida obliga a cambiar el modelo y empezar otra vez.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#03-diagrama-1))

## Mínimos cuadrados restringidos (deducción con multiplicadores de Lagrange)

Se usa la notación del curso: $y=X\beta+\varepsilon$, con $X$ de $n\times k$ y rango $k$, $\hat\beta=(X^\top X)^{-1}X^\top y$, $e=y-X\hat\beta$ y $\text{SCR}_L=e^\top e$ la suma de cuadrados de los residuos (SCR, *residual sum of squares*) del modelo **libre** (*unrestricted*, la L es de libre). Una **restricción lineal** (*linear restriction*) es $R\beta=r$, con $R$ de $J\times k$ y rango $J$, y $r$ un vector de $J$ constantes. Tres ejemplos del café:

- En una función de producción **Cobb-Douglas** (*Cobb-Douglas production function*), $\ln Q=\beta_0+\beta_L\ln L+\beta_K\ln K+\varepsilon$, los **rendimientos constantes a escala** (*constant returns to scale*) piden $\beta_L+\beta_K=1$: $R=(0\;\,1\;\,1)$, $r=1$, $J=1$.
- Que la demanda tenga elasticidad ingreso unitaria es $\beta_y=1$.
- Que las cuatro estaciones no importen, en la demanda trimestral, son tres ceros ($J=3$).

Una vez que se cree la restricción, conviene estimar con ella impuesta: es más eficiente si es verdad, porque usa información que de otro modo se desperdicia. El estimador sale de un problema de optimización con restricciones.

**Teorema 3.1** (mínimos cuadrados restringidos). Sea $Q=R(X^\top X)^{-1}R^\top$ (de $J\times J$). El problema $\min_\beta\,(y-X\beta)^\top(y-X\beta)$ sujeto a $R\beta=r$ tiene una solución única, el estimador de **mínimos cuadrados restringidos** (*restricted least squares*),

$$
\hat\beta_R=\hat\beta-(X^\top X)^{-1}R^\top Q^{-1}\,(R\hat\beta-r).\tag{3.1}
$$

**Demostración · [Teorema 3.1](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#eco03-mcr).** Se forma el lagrangiano $\mathcal L(\beta,\lambda)=\tfrac12(y-X\beta)^\top(y-X\beta)+\lambda^\top(R\beta-r)$, con un **multiplicador de Lagrange** (*Lagrange multiplier*) $\lambda\in\mathbb R^J$ por restricción. La condición de primer orden en $\beta$ es $-X^\top(y-X\beta)+R^\top\lambda=0$, es decir $X^\top X\beta=X^\top y-R^\top\lambda$, y al multiplicar por $(X^\top X)^{-1}$ queda $\beta=\hat\beta-(X^\top X)^{-1}R^\top\lambda$. Se impone la restricción: $R\beta=R\hat\beta-Q\lambda=r$, de donde $\lambda=Q^{-1}(R\hat\beta-r)$. La matriz $Q$ es invertible: $(X^\top X)^{-1}$ es definida positiva y $R$ tiene rango $J$, luego $v^\top Qv=(R^\top v)^\top(X^\top X)^{-1}(R^\top v)>0$ si $v\ne0$. Al sustituir $\lambda$ aparece [(3.1)](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#eq:eco03-mcr). Es un mínimo global y único: la función objetivo es estrictamente convexa (su hessiano $X^\top X$ es definido positivo) y el conjunto $\{R\beta=r\}$ es un subespacio afín, de modo que el único punto estacionario es el mínimo. $\blacksquare$

∎

La fórmula se lee sola: el estimador restringido es el libre **corregido** por cuánto incumple el libre la restricción, $R\hat\beta-r$, repartido entre los coeficientes según su precisión. Si $\hat\beta$ ya cumple $R\hat\beta=r$, la corrección es cero. El multiplicador $\hat\lambda=Q^{-1}(R\hat\beta-r)$ es el «precio» de la restricción: cuánto sube la suma de cuadrados por cada unidad que se fuerza. Será el punto de partida de la prueba del multiplicador de Lagrange.

El cuadrado de ese precio tiene una forma geométrica, que sale de un teorema de Pitágoras.

**Corolario 3.2** (el costo de restringir). Si $e_R=y-X\hat\beta_R$ y $\text{SCR}_R=e_R^\top e_R$, entonces

$$
\text{SCR}_R-\text{SCR}_L=(\hat\beta-\hat\beta_R)^\top X^\top X(\hat\beta-\hat\beta_R)=(R\hat\beta-r)^\top Q^{-1}(R\hat\beta-r)\ \ge 0,\tag{3.2}
$$

con igualdad si y solo si $\hat\beta$ cumple la restricción.

**Demostración · [Corolario 3.2](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#eco03-pitagoras).** Se escribe $e_R=y-X\hat\beta_R=e+X(\hat\beta-\hat\beta_R)$. Como $X^\top e=0$, el producto cruzado $2\,e^\top X(\hat\beta-\hat\beta_R)$ se anula y $e_R^\top e_R=e^\top e+(\hat\beta-\hat\beta_R)^\top X^\top X(\hat\beta-\hat\beta_R)$: es la primera igualdad. Para la segunda, con $d=R\hat\beta-r$ y $A=(X^\top X)^{-1}$, la fórmula [(3.1)](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#eq:eco03-mcr) da $\hat\beta-\hat\beta_R=AR^\top Q^{-1}d$, y entonces $(\hat\beta-\hat\beta_R)^\top X^\top X(\hat\beta-\hat\beta_R)=d^\top Q^{-1}RA\,(X^\top X)\,AR^\top Q^{-1}d=d^\top Q^{-1}(RAR^\top)Q^{-1}d=d^\top Q^{-1}d$, porque $RAR^\top=Q$. Es no negativa porque $Q^{-1}$ es definida positiva, y se anula solo si $d=0$. $\blacksquare$

∎

*Diagrama: **Pitágoras de las sumas de cuadrados.** Esquema no a escala. El residuo libre $e$ es perpendicular al espacio de las columnas de $X$; el ajuste restringido es otro punto de ese espacio, sobre la restricción. El triángulo $y$, $X\hat\beta$, $X\hat\beta_R$ tiene el ángulo recto en $X\hat\beta$, así que $\text{SCR}_R$ es la suma de $\text{SCR}_L$ y del cuadrado de la distancia entre los dos ajustes. Con las tostadoras: $3{,}2926=3{,}2883+0{,}0043$.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#03-diagrama-3))

Con las 150 tostadoras del país del café (producción en toneladas al año, trabajo en empleados y capital en millones de pesos), la regresión libre en logaritmos da $\hat\beta_L=0{,}6062$ (e.e., *error estándar*, la desviación típica estimada del coeficiente: $0{,}0249$) y $\hat\beta_K=0{,}4013$ (e.e. $0{,}0229$), con suma $1{,}0075$ y $\text{SCR}_L=3{,}2883$. Imponer $\beta_K=1-\beta_L$ equivale a regresar $\ln(Q/K)$ sobre $\ln(L/K)$, lo que da $\hat\beta_L^R=0{,}6012$, $\hat\beta_K^R=0{,}3988$ y $\text{SCR}_R=3{,}2926$. Restringir costó $0{,}0043$: casi nada, un $0{,}13\,\%$ de la suma de cuadrados. Es la señal de que la restricción es creíble. La fórmula matricial [(3.1)](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#eq:eco03-mcr) reproduce los mismos coeficientes.

> **Laboratorio interactivo: Rendimientos constantes a escala en una Cobb-Douglas: impón la restricción y mira el estadístico F**
>
> Usas las 150 tostadoras (o solo las primeras 30, 50 o 100). Eliges el valor de la suma $\beta_L+\beta_K$ bajo la hipótesis y ves la recta de la restricción en el plano de las dos elasticidades, el punto libre, el restringido (donde la recta toca la elipse más pequeña posible) y la elipse crítica del 5 %. ¿Qué valor de la suma deja de rechazarse? ¿Qué pasa con muestras de 30? Comprueba que la F por sumas de cuadrados, la F de la fórmula matricial y $t^2$ son el mismo número.
>
> Cobb-Douglas de las tostadoras: log(producción) = β₀ + β_L log(trabajo) + β_K log(capital) + error. La elipse verde es el contorno de las estimaciones que no se rechazan al 5 %; la azul de rayas, la mínima que toca la recta de H₀, y el punto restringido es donde la toca. Si la recta no entra en la elipse verde, la restricción se rechaza. El F es exactamente el nivel de esa elipse tangente.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#03-lab-2

## La prueba F de restricciones lineales

Cuando $\hat\beta$ incumple poco la restricción, $\text{SCR}_R$ casi no se separa de $\text{SCR}_L$. La prueba pregunta si la diferencia es mayor de lo que el azar explicaría. Hay que compararla con la escala natural de la suma de cuadrados, que es $\hat\sigma^2=\text{SCR}_L/(n-k)$.

**Teorema 3.3** (la prueba F de restricciones lineales). Con la hipótesis nula $H_0:R\beta=r$, el estadístico

$$
F=\frac{(R\hat\beta-r)^\top Q^{-1}(R\hat\beta-r)}{J\,s^2}=\frac{(\text{SCR}_R-\text{SCR}_L)/J}{\text{SCR}_L/(n-k)},\qquad s^2=\frac{\text{SCR}_L}{n-k},\tag{3.3}
$$

tiene las dos formas iguales, y si además $\varepsilon\sim N(0,\sigma^2I)$ y $H_0$ es cierta, $F\sim F_{J,\,n-k}$ (la distribución de Snedecor, *F distribution*).

**Demostración · [Teorema 3.3](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#eco03-f).** La igualdad de las dos formas es exactamente el corolario [Corolario 3.2](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#eco03-pitagoras): el numerador del primer cociente es $\text{SCR}_R-\text{SCR}_L$. Para la distribución, bajo $H_0$ se tiene $R\hat\beta-r=R(\hat\beta-\beta)=R(X^\top X)^{-1}X^\top\varepsilon$, un vector normal de media cero y covarianza $\sigma^2Q$; la forma cuadrática $d^\top Q^{-1}d/\sigma^2$ de un normal con su propia covarianza es una $\chi^2_J$. Por otro lado, $\text{SCR}_L=\varepsilon^\top M_X\varepsilon$ y $\text{SCR}_L/\sigma^2\sim\chi^2_{n-k}$. Los dos vectores $\hat\beta-\beta=(X^\top X)^{-1}X^\top\varepsilon$ y $e=M_X\varepsilon$ son conjuntamente normales y no correlacionados, porque $(X^\top X)^{-1}X^\top\sigma^2M_X=0$, así que son independientes, y también lo son sus formas cuadráticas. Un cociente de dos $\chi^2$ independientes, cada una dividida entre sus grados de libertad, es una $F_{J,n-k}$. $\blacksquare$

∎

Con una sola restricción, $J=1$, la $F$ es el cuadrado de una $t$: $F=t^2$ con $t=(R\hat\beta-r)/\sqrt{s^2Q}$. En las tostadoras, la suma estimada vale $1{,}0075$ con error estándar $0{,}0170$ (las dos elasticidades están correlacionadas $-0{,}75$, y eso hace que la suma sea mucho más precisa que cada una) y $t=0{,}0075/0{,}0170=0{,}44$. Así,

$$
F=\frac{(3{,}2926-3{,}2883)/1}{3{,}2883/147}=0{,}194,\qquad p=0{,}660.
$$

El valor crítico del 5 % de la $F_{1,147}$ es $3{,}905$: no se rechaza. Los datos no contradicen los rendimientos constantes a escala. Si la restricción es cierta, imponerla gana precisión: queda un solo coeficiente libre de elasticidad en vez de dos. Cuando la restricción es falsa, el contraste lo nota: con $H_0:\beta_L+\beta_K=0{,}95$ la F es $11{,}5$; con $1{,}05$, $6{,}3$; con $1{,}1$, $29{,}7$ (el último, casi $2\cdot10^{-7}$ de valor $p$).

*Diagrama: **La prueba F, de las dos regresiones al veredicto.** A la izquierda, el modelo libre (3 coeficientes, $\text{SCR}_L=3{,}2883$) y el restringido (2 coeficientes, $\text{SCR}_R=3{,}2926$); al centro, la fórmula; a la derecha abajo, la densidad $F_{1,147}$ con la región de rechazo y el observado $F=0{,}194$, muy lejos de ella.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#03-diagrama-4))

*Diagrama: **La elipse y la recta.** En el plano $(\beta_L,\beta_K)$, la elipse verde es el contorno de nivel $F$ crítica (el de una sola restricción lineal, no la región de confianza conjunta): una recta de restricción que la corte no se rechaza al 5 %. La recta naranja es $\beta_L+\beta_K=1$: la cruza. El punto restringido es donde la recta toca la elipse más pequeña posible, y el nivel de esa elipse es la $F$. La recta de la suma $1{,}1$ queda fuera y se rechaza.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#03-diagrama-2))

Se puede contrastar cualquier conjunto de restricciones al mismo tiempo. Con $J=2$ ($\beta_L+\beta_K=1$ **y** $\beta_L=0{,}6$) la F de las tostadoras es $0{,}099$ (p $=0{,}906$). Un caso útil es la **significancia global** (*overall significance*): todas las pendientes son cero, $J=k-1$; es la F que reporta todo programa de regresión.

### Práctica (en la terminal): Contrasta con `car::linearHypothesis` que la suma de dos elasticidades vale uno, en R

Con la tabla de las 150 tostadoras estimas la Cobb-Douglas libre, contrastas $\beta_L+\beta_K=1$ con `linearHypothesis`, repites la F comparando sumas de cuadrados con el modelo restringido y contrastas también una restricción falsa y dos restricciones a la vez. Trabaja en la carpeta `econometria` del [cap. 1](https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html), con el entorno activado (el programa de R no usa Python, pero así dejas todo en el mismo lugar); si llegas directo, crea la carpeta y el entorno como dice el cap. 1. El programa lee los datos directo de la web, así que no necesita `eco.py`.

```
# Windows
cd $HOME\econometria
.venv\Scripts\activate

# macOS y Linux
cd ~/econometria
source .venv/bin/activate
```

1. Instala el paquete `car` una sola vez. Estas líneas son código de R: se escriben dentro de R (el comando `R` abre la consola), no en la terminal del sistema:

```
install.packages("car")
```

2. Guarda este programa como `restricciones.R`.

```
# Cap. 3: contrastar con car::linearHypothesis que la suma de dos elasticidades vale uno (rendimientos constantes)
library(car)
e <- read.csv("https://aaramirez.github.io/mate-econometria/datos/empresas.csv")
e$lq <- log(e$produccion); e$ll <- log(e$trabajo); e$lk <- log(e$capital)

libre <- lm(lq ~ ll + lk, data = e)                      # modelo libre: tres coeficientes
print(round(summary(libre)$coefficients, 4))
cat("suma de elasticidades:", round(coef(libre)["ll"] + coef(libre)["lk"], 4), "\n")

# 1. La F de la restricción ll + lk = 1 con car
print(linearHypothesis(libre, "ll + lk = 1"))

# 2. La misma F comparando sumas de cuadrados: ln(Q/K) = a + alfa ln(L/K) impone beta_K = 1 - beta_L
restringido <- lm(I(lq - lk) ~ I(ll - lk), data = e)
scr_l <- sum(resid(libre)^2); scr_r <- sum(resid(restringido)^2)
n <- nrow(e); k <- 3; J <- 1
F <- ((scr_r - scr_l) / J) / (scr_l / (n - k))
cat(sprintf("SCR libre = %.4f, SCR restringido = %.4f, F = %.4f, p = %.4f\n", scr_l, scr_r, F, pf(F, J, n - k, lower.tail = FALSE)))
cat(sprintf("alfa (trabajo) = %.4f, beta_K = 1 - alfa = %.4f\n", coef(restringido)[2], 1 - coef(restringido)[2]))

# 3. Una restricción que los datos sí contradicen: suma = 1,1
print(linearHypothesis(libre, "ll + lk = 1.1"))
# 4. Varias restricciones a la vez (J = 2): suma = 1 y elasticidad del trabajo = 0,6
print(linearHypothesis(libre, c("ll + lk = 1", "ll = 0.6")))
```

3. Córrelo en una terminal, con R instalado, o pega el programa en la consola de webR, en `https://webr.r-wasm.org/latest/` (gratis y sin registro; el paquete `car` está disponible allí, y el primer `library(car)` tarda unos segundos en cargar):

```
Rscript restricciones.R
```

**Qué observar:** que los coeficientes libres son $0{,}6062$ y $0{,}4013$ y suman $1{,}0075$; que `linearHypothesis` da $F=0{,}1941$ con valor $p=0{,}6602$ y exactamente la misma $F$ sale de $(3{,}2926-3{,}2883)/(3{,}2883/147)$, con el modelo restringido de $\alpha=0{,}6012$; que con $\beta_L+\beta_K=1{,}1$ la $F$ vale $29{,}684$ (p $=2{,}09\cdot10^{-7}$) y que con las dos restricciones juntas ($J=2$) la $F$ es $0{,}0985$ ($p=0{,}9063$). Esas salidas se verificaron con R en webR.

## Wald, razón de verosimilitudes y multiplicador de Lagrange: tres pruebas para lo mismo

La F es exacta si los errores son normales. Fuera de ese mundo se usan tres pruebas asintóticas con la misma hipótesis nula, que miran la verosimilitud desde tres lados (la teoría general está en [Inferencia estadística](https://aaramirez.github.io/mate-inferencia/08-razon-de-verosimilitudes.html)). Con errores normales, la log-verosimilitud del modelo es $\ell(\beta,\sigma^2)=-\tfrac n2\ln(2\pi\sigma^2)-(y-X\beta)^\top(y-X\beta)/(2\sigma^2)$ y, concentrando $\sigma^2$ en su valor de máxima verosimilitud $\text{SCR}/n$, el máximo vale $\hat\ell=-\tfrac n2[\ln(2\pi)+1+\ln(\text{SCR}/n)]$.

**Definición 3.4** (las tres pruebas). Sean $\hat\ell_L$ y $\hat\ell_R$ el máximo de la log-verosimilitud sin y con la restricción, y $\hat\sigma^2=\text{SCR}_L/n$ y $\tilde\sigma^2=\text{SCR}_R/n$ las varianzas de máxima verosimilitud de cada modelo.

- **Wald** (*Wald test*): mide la distancia entre la estimación libre y la restricción, en unidades de su varianza: $W=(R\hat\beta-r)^\top\bigl[\hat\sigma^2R(X^\top X)^{-1}R^\top\bigr]^{-1}(R\hat\beta-r)$. Solo necesita estimar el modelo libre.
- **Razón de verosimilitudes** (*likelihood ratio test*, LR): mide cuánto baja la verosimilitud al restringir, $\text{LR}=2(\hat\ell_L-\hat\ell_R)$. Necesita los dos modelos.
- **Multiplicador de Lagrange** o de puntaje (*Lagrange multiplier*, LM, o *score test*): mide la pendiente de la log-verosimilitud en el punto restringido, $\text{LM}=u^\top I^{-1}u$, con el puntaje $u=X^\top e_R/\tilde\sigma^2$ y la información $I=X^\top X/\tilde\sigma^2$, es decir $\text{LM}=e_R^\top X(X^\top X)^{-1}X^\top e_R/\tilde\sigma^2$. Solo necesita estimar el modelo restringido, que es la gran ventaja práctica cuando el libre es difícil de estimar.

Las tres convergen a una $\chi^2_J$ bajo $H_0$ cuando $n$ crece. En el modelo lineal con errores normales las tres se escriben solo con las dos sumas de cuadrados.

**Teorema 3.5** (W, LR y LM con sumas de cuadrados). En el modelo lineal con errores normales,

$$
W=n\,\frac{\text{SCR}_R-\text{SCR}_L}{\text{SCR}_L},\qquad \text{LR}=n\ln\frac{\text{SCR}_R}{\text{SCR}_L},\qquad \text{LM}=n\,\frac{\text{SCR}_R-\text{SCR}_L}{\text{SCR}_R}.\tag{3.4}
$$

**Demostración · [Teorema 3.5](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#eco03-forma).** **Wald.** Como $\hat\sigma^2R(X^\top X)^{-1}R^\top=(\text{SCR}_L/n)\,Q$, $W=n\,d^\top Q^{-1}d/\text{SCR}_L$, y por [(3.2)](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#eq:eco03-costo) $d^\top Q^{-1}d=\text{SCR}_R-\text{SCR}_L$. **Razón de verosimilitudes.** De la expresión de $\hat\ell$, $\hat\ell_L-\hat\ell_R=-\tfrac n2[\ln(\text{SCR}_L/n)-\ln(\text{SCR}_R/n)]=\tfrac n2\ln(\text{SCR}_R/\text{SCR}_L)$, y al multiplicar por 2 queda LR. **Multiplicador de Lagrange.** Como $e_R=e+X(\hat\beta-\hat\beta_R)$ y $P_Xe=0$, $P_Xe_R=X(\hat\beta-\hat\beta_R)$, y entonces $e_R^\top P_Xe_R=(\hat\beta-\hat\beta_R)^\top X^\top X(\hat\beta-\hat\beta_R)=\text{SCR}_R-\text{SCR}_L$ por el corolario [Corolario 3.2](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#eco03-pitagoras). Dividido entre $\tilde\sigma^2=\text{SCR}_R/n$ da LM. $\blacksquare$

∎

Dos consecuencias. Primero, las tres son funciones de la misma razón $x=(\text{SCR}_R-\text{SCR}_L)/\text{SCR}_L\ge0$: $W=nx$, $\text{LR}=n\ln(1+x)$ y $\text{LM}=nx/(1+x)$. Segundo, la F es la misma cantidad a otra escala: $F=\dfrac{n-k}{J}\,x$, es decir $W=\dfrac{nJ}{n-k}F$. Y la LM tiene otra lectura: $\text{LM}=n\,R^2_u$, donde $R^2_u$ es el $R^2$ sin centrar de regresar $e_R$ sobre $X$. Esa forma, «regresión auxiliar de los residuos y $nR^2$», volverá en las pruebas de heterocedasticidad (*heteroskedasticity*) y autocorrelación (*autocorrelation*) de los [capítulos 5](https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html) y [6](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html).

**Teorema 3.6** (W ≥ LR ≥ LM). En el modelo lineal con errores normales, $W\ge\text{LR}\ge\text{LM}$, con igualdad solo si $\text{SCR}_R=\text{SCR}_L$.

**Demostración · [Teorema 3.6](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#eco03-orden).** Sea $x\ge0$ como arriba. Basta con ver que $\dfrac{x}{1+x}\le\ln(1+x)\le x$, porque multiplicando por $n$ salen $\text{LM}\le\text{LR}\le W$. Sea $g(x)=x-\ln(1+x)$: $g(0)=0$ y $g'(x)=1-\tfrac1{1+x}=\tfrac x{1+x}\ge0$, así que $g\ge0$ y $\ln(1+x)\le x$. Sea $h(x)=\ln(1+x)-\tfrac x{1+x}$: $h(0)=0$ y $h'(x)=\tfrac1{1+x}-\tfrac1{(1+x)^2}=\tfrac x{(1+x)^2}\ge0$, así que $h\ge0$ y $\tfrac x{1+x}\le\ln(1+x)$. Las dos funciones crecen estrictamente para $x>0$, de modo que las desigualdades son estrictas salvo en $x=0$. $\blacksquare$

∎

El orden tiene una consecuencia práctica: con el mismo valor crítico $\chi^2_J$, Wald rechaza más veces que la razón de verosimilitudes y esta más que el multiplicador de Lagrange. En muestras chicas pueden decidir distinto una misma restricción; por eso se prefiere la F exacta si los errores son normales. Con las tostadoras ($n=150$), $W=0{,}1980$, $\text{LR}=0{,}1979$ y $\text{LM}=0{,}1978$: son prácticamente iguales porque $x=0{,}0013$ es minúsculo y las tres curvas se pegan. Con la restricción falsa $\beta_L+\beta_K=1{,}1$ se separan: $W=30{,}29$, $\text{LR}=27{,}59$ y $\text{LM}=25{,}20$. Los tres están muy por encima del crítico $\chi^2_1$ del 5 % ($3{,}84$).

*Diagrama: **Las tres pruebas sobre la log-verosimilitud concentrada.** Con la restricción falsa $\beta_L+\beta_K=1{,}1$: Wald es la distancia horizontal entre el máximo (la estimación libre, $1{,}0075$) y la hipótesis, medida con la parábola que aproxima la curva en el máximo; la razón de verosimilitudes es el doble de la caída vertical; el multiplicador de Lagrange es la pendiente (la tangente) en el valor de la hipótesis. Salen $30{,}29$, $27{,}59$ y $25{,}20$: Wald es el mayor y el multiplicador, el menor.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#03-diagrama-5))

> **Laboratorio interactivo: Wald, razón de verosimilitudes y multiplicador de Lagrange sobre la misma restricción: mueve el tamaño de muestra y mira el orden entre los tres estadísticos**
>
> Con las primeras $n$ tostadoras (de 20 a 150) y el valor de la suma que eliges como hipótesis ($0{,}8$ a $1{,}2$) ves las tres barras, el valor crítico de la $\chi^2_1$ y, abajo, las tres funciones de $x$ de las que salen. Antes de revelar, apuesta cuál será el mayor. ¿Se separan con una muestra chica? ¿Y cuando la hipótesis está lejos de la verdad? ¿Cambia alguna vez el orden?
>
> Con x = (SCR_R − SCR_L)/SCR_L, los tres estadísticos son n veces una función de x. Abajo se ve por qué se ordenan: x/(1 + x) ≤ log(1 + x) ≤ x. Con n grande y una restricción cercana a la verdad, x es chico y las tres curvas casi se pegan; aleja la restricción (suma 0,9 o 1,1) o achica n y se separan.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#03-lab-3

## Sesgo por variable omitida (demostración)

El primer error de especificación es el más grave: dejar fuera una variable que sí importa. Sea el modelo verdadero $y=X_1\beta_1+X_2\beta_2+\varepsilon$ con $E(\varepsilon\mid X)=0$, y supongamos que se estima por error con $X_1$ solamente, $\tilde\beta_1=(X_1^\top X_1)^{-1}X_1^\top y$. Se llama **sesgo por variable omitida** (*omitted variable bias*) a lo que se desvía.

**Teorema 3.7** (sesgo por variable omitida)

$$
E(\tilde\beta_1\mid X)=\beta_1+(X_1^\top X_1)^{-1}X_1^\top X_2\,\beta_2=\beta_1+\Delta\beta_2,\tag{3.5}
$$

donde $\Delta=(X_1^\top X_1)^{-1}X_1^\top X_2$ reúne los coeficientes de regresar cada columna de $X_2$ sobre $X_1$. El sesgo es cero si $\Delta\beta_2=0$, lo que ocurre, por ejemplo, si la omitida no afecta a $y$ ($\beta_2=0$) o si no se mueve con las incluidas ($X_1^\top X_2=0$).

**Demostración · [Teorema 3.7](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#eco03-omitida).** Se sustituye $y=X_1\beta_1+X_2\beta_2+\varepsilon$: $\tilde\beta_1=(X_1^\top X_1)^{-1}X_1^\top(X_1\beta_1+X_2\beta_2+\varepsilon)=\beta_1+\Delta\beta_2+(X_1^\top X_1)^{-1}X_1^\top\varepsilon$. El último término tiene esperanza cero condicionada a $X$. $\blacksquare$

∎

La fórmula es una esperanza; en cada muestra vale una identidad **exacta** igual de útil. Si se estima el modelo largo y se obtienen $b_1,b_2$ con residuos $e$ (que cumplen $X_1^\top e=0$), al multiplicar $y=X_1b_1+X_2b_2+e$ por $(X_1^\top X_1)^{-1}X_1^\top$ resulta

$$
\tilde b_1=b_1+\hat\Delta\,b_2:
$$

el coeficiente del modelo corto es el del largo más el efecto de la omitida ($b_2$) por cuánto se mueve esta con las incluidas ($\hat\Delta$). No es una aproximación: es álgebra, y se verifica en el laboratorio. Con una sola omitida, el sesgo es $\beta_2\,\delta$: el producto del efecto de la omitida por la pendiente de la omitida sobre la incluida. Su signo es el de $\beta_2$ por el de $\delta$. Y no se arregla con más datos: $\tilde\beta_1$ converge a $\beta_1+\beta_2\delta$, no a $\beta_1$ (la inconsistencia llevará al [capítulo 7](https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html): omitir una variable relevante es una de las tres fuentes de endogeneidad, *endogeneity*: un regresor correlacionado con el error).

*Diagrama: **El grafo causal de la variable omitida.** En la curva de Engel de los 600 hogares, el ingreso afecta al gasto de dos maneras: directamente ($\beta_1=0{,}003017$) y a través de las personas del hogar, porque los hogares de mayor ingreso son algo más numerosos ($\delta=0{,}000303$ personas por peso) y cada persona agrega $\beta_2=2{,}5647$ pesos de gasto. El modelo sin personas atribuye los dos caminos al ingreso: $0{,}003017+2{,}5647\times0{,}000303=0{,}003795$.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#03-diagrama-6))

En los hogares, el modelo largo, `gasto ~ ingreso + personas`, da $0{,}003017$ por peso de ingreso, y el corto, sin personas, $0{,}003795$: un $26\,\%$ más. La diferencia $0{,}000778$ es exactamente $b_2\hat\delta=2{,}5647\times0{,}000303$. En la demanda trimestral, el efecto es peor: la elasticidad precio del modelo con ingreso es $-0{,}3928$, y al omitir el ingreso se vuelve $+0{,}2550$. Es la misma trampa de la regresión «absurda» del [capítulo 1](https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html), con otra cifra: allí, sin ingreso ni trimestres, la pendiente del precio era $+0{,}300$; aquí, sin el ingreso pero con los trimestres, es $+0{,}255$. El ingreso afecta al consumo ($b_2=0{,}6195$) y sube con el precio ($\hat\delta=1{,}0455$, en una regresión de $\ln y$ sobre $\ln p$ y los trimestres), de modo que el sesgo $0{,}6195\times1{,}0455=0{,}648$ lleva la elasticidad de $-0{,}393$ a $+0{,}255$: del signo correcto al incorrecto.

*Diagrama: **Tabla de signos del sesgo.** Si la omitida afecta positivamente a $y$ ($\beta_2>0$) y crece con la incluida ($\delta>0$), la pendiente se exagera. Los dos casos del café, abajo: omitir las personas exagera el efecto del ingreso en el hogar; omitir el ingreso cambia el signo de la elasticidad precio de la demanda.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#03-diagrama-7))

> **Laboratorio interactivo: Variable omitida: quita una variable correlacionada con otra y mira cómo se sesga el coeficiente que queda, con la fórmula del sesgo al lado**
>
> Mueves la correlación $\rho$ entre $x_1$ y $x_2$ y el efecto $\beta_2$ de $x_2$ sobre $y$ (el verdadero $\beta_1$ vale 1). Ves la recta del modelo corto contra la verdadera y el histograma de la pendiente en 300 muestras, con y sin la omitida, y la marca de $\beta_1+\beta_2\delta$. También puedes pasar a los hogares reales. ¿Qué pasa con $\rho=0$? ¿Y con $\beta_2=0$? ¿Se achica el sesgo con $n=2\,000$?
>
> El modelo verdadero es y = 1 + 1·x₁ + β₂·x₂ + error, con x₁ y x₂ de media 0, varianza 1 y correlación ρ. Quitar x₂ deja su efecto en el error, y como x₂ se mueve con x₁, la pendiente del modelo corto recoge los dos: converge a β₁ + β₂·δ con δ = ρ. Las 300 muestras del histograma usan el tamaño n elegido: el sesgo no se achica al crecer n.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#03-lab-1

## Variables irrelevantes: sin sesgo, con más varianza

El error contrario es incluir variables que no pertenecen. Suponga que el modelo verdadero es $y=X_1\beta_1+\varepsilon$ (es decir, $\beta_2=0$ de arriba) y se estima con $X=[X_1\;X_2]$.

**Proposición 3.8** (variables irrelevantes). El estimador de $\beta_1$ del modelo largo es insesgado, y su varianza es mayor o igual que la del corto: $\operatorname{Var}(\hat\beta_1)=\sigma^2(X_1^\top M_2X_1)^{-1}\succeq\sigma^2(X_1^\top X_1)^{-1}=\operatorname{Var}(\tilde\beta_1)$, con $M_2=I-P_{X_2}$, donde $A\succeq B$ significa que $A-B$ es semidefinida positiva.

**Demostración · [Proposición 3.8](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#eco03-irrelevante).** Como $y=X\beta+\varepsilon$ con $\beta=(\beta_1,0)$, el MCO del modelo largo es insesgado para $\beta$ completo, luego $E\hat\beta_1=\beta_1$ y $E\hat\beta_2=0$. Por Frisch-Waugh-Lovell ([cap. 2](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html)), $\hat\beta_1=(X_1^\top M_2X_1)^{-1}X_1^\top M_2y$ y su varianza es $\sigma^2(X_1^\top M_2X_1)^{-1}$. Además $X_1^\top X_1-X_1^\top M_2X_1=X_1^\top P_{X_2}X_1=(P_{X_2}X_1)^\top(P_{X_2}X_1)$, que es semidefinida positiva; luego $X_1^\top M_2X_1\preceq X_1^\top X_1$, y como la inversión invierte el orden entre matrices definidas positivas, $(X_1^\top X_1)^{-1}\preceq(X_1^\top M_2X_1)^{-1}$. $\blacksquare$

∎

Con una sola incluida, $\operatorname{Var}(\hat\beta_1)=\sigma^2/[S_{11}(1-R_{1\cdot2}^2)]$, donde $S_{11}$ es la suma de cuadrados de $x_1$ (centrada) y $R^2_{1\cdot2}$ es el $R^2$ de regresar $x_1$ sobre las demás: la varianza se multiplica por $1/(1-R^2_{1\cdot2})$ (el **factor de inflación de la varianza**, *variance inflation factor*). Si la irrelevante tiene correlación $0{,}6$ con $x_1$, el error estándar sube un $25\,\%$; con $0{,}9$, un $129\,\%$. Además $s^2=\text{SCR}/(n-k)$ sigue siendo insesgado para $\sigma^2$: lo único que se pierde es precisión y un grado de libertad por variable. En los hogares, agregar un número de hogar (un índice que no significa nada) mueve el error estándar del ingreso de $0{,}0001608$ a $0{,}0001610$, con $t=0{,}81$ para el coeficiente de ese índice; agregar una variable de ruido normal con semilla 2026 da $t=-0{,}61$ y baja el $R^2$ ajustado de $0{,}60808$ a $0{,}60767$.

*Diagrama: **Omitida frente a irrelevante, en 2 000 muestras.** El modelo verdadero es $y=1+x_1+2x_2+\varepsilon$, con $n=100$ y $x_2$ correlacionada $0{,}6$ con $x_1$, más una $x_3$ sin efecto también correlacionada $0{,}6$ con $x_1$. El modelo correcto estima $1{,}00$ con desviación $0{,}13$; el que omite $x_2$, $2{,}20$ con $0{,}19$ (sesgado: más preciso pero equivocado); el que agrega $x_3$, $1{,}00$ con $0{,}15$ (insesgado, un poco más disperso).* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#03-diagrama-8))

La asimetría resume la sección: omitir una relevante sesga y no se corrige con más datos; incluir una irrelevante solo ensancha. Eso inclina a «mejor que sobre a que falte», pero con límites: con $n$ pequeño cada variable de más cuesta un grado de libertad, y con regresores casi colineales el costo en varianza es enorme (la multicolinealidad, *multicollinearity*, está en [Modelos lineales](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html)). Tampoco es licencia para meter variables hasta que el $R^2$ suba: las variables se eligen con la teoría, no con el $R^2$.

## Forma funcional equivocada: la prueba RESET de Ramsey

El tercer error es la forma. Si la relación verdadera es una curva y se ajusta una recta, los residuos conservan la curvatura. La **prueba RESET** (*regression specification error test*, de Ramsey, 1969) la detecta con una idea sencilla. Los valores ajustados $\hat y=X\hat\beta$ son una combinación lineal de las columnas de $X$, de modo que $\hat y^2$ y $\hat y^3$ no están en su espacio, pero sí aparecerían si la media verdadera fuera una función suave de $X\beta$: su desarrollo de Taylor, $g(X\beta)\approx g_0+g_1X\beta+g_2(X\beta)^2+g_3(X\beta)^3$, incluye esas potencias. Entonces se agregan al modelo y se contrasta, con la F de este capítulo, que sus coeficientes valen cero:

$$
y=X\beta+\gamma_2\hat y^2+\gamma_3\hat y^3+u,\qquad H_0:\gamma_2=\gamma_3=0\quad(J=2).
$$

Es, otra vez, una prueba de restricciones: libre es el modelo con las potencias, restringido el original. Con ninguna curvatura omitida, la F sigue (aproximadamente) una $F_{2,\,n-k-2}$. Si rechaza, la forma está mal; **no** dice cuál es la correcta. Para elegirla se prueban transformaciones (logaritmos, cuadrados, interacciones) o se recurre a pruebas de modelos no anidados como la de Davidson y MacKinnon.

Con los datos del café:

- Hogares, curva de Engel lineal (la forma verdadera de los datos): $F=1{,}92$, $p=0{,}147$. No rechaza.
- Demanda trimestral en niveles: $F=1{,}13$ ($p=0{,}328$). En logaritmos: $F=0{,}85$ ($p=0{,}431$). Ninguna de las dos formas se rechaza, y es una advertencia: RESET no distingue entre dos formas razonables; el log-log del [capítulo 2](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html) se elige por su lectura como elasticidad.
- Hogares en logaritmos, $\ln\text{gasto}\sim\ln\text{ingreso}+\text{personas}$: $F=6{,}99$, $p=0{,}001$. Rechaza: la curva de Engel de estos datos es lineal, y forzar logaritmos deja curvatura en los residuos.

*Diagrama: **RESET, visto en los residuos.** Los residuos contra los valores ajustados de los 600 hogares, con la media por tramos. En la forma lineal (izquierda) la línea es casi plana; en la de logaritmos (derecha) dibuja un arco. RESET cuantifica ese arco con $F=6{,}99$.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#03-diagrama-9))

> **Laboratorio interactivo: RESET: ajusta una recta a datos curvos y mira las potencias de los valores ajustados delatar la forma funcional**
>
> Datos simulados con $y=2+x+c\,x^2+\text{error}$ y semilla 2026, o los hogares reales (lineal o en logaritmos). Mueves la curvatura $c$ y el tamaño $n$ y ves la recta, la curva que resulta de agregar $\hat y^2$ y $\hat y^3$, los residuos con su media por tramos y la F de RESET. ¿Desde qué curvatura la rechaza con $n=150$? ¿Y con $n=60$? ¿Qué porcentaje de falsos positivos esperas con $c=0$?
>
> RESET de Ramsey: se vuelve a regresar y sobre las X de siempre más las potencias 2 y 3 de los valores ajustados, ŷ² y ŷ³, y se contrasta con una F de J = 2 restricciones que sus coeficientes valen cero. Con c = 0 la forma lineal es la correcta y la prueba rechaza el 5 % de las veces, por azar. Con los hogares, la forma lineal (la verdadera) pasa y la de logaritmos (la equivocada) es rechazada.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#03-lab-5

## Cambio estructural: la prueba de Chow

El último error es suponer que los coeficientes valen siempre lo mismo. La demanda de café de 1995 puede no ser la de 2024: nuevos hábitos, un programa público, otra moneda. Un **cambio estructural** (*structural break*) es un cambio de coeficientes en una fecha. La **prueba de Chow** (*Chow test*, 1960) contrasta que los coeficientes de dos períodos son iguales, con una fecha elegida de antemano.

**Proposición 3.9** (la prueba de Chow como F de restricciones). Sean $n_1$ y $n_2$ las observaciones antes y desde la fecha de corte, con $n=n_1+n_2$, y $\text{SCR}_1$, $\text{SCR}_2$ y $\text{SCR}_P$ las sumas de cuadrados de las dos submuestras y de la muestra conjunta («pooled»). Para $H_0:\beta^{(1)}=\beta^{(2)}$ (los $k$ coeficientes iguales),

$$
F=\frac{(\text{SCR}_P-\text{SCR}_1-\text{SCR}_2)/k}{(\text{SCR}_1+\text{SCR}_2)/(n-2k)}\sim F_{k,\,n-2k}\tag{3.6}
$$

bajo $H_0$ y con errores normales de la misma varianza en los dos períodos.

**Demostración · [Proposición 3.9](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#eco03-chow).** El modelo con coeficientes distintos se escribe apilado: $\begin{pmatrix}y_1\\y_2\end{pmatrix}=\begin{pmatrix}X_1&0\\0&X_2\end{pmatrix}\begin{pmatrix}\beta^{(1)}\\\beta^{(2)}\end{pmatrix}+\varepsilon$, con $2k$ parámetros. Su matriz $X^\top X$ es diagonal por bloques, de modo que el MCO del modelo apilado es el MCO de cada submuestra por separado y su suma de cuadrados es $\text{SCR}_L=\text{SCR}_1+\text{SCR}_2$. La hipótesis $\beta^{(1)}=\beta^{(2)}$ es $R\beta=0$ con $R=(I_k\;\,-I_k)$, de $J=k$ filas y rango $k$, y el modelo que la impone es la regresión conjunta, de suma $\text{SCR}_R=\text{SCR}_P$. Se aplica el teorema [Teorema 3.3](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#eco03-f) con $J=k$ y $n-2k$ grados de libertad del modelo libre. $\blacksquare$

∎

La prueba requiere que la varianza del error sea la misma en los dos períodos y que se conozca la fecha. Si solo cambia el intercepto o un coeficiente, se contrasta esa parte con ficticias y una $t$ o una $F$ con $J$ menor. Si la fecha se busca mirando los datos, el estadístico mayor sobre todas las fechas ya no es una $F$ ordinaria: se usan los valores críticos de Andrews (el supremo de las F, *sup-F*) y de Quandt.

Se contrasta la demanda estática del capítulo 2 ($\ln q\sim\ln p+\ln y$ y ficticias trimestrales, $k=6$, $n=120$, F crítica del 5 %: $2{,}18$):

| fecha de corte | $n_1$ y $n_2$ | $F$ | valor $p$ |
|---|---|---|---|
| 2005T1 | 40 y 80 | $1{,}26$ | $0{,}281$ |
| 2010T1 | 60 y 60 | $1{,}82$ | $0{,}103$ |
| 2015T1 | 80 y 40 | $3{,}23$ | $0{,}006$ |

En 2015T1 rechaza. Pero el modelo con que se simularon los datos **no tiene ningún quiebre**: el coeficiente de la demanda de largo plazo es constante. Lo que infla la F es el residuo autocorrelacionado de la regresión estática (**Durbin-Watson**, *Durbin-Watson statistic*, que vale cerca de 2 si los errores no se arrastran y menos si se arrastran: $1{,}019$ aquí), que la prueba de Chow, que supone errores independientes, toma por inestabilidad. Barriendo las fechas, el máximo es $F=6{,}27$ en 2012T4. Es una advertencia general: cuando una prueba de especificación rechaza, la causa puede ser otra falla. El [capítulo 6](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html) vuelve sobre esos residuos, y el [capítulo 8](https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html) los explica con una dinámica omitida.

*Diagrama: **El estadístico de Chow según la fecha del corte.** La curva supera el valor crítico del 5 % ($2{,}18$) en gran parte del rango, con un máximo de $6{,}27$ en 2012T4. Los tres cortes de la tabla están marcados. El modelo verdadero no tiene quiebre: la F alta es un síntoma del residuo autocorrelacionado.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#03-diagrama-10))

> **Laboratorio interactivo: Prueba de Chow: arrastra la fecha del quiebre y mira el estadístico F subir cuando coincide con el cambio verdadero**
>
> Con datos simulados cuyo coeficiente cambia en una fecha oculta (o con la demanda de café real) arrastras la fecha del corte en la gráfica de la F y ves los dos ajustes separados contra el ajuste conjunto. Dosificas el tamaño del quiebre y la autocorrelación del error. Revela la fecha verdadera. ¿Dónde está el máximo? ¿Qué pasa con tamaño 0 y $\rho=0{,}8$?
>
> En los datos simulados, después del quiebre cambian el intercepto y la pendiente (tamaño 0 = no hay quiebre). La F de Chow se calcula para cada fecha; arrastra la línea naranja del gráfico de abajo (o usa el deslizador). Sube el ρ del error con tamaño 0 y mira cuántas fechas «detectan» un quiebre que no existe: el residuo autocorrelacionado infla la prueba (cap. 6). Los datos reales usan lq ~ lp + ly + trimestres.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#03-lab-4

> **En la práctica.** **Dónde viven estas pruebas.** Las pruebas de restricciones y de especificación son rutina en todo paquete: `statsmodels` ofrece `f_test` y `wald_test` en los resultados de `OLS` y `linear_reset` y `breaks_cusumolsresid` en `statsmodels.stats.diagnostic`; en R, `car::linearHypothesis`, `lmtest::resettest` y `strucchange::sctest` (Chow) hacen lo mismo, y Stata, EViews y gretl las traen en un menú. Los bancos centrales contrastan restricciones de homogeneidad y simetría en sistemas de demanda y de política monetaria; las empresas de consumo masivo, la estabilidad de las elasticidades de precio antes y después de una promoción o de una crisis; y en la evaluación de programas públicos, el cambio estructural en la fecha en que arranca el programa es la pregunta misma.

## Ejercicios

**Ejercicio 3.1** ★☆☆. Con la Cobb-Douglas de las 150 tostadoras ($\text{SCR}_L=3{,}2883$), la restricción falsa $\beta_L+\beta_K=1{,}1$ da $\text{SCR}_R=3{,}9523$. Calcula la $F$, decide al 5 % (crítico $3{,}905$) y dime qué dice el signo de $\hat\beta_L+\hat\beta_K-1{,}1$.

**Pista.** $F=\dfrac{(\text{SCR}_R-\text{SCR}_L)/J}{\text{SCR}_L/(n-k)}$ con $J=1$ y $n-k=147$.

**Solución.** $F=0{,}6640/(3{,}2883/147)=0{,}6640/0{,}022369=29{,}68$, mucho mayor que $3{,}905$: se rechaza. La suma estimada ($1{,}0075$) es menor que $1{,}1$ por $0{,}0925$, unos $5{,}4$ errores estándar ($0{,}0925/0{,}0170$), y $5{,}45^2=29{,}7$: es la $t^2$.

**Ejercicio 3.2** ★☆☆. Con las mismas sumas de cuadrados de la restricción $1{,}1$, calcula $W$, $\text{LR}$ y $\text{LM}$ y verifica el orden.

**Pista.** $x=(\text{SCR}_R-\text{SCR}_L)/\text{SCR}_L$; luego $nx$, $n\ln(1+x)$ y $nx/(1+x)$.

**Solución.** $x=0{,}20194$. $W=150\cdot0{,}20194=30{,}29$; $\text{LR}=150\ln(1{,}20194)=27{,}59$; $\text{LM}=150\cdot0{,}20194/1{,}20194=25{,}20$. Se cumple $30{,}29>27{,}59>25{,}20$, y los tres superan el crítico $3{,}84$.

**Ejercicio 3.3** ★★☆. Demuestra que con $J=1$ la $F$ de restricciones es el cuadrado de la $t$ de la combinación $R\hat\beta$, y que el resultado es el mismo contraste.

**Pista.** Con $J=1$, $R$ es un vector fila y $Q=R(X^\top X)^{-1}R^\top$ es un escalar. La $t$ es $(R\hat\beta-r)/\sqrt{s^2Q}$.

**Solución.** Con $J=1$, $Q$ es un número positivo y $F=(R\hat\beta-r)\,Q^{-1}(R\hat\beta-r)/s^2=(R\hat\beta-r)^2/(s^2Q)=t^2$. Como además $F_{1,m}=t_m^2$ (el cuadrado de una $t$ con $m$ grados de libertad es una $F_{1,m}$), rechazar con $F>F_{1,m;\,0{,}05}$ es lo mismo que rechazar con $|t|>t_{m;\,0{,}025}$.

**Ejercicio 3.4** ★★☆. Usando la identidad $\tilde b_1=b_1+\hat\delta\,b_2$, calcula la elasticidad precio de la demanda sin el ingreso a partir de $b_p=-0{,}3928$, $b_y=0{,}6195$ y $\hat\delta=1{,}0455$ (la pendiente de regresar $\ln y$ sobre $\ln p$ y los trimestres). ¿Cambia el signo? ¿Qué signo esperabas?

**Pista.** La omitida es $\ln y$; la incluida, $\ln p$.

**Solución.** $\tilde b_p=-0{,}3928+0{,}6195\times1{,}0455=-0{,}3928+0{,}6477=+0{,}2549$, que coincide con la regresión sin ingreso ($0{,}2550$). Esperabas un sesgo positivo ($b_y>0$ y $\hat\delta>0$) y la magnitud supera la elasticidad verdadera, así que cambia de signo: parece que la demanda sube con el precio.

**Ejercicio 3.5** ★★☆. Demuestra que, con una sola variable relevante $x_1$ y una irrelevante $x_3$, $\operatorname{Var}(\hat\beta_1)/\operatorname{Var}(\tilde\beta_1)=1/(1-r^2)$, donde $r$ es la correlación de $x_1$ con $x_3$ (las dos con constante). ¿En cuánto crece el error estándar con $r=0{,}6$ y con $r=0{,}9$?

**Pista.** Con constante, $X_1^\top M_2X_1$ es la suma de cuadrados centrada de $x_1$ por $(1-r^2)$.

**Solución.** Con constante y $x_3$ como la única otra columna, $x_1^\top M_2x_1$ es la suma de cuadrados de los residuos de regresar $x_1$ sobre $x_3$ y la constante: $S_{11}(1-r^2)$. Entonces $\operatorname{Var}(\hat\beta_1)=\sigma^2/[S_{11}(1-r^2)]$ y $\operatorname{Var}(\tilde\beta_1)=\sigma^2/S_{11}$; el cociente es $1/(1-r^2)$. Los errores estándar crecen por $1/\sqrt{1-r^2}$: $1{,}25$ con $r=0{,}6$ y $2{,}29$ con $r=0{,}9$.

**Ejercicio 3.6** ★★☆. Un modelo con $k=3$ coeficientes se estima en dos períodos de $n_1=50$ y $n_2=40$ observaciones, con $\text{SCR}_1=0{,}30$, $\text{SCR}_2=0{,}25$ y $\text{SCR}_P=0{,}70$. Calcula la F de Chow y decide al 5 % (crítico de la $F_{3,84}$: $2{,}71$).

**Pista.** Los grados de libertad del denominador son $n-2k=90-6=84$.

**Solución.** $F=\dfrac{(0{,}70-0{,}55)/3}{0{,}55/84}=\dfrac{0{,}05}{0{,}006548}=7{,}64$, con $p=0{,}0001$: se rechaza la estabilidad de los coeficientes.

**Ejercicio 3.7** ★★★. Demuestra que $\text{LM}=n\,R_u^2$, donde $R^2_u$ es el $R^2$ sin centrar de regresar $e_R$ sobre $X$, y expresa LM en función de la $F$ y de $n$, $k$ y $J$.

**Pista.** $R_u^2=e_R^\top P_Xe_R/e_R^\top e_R$ y $e_R^\top P_Xe_R=\text{SCR}_R-\text{SCR}_L$. Luego despeja $x$ de la F.

**Solución.** La regresión de $e_R$ sobre $X$ tiene valores ajustados $P_Xe_R$, así que $R_u^2=e_R^\top P_Xe_R/e_R^\top e_R=(\text{SCR}_R-\text{SCR}_L)/\text{SCR}_R$, y $nR_u^2=\text{LM}$. En función de la $F$: $x=JF/(n-k)$ y $\text{LM}=nx/(1+x)=\dfrac{nJF}{n-k+JF}$. Con las tostadoras, $F=0{,}194$, $J=1$ y $n-k=147$ da $150\cdot0{,}194/147{,}194=0{,}1977$ (con la $F$ sin redondear, $0{,}1978$).

**Ejercicio 3.8** ★★★. Con `eco.py`, usa las tostadoras para contrastar $H_0:\beta_L=0{,}6$ con la F, W, LR y LM, en Python y con las sumas de cuadrados. Luego contrasta con RESET (potencias 2 y 3) la regresión lineal de la producción en niveles contra trabajo y capital, y comenta.

**Pista**

`statsmodels` da `f_test("lL = 0.6")`; el modelo restringido es `lQ - 0.6*lL ~ lK`. Para RESET, `linear_reset(modelo, power=3, use_f=True)`.

**Solución.** Con la hipótesis $\beta_L=0{,}6$ sale $F=0{,}0613$ ($p=0{,}805$), con $W=0{,}0626$, $\text{LR}=0{,}0625$ y $\text{LM}=0{,}0625$ (casi iguales, porque $x=0{,}0004$ es chico). En niveles, `produccion ~ trabajo + capital`, RESET rechaza con claridad ($F=13{,}03$, $p=6{,}2\cdot10^{-6}$): la función de producción es potencial y una forma lineal deja curvatura; en logaritmos no ($F=0{,}50$, $p=0{,}605$).

## Con la IA

### Prompt para la IA: Revisa mi especificación y mis pruebas

```
Te paso un modelo econométrico (variables, signos esperados y qué dice la teoría sobre los coeficientes), su estimación con errores estándar, $n$, $R^2$, la F de significancia global, las F de las restricciones que contrasté con sus sumas de cuadrados, el RESET y una prueba de Chow en una fecha. Dime, en orden: qué restricciones de la teoría faltó contrastar; qué variable omitida podría explicar el signo de un coeficiente, con la dirección del sesgo según el signo de $\beta_2$ y de $\delta$; si agregar una variable cuesta más de lo que sirve; qué dice RESET sobre la forma funcional; y si el rechazo de la prueba de Chow podría deberse a autocorrelación del error y no a un quiebre real. Si falta un dato para concluir, dime cuál.
```

## La idea clave

Una restricción $R\beta=r$ se impone con multiplicadores de Lagrange y $\hat\beta_R=\hat\beta-(X^\top X)^{-1}R^\top Q^{-1}(R\hat\beta-r)$; cuesta $\text{SCR}_R-\text{SCR}_L=(R\hat\beta-r)^\top Q^{-1}(R\hat\beta-r)\ge0$, y la $F$ compara ese costo con la escala del error ($0{,}194$ con las tostadoras: los rendimientos constantes se mantienen). Wald, razón de verosimilitudes y multiplicador de Lagrange son $nx$, $n\ln(1+x)$ y $nx/(1+x)$ con $x=(\text{SCR}_R-\text{SCR}_L)/\text{SCR}_L$, y por eso $W\ge\text{LR}\ge\text{LM}$. Omitir una variable relevante sesga por $\beta_2\delta$ y no se arregla con más datos (de $0{,}003017$ a $0{,}003795$; de $-0{,}393$ a $+0{,}255$); agregar una irrelevante conserva el insesgamiento y paga con varianza. RESET busca curvatura con $\hat y^2$ y $\hat y^3$, y Chow, que es una F con $J=k$, un quiebre en una fecha fija; en ambos, un rechazo puede ser otra falla, como el residuo autocorrelacionado que infla la F de 2015T1 a $3{,}23$.

*Omitir una variable relevante sesga; agregar una irrelevante solo cuesta precisión.*

## Pruébate

### Pruébate

- **¿Qué suma de cuadrados es mayor, la del modelo restringido o la del libre?**
  Respuesta: La restringida, siempre: $\text{SCR}_R-\text{SCR}_L=(R\hat\beta-r)^\top Q^{-1}(R\hat\beta-r)\ge0$.
- **¿Cuándo es la $F$ el cuadrado de una $t$?**
  Respuesta: Cuando hay una sola restricción, $J=1$: $F=t^2$ con la $t$ de la combinación $R\hat\beta$.
- **¿Por qué $W\ge\text{LR}\ge\text{LM}$ en el modelo lineal?**
  Respuesta: Son $nx$, $n\ln(1+x)$ y $nx/(1+x)$, y $x/(1+x)\le\ln(1+x)\le x$ para $x\ge0$.
- **¿De qué depende el sesgo por omitir una variable?**
  Respuesta: Del efecto de la omitida ($\beta_2$) por cuánto se mueve con la incluida ($\delta$): su signo es el producto de los dos signos; si alguno vale cero, no hay sesgo.
- **¿Qué cuesta incluir una variable irrelevante?**
  Respuesta: El estimador sigue insesgado, pero su varianza sube por el factor $1/(1-R^2_{1\cdot2})$, y se pierde un grado de libertad.
- **¿Qué contrasta RESET y qué no dice?**
  Respuesta: Que las potencias de los valores ajustados no agregan nada ($J=2$); si rechaza, la forma funcional está mal, pero no dice cuál es la correcta.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es la prueba CUSUM (*cumulative sum*, suma acumulada) de estabilidad de coeficientes y qué ventaja tiene sobre la de Chow cuando no se conoce la fecha del quiebre?
   Pista: busca «CUSUM test recursive residuals Brown Durbin Evans».
2. ¿Cómo se calculan los valores críticos de la prueba del supremo de la F (Quandt-Andrews) cuando la fecha del quiebre es desconocida?
   Pista: busca «Andrews 1993 supF test critical values structural change unknown date».
3. ¿Qué es la prueba J de Davidson y MacKinnon y cuándo reemplaza a RESET para elegir entre dos formas funcionales?
   Pista: busca «Davidson MacKinnon J test non-nested models».
4. ¿Cómo se calcula la prueba de Wald cuando la restricción no es lineal, con el método delta?
   Pista: busca «Wald test nonlinear restrictions delta method».
5. ¿Qué dice el criterio de información de Akaike (AIC, *Akaike information criterion*) sobre si una variable «sobra», frente a una prueba t?
   Pista: busca «AIC model selection nested models likelihood ratio».

## Para saber más

### Para saber más

- [Econometrics with R](https://www.econometrics-with-r.org/) · libro de libre acceso con los modelos y las pruebas de este capítulo en R, en inglés
- [Ramsey RESET test](https://en.wikipedia.org/wiki/Ramsey_RESET_test) · la prueba y su historia, en inglés
- [Chow test](https://en.wikipedia.org/wiki/Chow_test) · la prueba de cambio estructural y sus variantes, en inglés
- [Omitted-variable bias](https://en.wikipedia.org/wiki/Omitted-variable_bias) · la fórmula del sesgo y sus ejemplos, en inglés
- [Wald, razón de verosimilitudes y multiplicador de Lagrange en Wikipedia](https://en.wikipedia.org/wiki/Likelihood-ratio_test) · las tres pruebas clásicas, en inglés
- [f_test en statsmodels](https://www.statsmodels.org/stable/generated/statsmodels.regression.linear_model.RegressionResults.f_test.html) · la F de restricciones en Python
- [linear_reset en statsmodels](https://www.statsmodels.org/stable/generated/statsmodels.stats.diagnostic.linear_reset.html) · RESET en Python, la función de la práctica del curso
- [linearHypothesis en car](https://www.rdocumentation.org/packages/car/topics/linearHypothesis) · la función de R de la práctica, con ejemplos

---

# Matrices de covarianzas no escalares y mínimos cuadrados generalizados

*Con 600 hogares de la encuesta de café, MCO estima que cada peso de ingreso agrega 0,003017 pesos de gasto, y el programa reporta un error estándar de 0,000161. Pero la varianza del error crece con el ingreso, y el error estándar honesto de ese mismo estimador es 0,000295: casi el doble. Este capítulo pone nombre a esa situación, Var(ε) = σ²Ω con Ω distinta de la identidad. Demuestra que MCO sigue insesgado pero deja de ser eficiente y que su varianza ya no es la de los programas, deduce el estimador de Aitken (MCG) y demuestra que es el mejor lineal insesgado transformando los datos con una matriz P hasta que el error sea esférico, y enseña la versión factible, que estima Ω con los residuos. En los hogares, MCG con Ω = diag(ingreso²) da 0,003086 con error estándar 0,000209; en un mundo simulado, MCO tiene casi el doble de dispersión que MCG, y el intervalo «del 95 %» del primero cubre el valor verdadero solo el 67 % de las veces. El peligro real de ignorar Ω no es el sesgo, es la inferencia equivocada.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-econometria/04-minimos-cuadrados-generalizados.html.

El material de Matemática está en proceso de curado: puede tener errores.

Hasta aquí el error del modelo $y=X\beta+\varepsilon$ cumplía $\operatorname{Var}(\varepsilon\mid X)=\sigma^2 I$: la misma varianza para todos y errores no correlacionados entre sí. Es una suposición cómoda y casi nunca exacta. Los hogares con más ingreso tienen gastos más dispersos; la demanda de este trimestre arrastra el error del trimestre pasado; los hogares de un mismo barrio comparten un choque. Este capítulo reemplaza esa suposición por $\operatorname{Var}(\varepsilon\mid X)=\sigma^2\Omega$, con $\Omega$ una matriz simétrica definida positiva de $n\times n$ conocida, o conocida salvo unos pocos parámetros. Los dos casos concretos (varianza cambiante y errores que se arrastran) se estudian a fondo en los [capítulos 5](https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html) y [6](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html); aquí se construye la teoría común. El curso [Modelos lineales](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html) llega al mismo teorema por otro camino; esta versión lo usa con datos de econometría. Se usan las siglas MCO (mínimos cuadrados ordinarios, *ordinary least squares*, OLS) y MCG (mínimos cuadrados generalizados, *generalized least squares*, GLS).

> **Imagínalo así.** Una encuesta mezcla respuestas de personas muy seguras y de personas dudosas. Si se promedian todas por igual, cuenta tanto la opinión de quien adivinó como la de quien sabe. Lo sensato es dar más peso a quienes responden con menos ruido. Eso es MCG: un promedio ponderado en que cada observación pesa según su precisión, y si además hay respuestas que se copian entre sí, se descuenta lo repetido. MCO, que las trata igual, no se equivoca de dirección, pero desperdicia información.

*Diagrama: **Qué hacer con Ω.** Si se conoce por completo, MCG; si se conoce la forma pero no los parámetros, MCG factibles (se estiman con los residuos de MCO); si no se conoce ninguna forma, MCO con errores estándar robustos de tipo sándwich. En los tres caminos MCO sigue siendo insesgado; lo que se decide es la eficiencia y si el error estándar es honesto. Abajo, lo que da cada camino con los hogares.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/04-minimos-cuadrados-generalizados.html#04-diagrama-1))

## Qué falla en MCO cuando Var(ε) = σ²Ω: sigue insesgado pero deja de ser eficiente

*Diagrama: **Tres formas de Ω** con 8 observaciones. **Heterocedasticidad** (*heteroskedasticity*, la varianza del error cambia de una observación a otra): solo la diagonal, con la varianza relativa de cada hogar (la de más ingreso vale 132 veces la de menos). **Autocorrelación** (*autocorrelation*, errores que se arrastran) **AR(1)** (*first-order autoregressive*, autorregresivo de primer orden: cada error es una fracción $\rho$ del anterior más un choque nuevo) con $\rho=0{,}8$: la covarianza decae como $\rho^{|i-j|}$. Grupos: bloques con covarianza dentro del grupo y cero fuera. MCO supone que la matriz es la identidad.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/04-minimos-cuadrados-generalizados.html#04-diagrama-2))

Se supone $E(\varepsilon\mid X)=0$ (exogeneidad estricta) y $\operatorname{Var}(\varepsilon\mid X)=\sigma^2\Omega$, con $\Omega$ simétrica y definida positiva. Es el mismo modelo con otra covarianza. Lo primero que hay que saber es qué se conserva de MCO.

**Teorema 4.1** (MCO con errores no esféricos). Con $E(\varepsilon\mid X)=0$ y $\operatorname{Var}(\varepsilon\mid X)=\sigma^2\Omega$, el estimador $\hat\beta=(X^\top X)^{-1}X^\top y$ es **insesgado** y su varianza es

$$
\operatorname{Var}(\hat\beta\mid X)=\sigma^2\,(X^\top X)^{-1}X^\top\Omega X\,(X^\top X)^{-1}.\tag{4.1}
$$

**Demostración · [Teorema 4.1](https://aaramirez.github.io/mate-econometria/04-minimos-cuadrados-generalizados.html#eco04-mco).** Se sustituye $y=X\beta+\varepsilon$ y queda $\hat\beta=\beta+(X^\top X)^{-1}X^\top\varepsilon$. Tomando esperanza condicional, el segundo término vale cero, así que $E(\hat\beta\mid X)=\beta$ (la hipótesis sobre Ω no se usa). Para la varianza, con $A=(X^\top X)^{-1}X^\top$ se tiene $\hat\beta-\beta=A\varepsilon$, y $\operatorname{Var}(A\varepsilon\mid X)=A\,\sigma^2\Omega\,A^\top=\sigma^2(X^\top X)^{-1}X^\top\Omega X(X^\top X)^{-1}$, porque $A^\top=X(X^\top X)^{-1}$ por la simetría de $X^\top X$. $\blacksquare$

∎

Esa expresión se llama **sándwich** (*sandwich*): dos veces el «pan» $(X^\top X)^{-1}$ alrededor del «relleno» $X^\top\Omega X$. Si $\Omega=I$ el relleno es $X^\top X$ y todo se simplifica a la fórmula de siempre, $\sigma^2(X^\top X)^{-1}$. Con $\Omega\ne I$ las dos fórmulas son distintas, y los programas, que por defecto usan la segunda, se equivocan. Dos consecuencias, una buena y una mala:

- **Buena.** $\hat\beta$ sigue siendo insesgado y, bajo condiciones leves, consistente. La heterocedasticidad o la autocorrelación no sesgan los coeficientes por sí solas.
- **Mala.** $\hat\beta$ deja de ser el mejor estimador lineal insesgado: existe otro con menor varianza (el de la sección siguiente), y el error estándar que reporta cualquier programa, $s\sqrt{[(X^\top X)^{-1}]_{jj}}$, estima mal la dispersión real.

*Diagrama: **El sándwich.** La varianza de MCO es el relleno $X^\top\Omega X$ entre dos panes $(X^\top X)^{-1}$. Con $\Omega=I$ se reduce a $\sigma^2(X^\top X)^{-1}$. En los hogares, el **error estándar** (*standard error*, e.e.) ingenuo del ingreso es $0{,}000161$ y el del sándwich estimado (HC3, *heteroskedasticity-consistent* de tipo 3) es $0{,}000295$: el ingenuo vale el $54\,\%$ del robusto.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/04-minimos-cuadrados-generalizados.html#04-diagrama-3))

Con los 600 hogares de la encuesta de café, el modelo `gasto ~ ingreso + personas` da, por MCO, $0{,}003017$ pesos de gasto por cada peso de ingreso (error estándar ingenuo $0{,}000161$) y $2{,}565$ pesos por persona. Pero los residuos dibujan un abanico: la desviación del tercio de más ingreso es $2{,}4$ veces la del de menos ingreso. La matriz $\Omega$ no es la identidad, y el error estándar que el programa imprime no lo sabe.

> **Laboratorio interactivo: Simula errores con covarianza Ω que tú eliges y compara la dispersión de los estimadores MCO y MCG en mil muestras**
>
> Eliges la forma de Ω (varianza que crece con x, errores AR(1) o grupos de cinco) y su intensidad. En cada una de mil muestras con semilla calculas la pendiente de MCO y la de MCG (con la Ω verdadera, transformando con $P$) y los dibujas en dos histogramas, con un mapa de calor de la matriz. ¿Qué pasa con $\gamma=0$ o $\rho=0$? ¿Están centrados los dos en el valor verdadero? ¿Cuántas veces es más ancho el de MCO?
>
> El modelo es y = 1 + 1·x + ε con n = 100 y x fijo; el error tiene varianza σ²Ω con la forma que eliges (σ² = 1). Cada una de las 1 000 muestras genera nuevos errores con semilla; MCO usa los datos tal cual y MCG los transforma con la matriz P de la sección 3 (P′P = Ω⁻¹). Los dos son insesgados: lo que cambia es el ancho de la campana. A la derecha, el mapa de calor de Ω (las primeras 20 filas): más oscuro, más varianza o más covarianza.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/04-minimos-cuadrados-generalizados.html#04-lab-1

## El estimador de mínimos cuadrados generalizados y el teorema de Aitken (demostración)

La idea es transformar el modelo hasta que el error sea esférico y aplicar ahí lo que ya se sabe. Como $\Omega$ es simétrica y definida positiva, existe una matriz $P$ de $n\times n$ invertible con $P^\top P=\Omega^{-1}$. Una es $P=\Lambda^{-1/2}U^\top$, con $\Omega=U\Lambda U^\top$ su descomposición espectral; otra es el factor de **Cholesky** (*Cholesky factor*: la descomposición de una matriz simétrica definida positiva como $LL^\top$, con $L$ triangular) de $\Omega^{-1}$. Se multiplica el modelo por $P$:

$$
Py=P\,X\beta+P\varepsilon,\qquad y^*=X^*\beta+\varepsilon^*,\qquad \operatorname{Var}(\varepsilon^*\mid X)=P\,\sigma^2\Omega\,P^\top=\sigma^2 I.
$$

La última igualdad sale de $P\Omega P^\top=P(P^\top P)^{-1}P^\top=PP^{-1}(P^\top)^{-1}P^\top=I$. El modelo transformado cumple todas las hipótesis de Gauss-Markov, y MCO sobre él es el estimador de Aitken.

**Definición 4.2** (estimador de mínimos cuadrados generalizados (de Aitken)). Si $\Omega$ es conocida, el **estimador de mínimos cuadrados generalizados** es el de MCO aplicado a $(y^*,X^*)=(Py,P\,X)$:

$$
\tilde\beta=(X^{*\top}X^*)^{-1}X^{*\top}y^*=(X^\top\Omega^{-1}X)^{-1}X^\top\Omega^{-1}y.\tag{4.2}
$$

Es lo mismo que minimizar $(y-X\beta)^\top\Omega^{-1}(y-X\beta)$: una suma de cuadrados con la «distancia» de Mahalanobis de Ω.

Que la fórmula final no dependa de la elección de $P$ se ve porque $X^{*\top}X^*=X^\top P^\top P\,X=X^\top\Omega^{-1}X$ y $X^{*\top}y^*=X^\top\Omega^{-1}y$. Con $\Omega=I$ es MCO.

**Teorema 4.3** (Aitken). Con $E(\varepsilon\mid X)=0$ y $\operatorname{Var}(\varepsilon\mid X)=\sigma^2\Omega$, con $\Omega$ conocida y definida positiva, el estimador $\tilde\beta$ de [(4.2)](https://aaramirez.github.io/mate-econometria/04-minimos-cuadrados-generalizados.html#eq:eco04-mcg) es insesgado, tiene varianza $\sigma^2(X^\top\Omega^{-1}X)^{-1}$ y es el **mejor estimador lineal insesgado** (*best linear unbiased estimator*, BLUE): para cualquier otro estimador lineal insesgado $\check\beta$, la matriz $\operatorname{Var}(\check\beta\mid X)-\operatorname{Var}(\tilde\beta\mid X)$ es semidefinida positiva. En particular, la varianza de MCO supera o iguala la de MCG en cada coeficiente.

**Demostración · [Teorema 4.3](https://aaramirez.github.io/mate-econometria/04-minimos-cuadrados-generalizados.html#eco04-aitken).** Sea $\check\beta=Cy$ lineal en $y$ e insesgado, es decir $CX=I$. Como $y=P^{-1}y^*$, también es lineal en $y^*$: $\check\beta=CP^{-1}y^*$, y la condición $CX=I$ se escribe $(CP^{-1})X^*=I$. Es decir, $\check\beta$ es un estimador lineal insesgado del modelo transformado. A la inversa, todo estimador lineal insesgado en $y^*$, $C^*y^*=C^*Py$, lo es en $y$. Las dos clases coinciden. El modelo transformado cumple Gauss-Markov con errores esféricos, de modo que por ese teorema ([cap. 2](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html)) MCO sobre $(y^*,X^*)$, es decir $\tilde\beta$, es el mejor de la clase. Insesgadez: $E(\tilde\beta\mid X)=\beta+(X^{*\top}X^*)^{-1}X^{*\top}E(\varepsilon^*\mid X)=\beta$. Varianza: $\sigma^2(X^{*\top}X^*)^{-1}=\sigma^2(X^\top\Omega^{-1}X)^{-1}$. Como MCO es lineal e insesgado (teorema [Teorema 4.1](https://aaramirez.github.io/mate-econometria/04-minimos-cuadrados-generalizados.html#eco04-mco)), pertenece a la clase y su varianza supera a la de $\tilde\beta$ en el orden de matrices. $\blacksquare$

∎

El teorema dice cuánto se pierde por ignorar Ω y es una cota que ninguna otra regla lineal e insesgada rompe. Hay casos en los que no se pierde nada: si $X$ y $\Omega$ cumplen $\Omega X=XC$ para alguna matriz $C$ (por ejemplo, si solo hay una constante y los errores están igualmente correlacionados), MCO y MCG coinciden; no es lo habitual.

En los hogares, tomando $\Omega=\operatorname{diag}(\text{ingreso}_i^2)$, o sea, una desviación del error proporcional al ingreso, MCG da $0{,}003086$ pesos por peso de ingreso, con error estándar $0{,}000209$; y $2{,}609$ por persona ($0{,}103$), con constante $2{,}831$. MCO daba $0{,}003017$ y $2{,}565$. Los coeficientes se parecen y los errores estándar no. Con la elipse de confianza del par (ingreso, personas) se ve la ganancia:

*Diagrama: **Las dos elipses del 95 %.** La naranja, grande, es la de MCO con error estándar de sándwich (HC3); la verde, chica y casi contenida en la otra, es la de MCG. Las dos contienen el valor verdadero $(3{,}000;\,2{,}5)$, pero MCG lo ubica con la mitad del área: $49\,\%$ de la de MCO.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/04-minimos-cuadrados-generalizados.html#04-diagrama-4))

Lo anterior es teoría exacta con $\Omega$ conocida. En una simulación con los mismos 600 valores de ingreso y errores con desviación $0{,}0016\cdot\text{ingreso}$ (semilla 2026, mil muestras), las dos estimaciones están centradas en el verdadero $0{,}003$: MCO con media $0{,}002991$ y desviación $0{,}000256$, MCG con media $0{,}002998$ y desviación $0{,}000133$. MCO tiene $1{,}92$ veces la dispersión.

*Diagrama: **Mil muestras, dos estimadores.** Histograma de la pendiente del ingreso por MCO (naranja) y por MCG (verde). Los dos son insesgados; MCG es mucho más preciso. Con las mismas muestras, MCO tiene $1{,}92$ veces la desviación de MCG.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/04-minimos-cuadrados-generalizados.html#04-diagrama-7))

## MCG como MCO sobre datos transformados

La transformación $P$ es un recurso de cálculo y también una manera de entender qué hace MCG. Cada fila de $y^*=Py$ y de $X^*=P\,X$ es una combinación lineal de filas originales, y la elección de $P$ depende de la forma de $\Omega$. Dos casos que se usan todo el tiempo:

- **Heterocedasticidad.** Si $\Omega=\operatorname{diag}(\omega_1,\dots,\omega_n)$, entonces $P=\operatorname{diag}(\omega_i^{-1/2})$: cada observación, variables y constante, se divide entre $\sqrt{\omega_i}$. Es la regresión ponderada o de **mínimos cuadrados ponderados** (*weighted least squares*, MCP, WLS) con pesos $1/\omega_i$. En los hogares, $\omega_i=\text{ingreso}_i^2$ lleva a dividir todo entre el ingreso: $\text{gasto}_i/\text{ingreso}_i$ contra $1/\text{ingreso}_i$, $1$ y $\text{personas}_i/\text{ingreso}_i$.
- **AR(1).** Si $\varepsilon_t=\rho\varepsilon_{t-1}+u_t$, la transformación de Prais-Winsten es $y_t^*=y_t-\rho y_{t-1}$ y $x_t^*=x_t-\rho x_{t-1}$ para $t\ge2$, y $y_1^*=\sqrt{1-\rho^2}\,y_1$ y $x_1^*=\sqrt{1-\rho^2}\,x_1$ para la primera. Es una **cuasi-diferencia**: con $\rho$ cerca de $1$ casi es diferenciar la serie.

*Diagrama: **Antes y después de transformar.** Residuos contra ingreso de los 600 hogares. A la izquierda, los de MCO forman un abanico (tercio alto sobre tercio bajo: $2{,}42$). Con pesos $\text{ingreso}^{-1{,}2}$ la franja queda pareja ($1{,}00$). Con $\text{ingreso}^{-2}$, dividir entre el ingreso, se pasa de la raya ($0{,}55$): los datos tienen además diferencias de región y de zona que dejan una parte de la varianza constante, así que $\Omega=\operatorname{diag}(\text{ingreso}^2)$ no es exactamente la verdadera.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/04-minimos-cuadrados-generalizados.html#04-diagrama-5))

Esto último importa. Si la $\Omega$ elegida no es la verdadera, MCG con esa matriz sigue siendo insesgado (el modelo transformado sigue siendo un modelo lineal con $E(\varepsilon^*\mid X)=0$) pero ya no es el mejor, y su error estándar «de libro», calculado como si la matriz fuera la correcta, es aproximado. Por eso en la práctica se piden errores estándar robustos incluso después de ponderar ([cap. 5](https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html)).

> **Laboratorio interactivo: MCG como MCO transformado: aplica la transformación paso a paso a los datos y mira la nube de residuos volverse esférica**
>
> Con los 600 hogares, avanzas en cuatro pasos: los datos y la recta de MCO, los residuos con su abanico, los pesos $1/\sqrt{\omega_i}$ de cada hogar y los residuos del modelo transformado. Con el deslizador eliges el exponente $\gamma$ de $\Omega=\operatorname{diag}(\text{ingreso}^\gamma)$ y miras, abajo, la desviación de los residuos por tramos de ingreso antes y después. ¿Para qué $\gamma$ queda más plana? ¿Qué pasa con $\gamma=2$? ¿Qué le pasa al coeficiente y a su error estándar?
>
> Los 600 hogares de la encuesta, gasto ~ ingreso + personas. El error tiene más varianza en los hogares de más ingreso. La transformación divide cada fila (variables y constante) entre √ω_i = ingreso^γ/2; con γ = 2 es dividir todo entre el ingreso. Abajo, la desviación típica de los residuos por tramos de ingreso, dividida entre la general: 1 = pareja. Mueve γ y mira cuál lo deja más plano. Ojo: los datos tienen además diferencias por región y por zona urbana que este modelo no incluye, así que la varianza real no es exactamente proporcional al ingreso al cuadrado; el γ que más aplana está entre 1 y 1,5, y con γ = 2 la transformación se pasa de la raya (los residuos de los más ricos quedan más pequeños que los de los pobres).
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/04-minimos-cuadrados-generalizados.html#04-lab-2

Un par de comprobaciones numéricas con las 600 filas. Con $\gamma=2$, `statsmodels.GLS(sigma=ingreso**2)`, `WLS(weights=1/ingreso**2)` y la regresión a mano de $y_i/\text{ingreso}_i$ sobre las variables divididas dan exactamente los mismos números: constante $2{,}831$, ingreso $0{,}003086$, personas $2{,}609$. Son tres maneras de escribir el mismo cálculo, y la práctica las compara.

## Mínimos cuadrados generalizados factibles

El estimador de Aitken usa $\Omega$, que casi nunca se conoce. Pero muchas veces se conoce su forma salvo unos pocos parámetros: la varianza proporcional a $x^{\gamma}$, o un AR(1) con $\rho$ desconocido. Entonces se **estima** $\Omega$ y se aplica MCG con $\hat\Omega$: es el estimador de **mínimos cuadrados generalizados factibles** (*feasible generalized least squares*, MCGF, FGLS).

Los pasos son siempre los mismos:

1. Se estima el modelo por MCO, que es consistente, y se guardan los residuos $e$.
2. Con $e$ se estima la forma de $\Omega$: en el caso de heterocedasticidad, la regresión auxiliar de $\ln e_i^2$ sobre $\ln x_i$ (la pendiente es el exponente $\gamma$ de la varianza); en el AR(1), $\hat\rho$ como la regresión de $e_t$ sobre $e_{t-1}$.
3. Se calcula $\hat\Omega$ y se aplica MCG con ella: $\hat{\tilde\beta}=(X^\top\hat\Omega^{-1}X)^{-1}X^\top\hat\Omega^{-1}y$.
4. Opcionalmente se itera: con los nuevos residuos se reestima $\Omega$, hasta que no cambie (en AR(1) es el procedimiento de Cochrane-Orcutt iterado del [capítulo 6](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html)).

El MCGF ya no es lineal en $y$ (la $\hat\Omega$ depende de $y$) y en muestras finitas ni siquiera es insesgado, así que el teorema de Aitken no se aplica tal cual. Lo que sí vale, en el límite, es lo siguiente.

**Proposición 4.4** (eficiencia asintótica de MCG factibles). Si $\hat\Omega$ es consistente en el sentido adecuado (por ejemplo, $\hat\gamma\to\gamma$ en probabilidad) y se cumplen condiciones leves sobre $X$, el estimador factible es consistente y tiene la misma distribución límite que el MCG ideal: $\sqrt n\,(\hat{\tilde\beta}-\beta)\xrightarrow{d}N\bigl(0,\sigma^2\operatorname{plim}(X^\top\Omega^{-1}X/n)^{-1}\bigr)$. Estimar $\Omega$ no cuesta eficiencia asintótica; en muestras chicas sí puede costarla.

La demostración queda fuera de este curso (se enuncia): la idea es que $X^\top(\hat\Omega^{-1}-\Omega^{-1})\varepsilon/\sqrt n\to0$ cuando $\hat\Omega-\Omega\to0$, de modo que la diferencia entre el factible y el ideal es de orden menor. En los hogares, la regresión auxiliar da $\hat\gamma=0{,}925$ ($0{,}924$ tras iterar; un exponente de la varianza, no de la desviación: la desviación crece como $\text{ingreso}^{0{,}46}$), con error estándar $0{,}155$, y MCGF con esos pesos da $0{,}003013$ con error estándar $0{,}000172$, entre el ingenuo de MCO ($0{,}000161$) y el de MCG con $\gamma=2$ ($0{,}000209$). La segunda vuelta de la iteración no cambia nada.

*Diagrama: **MCGF en los hogares.** Paso 1: MCO y residuos. Paso 2: $\ln e^2$ sobre $\ln(\text{ingreso})$ da $\hat\gamma=0{,}925$. Paso 3: MCG con esos pesos. Abajo, los cuatro intervalos de 95 % del coeficiente del ingreso: el ingenuo de MCO y el robusto, el de MCGF y el de MCG con $\gamma=2$. Todos contienen el valor verdadero; el del sándwich es el más ancho.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/04-minimos-cuadrados-generalizados.html#04-diagrama-6))

> **Laboratorio interactivo: MCG factibles en dos pasos: estima Ω con los residuos de MCO y compara su eficiencia con la de MCG ideal según el tamaño de la muestra**
>
> Con la varianza proporcional a $x^{\gamma}$ (la desviación, a $x^{\gamma/2}$) y un $\gamma$ verdadero que eliges, simulas quinientas muestras de tamaño 20, 40, 100 o 400. En cada una estimas $\gamma$ con los residuos y aplicas MCG con $\hat\Omega$. Ves tres histogramas (MCO, MCG ideal, MCG factible) y el del $\hat\gamma$. ¿Con qué $n$ iguala el factible al ideal? ¿Es el factible mejor que MCO con $n=20$?
>
> Cada muestra: paso 1, MCO y los residuos e; se estima γ regresando ln(e²) sobre ln(x) (la pendiente es γ); se arma Ω̂ = diag(x^γ̂). Paso 2, MCG con esa Ω̂. El modelo verdadero es y = 1 + 1·x + ε con Var(ε_i) = x_i^γ, es decir, desviación x_i^γ/2. El MCG «ideal» usa la γ verdadera, que en la práctica nadie conoce. 500 muestras por tamaño.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/04-minimos-cuadrados-generalizados.html#04-lab-3

El caso de la demanda de café muestra que estimar $\Omega$ no es inocuo. En la tabla trimestral, el error de la demanda estática tiene autocorrelación: **Durbin-Watson** (*Durbin-Watson statistic*: vale cerca de $2$ si los errores no se arrastran y menos si se arrastran) $1{,}019$ y $\hat\rho_1=0{,}489$ con MCO. Con MCGF AR(1) iterado (en `statsmodels`, `GLSAR`) el $\hat\rho$ sube de $0{,}491$ a $0{,}631$, $0{,}746$, $0{,}836$, $0{,}880$, $0{,}893$ y $0{,}895$, y se estabiliza en $0{,}896$ (el Cochrane-Orcutt iterado del [cap. 6](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html) termina en $0{,}900$). Y el resultado cambia por completo: la elasticidad precio pasa de $-0{,}393$ (error estándar $0{,}025$) a $-0{,}017$ (error estándar $0{,}047$), y la de ingreso, de $0{,}620$ a $0{,}385$.

*Diagrama: **La demanda trimestral con MCO, MCGF y diferencias.** A la izquierda, la elasticidad precio con su intervalo del 95 %. Con $\hat\rho=0{,}896$, MCGF casi diferencia la serie y el resultado se parece al de primeras diferencias ($0{,}008$): contesta otra pregunta, la de los cambios con los cambios (corto plazo), y la contesta mal: da $-0{,}017$ (e.e. $0{,}047$), no el $-0{,}30$ de corto plazo del modelo verdadero, ni el largo plazo ($-0{,}45$). A la derecha, las iteraciones de $\hat\rho$.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/04-minimos-cuadrados-generalizados.html#04-diagrama-9))

Esa es la advertencia de fondo. Un $\hat\rho$ cerca de $1$ convierte la transformación en una diferencia, y una regresión en diferencias no estima la relación de largo plazo que contenía la regresión en niveles. «MCGF con más precisión» no es una mejora del mismo número: es otra pregunta, y mal respondida. La regresión transformada también queda sesgada hacia cero (da $-0{,}017$ con e.e. $0{,}047$ y las primeras diferencias $+0{,}008$, lejos del $-0{,}30$ verdadero de corto plazo), porque omite el término de corrección de errores ([cap. 10](https://aaramirez.github.io/mate-econometria/10-cointegracion.html)) y por la simultaneidad ([cap. 9](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html)). Cuando el residuo de una regresión en niveles se parece a una caminata aleatoria, el remedio no es MCG con $\hat\rho\approx1$ sino pensar en dinámica ([cap. 8](https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html)) o en cointegración ([cap. 10](https://aaramirez.github.io/mate-econometria/10-cointegracion.html)).

## Errores estándar equivocados: el peligro real de ignorar Ω

Si $\Omega\ne I$ y se usa MCO con la salida estándar, el coeficiente sale insesgado y el error estándar sale mal. Dos efectos se juntan. Primero, el estimador de la varianza del error, $s^2=e^\top e/(n-k)$, ya no es insesgado para $\sigma^2$. Segundo, aun con $\sigma^2$ conocido, $\sigma^2(X^\top X)^{-1}$ no es la varianza del sándwich [(4.1)](https://aaramirez.github.io/mate-econometria/04-minimos-cuadrados-generalizados.html#eq:eco04-sandwich).

**Proposición 4.5** (sesgo de la varianza ingenua). Con $E(\varepsilon\mid X)=0$ y $\operatorname{Var}(\varepsilon\mid X)=\sigma^2\Omega$, y con $M=I-X(X^\top X)^{-1}X^\top$,

$$
E(s^2\mid X)=\sigma^2\,\frac{\operatorname{tr}(M\Omega)}{n-k},
$$

y el estimador ingenuo de la varianza, $s^2(X^\top X)^{-1}$, tiene esperanza $\sigma^2\frac{\operatorname{tr}(M\Omega)}{n-k}(X^\top X)^{-1}$, que en general no coincide con la varianza verdadera [(4.1)](https://aaramirez.github.io/mate-econometria/04-minimos-cuadrados-generalizados.html#eq:eco04-sandwich).

**Demostración · [Proposición 4.5](https://aaramirez.github.io/mate-econometria/04-minimos-cuadrados-generalizados.html#eco04-sesgo-s2).** Los residuos son $e=M\varepsilon$ y $e^\top e=\varepsilon^\top M\varepsilon$, un escalar, igual a su traza: $\operatorname{tr}(\varepsilon^\top M\varepsilon)=\operatorname{tr}(M\varepsilon\varepsilon^\top)$. Se toma esperanza: $E(e^\top e\mid X)=\operatorname{tr}(M\,\sigma^2\Omega)$, y se divide entre $n-k$. Con $\Omega=I$ la traza es $\operatorname{tr}(M)=n-k$ y se recupera $E(s^2)=\sigma^2$. $\blacksquare$

∎

Cuál sea la dirección del error depende de la forma de $\Omega$ y de $X$. El caso que más se estudia es el de los errores AR(1) positivos con un regresor persistente o con tendencia. Con $\rho>0$, el residuo de MCO «absorbe» parte del error que se arrastra, así que $\operatorname{tr}(M\Omega)/(n-k)<\operatorname{tr}(\Omega)/n$ y $s^2$ **subestima** la varianza del error; y el relleno $X^\top\Omega X$ suma covarianzas positivas entre observaciones vecinas que la fórmula ingenua ignora, de modo que la varianza real de $\hat\beta$ es mayor que la ingenua. Se acumulan los dos errores. Para una regresión sobre una tendencia lineal con $n=100$ y errores AR(1), el cociente entre la desviación real de la pendiente y la que reporta el programa es:

| $\rho$ | desviación real / e.e. ingenuo | $E(s^2)/\sigma_\varepsilon^2$ |
|---|---|---|
| $0{,}3$ | $1{,}36$ | $0{,}98$ |
| $0{,}5$ | $1{,}73$ | $0{,}96$ |
| $0{,}7$ | $2{,}39$ | $0{,}91$ |
| $0{,}9$ | $4{,}43$ | $0{,}70$ |

Con $\rho=0{,}9$, el programa reporta un error estándar que es una cuarta parte del real, y un $t$ de $4{,}4$, «significativo al 5 %», es en realidad un $t$ cercano a $1$. Con un regresor persistente tipo AR(1) con $0{,}8$ las cifras son $1{,}31$, $1{,}60$, $2{,}04$ y $2{,}70$.

*Diagrama: **La subestimación según ρ.** Cuántas veces es mayor la desviación real de MCO que el error estándar ingenuo, para un regresor con tendencia (naranja) y uno persistente (punteada). Con tendencia, MCO y MCG casi coinciden (curva gris), pero el error estándar está muy mal; con un regresor persistente, MCG además reduce mucho la dispersión (verde).* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/04-minimos-cuadrados-generalizados.html#04-diagrama-10))

En los hogares, con heterocedasticidad por ingreso, el efecto es el mismo en otra forma: el error estándar ingenuo del ingreso ($0{,}000161$) es el $54\,\%$ del robusto ($0{,}000295$). Si el error estándar fuera correcto, el estadístico $t=(b-\beta)/\text{e.e.}$ tendría desviación $1$; en realidad tiene $0{,}000295/0{,}000161\approx1{,}8$, y un contraste «del 5 %» rechaza la hipótesis verdadera el $28\,\%$ de las veces (ejercicio 5). En la simulación con semilla 2026, el intervalo «del 95 %» de MCO (con su error estándar de programa) cubre el valor verdadero solo el $66{,}9\,\%$ de las veces; el de MCG, el $95{,}7\,\%$.

*Diagrama: **Cuatro errores estándar del coeficiente del ingreso.** MCO ingenuo: $161$ (en millonésimas); MCO robusto (HC3): $295$; MCGF: $172$; MCG con $\Omega=\operatorname{diag}(\text{ingreso}^2)$: $209$. El ingenuo es el menor y el equivocado: el honesto de MCO es $295$.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/04-minimos-cuadrados-generalizados.html#04-diagrama-8))

Lo que hay que llevarse: ignorar $\Omega$ no cambia los coeficientes, cambia lo que se cree de ellos. Un efecto «significativo» puede ser puro ruido, y un intervalo «del 95 %» puede cubrir el 67 %. Hay tres salidas, que son las del diagrama del inicio: conocer $\Omega$ y usar MCG; estimarla y usar MCGF; o no tocar el estimador y corregir solo el error estándar con el sándwich robusto (heterocedasticidad: White, [cap. 5](https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html); autocorrelación: Newey-West, [cap. 6](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html)).

> **Laboratorio interactivo: Errores estándar equivocados: compara el error estándar que reporta MCO con la dispersión real del estimador en mil simulaciones con semilla**
>
> Eliges la forma de Ω (AR(1) o heterocedástica), su intensidad y $n$. En mil muestras calculas el $t$ de la hipótesis verdadera $\beta=1$ con el error estándar que reporta cualquier programa y cuentas cuántas veces rechaza. Dos gráficos: el histograma del $t$ contra la normal estándar y las barras del error estándar que se reporta contra la dispersión real, para MCO y MCG. ¿Cuánto rechaza MCO con $\rho=0{,}7$ y $n=100$? ¿Y con $n=400$? ¿Y MCG?
>
> y = 1 + 1·x + ε con x fijo (persistente en el caso AR(1)). En cada una de las 1 000 muestras se calcula el t de la hipótesis verdadera β = 1 con el error estándar que reporta cualquier programa, s²(X′X)⁻¹. Si el error estándar fuera correcto, el t seguiría una normal estándar y rechazaría el 5 % de las veces. Con Ω ≠ I rechaza mucho más.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/04-minimos-cuadrados-generalizados.html#04-lab-4

> **En la práctica.** **Quién usa MCG, y por qué casi siempre con errores robustos.** En la práctica, el MCG puro con $\Omega$ conocida es raro: aparece en promedios de grupos con tamaños conocidos (datos agregados por municipio, donde la varianza del promedio es $\sigma^2/n_g$), en modelos de efectos aleatorios de panel ([cap. 12](https://aaramirez.github.io/mate-econometria/12-datos-de-panel.html)) y en sistemas de ecuaciones («aparentemente no relacionadas»). Lo habitual es MCO con errores estándar robustos a heterocedasticidad (White) o a autocorrelación (Newey-West), o MCGF con una forma sencilla de $\Omega$ y errores robustos encima, para protegerse si la forma se eligió mal. `statsmodels` ofrece `GLS`, `WLS`, `GLSAR` y las opciones `cov_type="HC3"` y `"HAC"` de `OLS`; en R, `nlme::gls` y `sandwich::vcovHC`. Los institutos de estadística, los bancos centrales y las empresas de consumo masivo estiman encuestas y paneles con estas herramientas todos los meses.

### Práctica (en la terminal): Estima con `statsmodels.GLS` un modelo con Ω conocida y compáralo con OLS

Con los 600 hogares estimas gasto contra ingreso y personas por MCO (con error estándar ingenuo y con sándwich HC3), por MCG con $\Omega=\operatorname{diag}(\text{ingreso}^2)$ con `sm.GLS`, por mínimos cuadrados ponderados con `sm.WLS` (el mismo cálculo) y a mano, dividiendo todo entre el ingreso. Terminas con MCG factibles, estimando el exponente de la varianza con los residuos. Trabaja en la carpeta `econometria` del [cap. 1](https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html), con el entorno activado; si llegas directo, crea la carpeta y el entorno como dice el cap. 1 y descarga `eco.py`.

```
# Windows
cd $HOME\econometria
.venv\Scripts\activate
curl.exe -O https://aaramirez.github.io/mate-econometria/datos/eco.py

# macOS y Linux
cd ~/econometria
source .venv/bin/activate
curl -O https://aaramirez.github.io/mate-econometria/datos/eco.py
```

1. Guarda este programa como `mcg.py`.

```
# Cap. 4: MCO frente a MCG con los 600 hogares; Omega = diag(ingreso^2)
import numpy as np
import pandas as pd
import statsmodels.api as sm
import matplotlib.pyplot as plt
from eco import hogares

h = hogares()
X = sm.add_constant(h[["ingreso", "personas"]])
y = h["gasto"]

# 1. MCO con sus errores estándar ingenuos y robustos (sándwich HC3)
mco = sm.OLS(y, X).fit()
robusto = mco.get_robustcov_results("HC3")
print("MCO: ingreso", round(mco.params["ingreso"], 6), "e.e. ingenuo", round(mco.bse["ingreso"], 6), "e.e. HC3", round(robusto.bse[1], 6))

# 2. MCG con Omega conocida (varianza proporcional al ingreso al cuadrado): sm.GLS recibe la diagonal de Omega
mcg = sm.GLS(y, X, sigma=h["ingreso"] ** 2).fit()
print("MCG: ingreso", round(mcg.params["ingreso"], 6), "e.e.", round(mcg.bse["ingreso"], 6), "| personas", round(mcg.params["personas"], 3), "e.e.", round(mcg.bse["personas"], 3))

# 3. Lo mismo con mínimos cuadrados ponderados, pesos 1/ingreso^2: son el mismo estimador
mcp = sm.WLS(y, X, weights=1 / h["ingreso"] ** 2).fit()
print("¿MCG y MCP coinciden?", np.allclose(mcg.params, mcp.params), np.allclose(mcg.bse, mcp.bse))

# 4. A mano: P = diag(1/ingreso), MCO sobre los datos transformados
P = 1 / h["ingreso"].to_numpy()
mano = sm.OLS(y.to_numpy() * P, X.to_numpy() * P[:, None]).fit()
print("a mano:", np.round(mano.params, 6))

# 5. MCG factibles: estimar la forma de la varianza con los residuos de MCO
aux = sm.OLS(np.log(mco.resid ** 2), sm.add_constant(np.log(h["ingreso"]))).fit()
gamma = aux.params.iloc[1]
mcgf = sm.WLS(y, X, weights=h["ingreso"] ** (-gamma)).fit()
print("MCGF: exponente", round(gamma, 3), "ingreso", round(mcgf.params["ingreso"], 6), "e.e.", round(mcgf.bse["ingreso"], 6))

# 6. Gráfica: los residuos de MCO tienen forma de abanico; los transformados, no
fig, ejes = plt.subplots(1, 2, figsize=(10, 3.8), sharex=True)
ejes[0].scatter(h["ingreso"], mco.resid, s=6, alpha=0.5)
ejes[0].set_title("residuos de MCO")
ejes[1].scatter(h["ingreso"], mcg.resid / h["ingreso"], s=6, alpha=0.5, color="tab:green")
ejes[1].set_title("residuos transformados (÷ ingreso)")
for e in ejes:
    e.axhline(0, color="gray", lw=0.8)
    e.set_xlabel("ingreso del hogar")
plt.tight_layout()
plt.savefig("mcg_hogares.png", dpi=120)
plt.show()
```

2. Córrelo:

```
# Windows
python mcg.py

# macOS y Linux
python3 mcg.py
```

**Qué observar:** que los coeficientes se parecen (ingreso $0{,}003017$ con MCO y $0{,}003086$ con MCG; personas $2{,}565$ y $2{,}609$) y los errores estándar no ($0{,}000161$ ingenuo, $0{,}000295$ robusto y $0{,}000209$ con MCG para el ingreso); que `GLS`, `WLS` y el cálculo a mano dan exactamente los mismos números; que MCGF estima un exponente de $0{,}925$ y un error estándar entre el ingenuo y el de MCG ($0{,}000172$); y en la gráfica, que los residuos de MCO se abren en abanico y los transformados forman una franja casi pareja.

## Ejercicios

**Ejercicio 4.1** ★☆☆. Un modelo sin constante, $y_i=\beta x_i+\varepsilon_i$, con $x=(1,2,3)$ y $\operatorname{Var}(\varepsilon_i)=\sigma^2x_i^2$ (errores no correlacionados). Calcula la varianza de MCO y la de MCG, en múltiplos de $\sigma^2$, y su cociente.

**Pista.** MCO: $\operatorname{Var}=\sigma^2\sum x_i^4/(\sum x_i^2)^2$. MCG: $\sigma^2(X^\top\Omega^{-1}X)^{-1}$ con $\Omega=\operatorname{diag}(x_i^2)$.

**Solución.** MCO: $\sum x^2=14$, $\sum x^4=1+16+81=98$, varianza $98\sigma^2/196=0{,}5\,\sigma^2$. MCG: $X^\top\Omega^{-1}X=\sum x_i^2/x_i^2=3$, varianza $\sigma^2/3=0{,}333\,\sigma^2$. El cociente es $1{,}5$: MCO tiene una varianza $50\,\%$ mayor.

**Ejercicio 4.2** ★☆☆. Con los datos del ejercicio 1 y $y=(2,5,9)$, calcula $\hat\beta$ de MCO y $\tilde\beta$ de MCG. Verifica que MCG es el promedio de $y_i/x_i$.

**Pista.** Con $P=\operatorname{diag}(1/x_i)$, el modelo transformado es $y_i/x_i=\beta+\varepsilon_i^*$, con errores de varianza $\sigma^2$.

**Solución.** MCO: $\sum xy/\sum x^2=(2+10+27)/14=39/14=2{,}786$. MCG: $y/x=(2;\,2{,}5;\,3)$ y su promedio es $2{,}5$. Es la regresión sobre una constante de los datos transformados.

**Ejercicio 4.3** ★★☆. Demuestra que $E(s^2\mid X)=\sigma^2\operatorname{tr}(M\Omega)/(n-k)$ cuando $\operatorname{Var}(\varepsilon\mid X)=\sigma^2\Omega$, y calcula el valor en el caso de $\Omega$ equicorrelada con $k=1$ (solo una constante): $n$ observaciones, varianza $\sigma^2$ y covarianza $\rho\sigma^2$ entre dos errores cualesquiera.

**Pista.** Con una constante, $M=I-\mathbf 1\mathbf 1^\top/n$. La traza de $M\Omega$ es $\operatorname{tr}(\Omega)-\mathbf 1^\top\Omega\mathbf 1/n$.

**Solución.** La demostración es la de la proposición del texto: $e^\top e=\varepsilon^\top M\varepsilon=\operatorname{tr}(M\varepsilon\varepsilon^\top)$. Para el caso equicorrelado, $\operatorname{tr}(\Omega)=n$ y $\mathbf 1^\top\Omega\mathbf 1=n+n(n-1)\rho$, así que $\operatorname{tr}(M\Omega)=n-1-(n-1)\rho=(n-1)(1-\rho)$ y $E(s^2)=\sigma^2(1-\rho)$. La varianza de la media muestral es $\sigma^2[1+(n-1)\rho]/n$, mucho mayor que $s^2/n$ si $\rho>0$: el error estándar ingenuo se queda corto por ambos lados.

**Ejercicio 4.4** ★★☆. Para el AR(1) estacionario $\varepsilon_t=\rho\varepsilon_{t-1}+u_t$, con $u_t$ de varianza $\sigma_u^2$ y $|\rho|<1$, demuestra que la transformación de Prais-Winsten da errores de varianza $\sigma_u^2$ y no correlacionados: que $\operatorname{Var}(\varepsilon_t-\rho\varepsilon_{t-1})=\sigma_u^2$ y que la primera observación multiplicada por $\sqrt{1-\rho^2}$ también tiene varianza $\sigma_u^2$.

**Pista.** $\operatorname{Var}(\varepsilon_1)=\sigma_u^2/(1-\rho^2)$ en el estado estacionario, y $\varepsilon_t-\rho\varepsilon_{t-1}=u_t$.

**Solución.** Para $t\ge2$, $\varepsilon_t-\rho\varepsilon_{t-1}=u_t$, con varianza $\sigma_u^2$ y no correlacionado con los demás (las innovaciones lo son). Para $t=1$, $\operatorname{Var}(\sqrt{1-\rho^2}\,\varepsilon_1)=(1-\rho^2)\,\sigma_u^2/(1-\rho^2)=\sigma_u^2$, y es independiente de $u_2,u_3,\dots$. Así $\operatorname{Var}(P\varepsilon)=\sigma_u^2I$. Sin la primera fila se pierde una observación (Cochrane-Orcutt) y con muestras chicas o $\rho$ alto cuenta.

**Ejercicio 4.5** ★★☆. En los hogares, el error estándar ingenuo del ingreso vale $0{,}000161$ y el robusto, $0{,}000295$. Si el verdadero es el robusto y la hipótesis nula es cierta, ¿con qué frecuencia rechaza un contraste «del 5 %» ($|t|>1{,}96$) calculado con el error estándar ingenuo? (Usa $\Phi(1{,}07)=0{,}858$.)

**Pista.** Si $\hat\beta$ tiene desviación real $s_r$ y el programa usa $s_n$, entonces $t$ tiene desviación $s_r/s_n$ (aproximadamente normal).

**Solución.** $s_r/s_n=0{,}000295/0{,}000161=1{,}83$. Entonces $P(|t|>1{,}96)=2[1-\Phi(1{,}96/1{,}83)]=2[1-\Phi(1{,}07)]=2(0{,}142)=0{,}28$. Un contraste «del 5 %» rechaza el $28\,\%$ de las veces una hipótesis verdadera. Con la simulación del texto (cobertura $66{,}9\,\%$, rechazo $33{,}1\,\%$) el resultado es parecido, un poco peor porque allí el error estándar ingenuo es todavía más chico respecto al real.

**Ejercicio 4.6** ★★★. Demuestra directamente, sin usar el teorema de Aitken, que $\operatorname{Var}(\hat\beta)-\operatorname{Var}(\tilde\beta)$ es semidefinida positiva, con $A=(X^\top X)^{-1}X^\top$ y $B=(X^\top\Omega^{-1}X)^{-1}X^\top\Omega^{-1}$. (Sugerencia: $D=A-B$ cumple $B\Omega D^\top=0$.)

**Pista.** Verifica que $B\Omega D^\top=B\Omega A^\top-B\Omega B^\top$ y que ambos términos son iguales a $(X^\top\Omega^{-1}X)^{-1}$.

**Solución.** $B\Omega A^\top=(X^\top\Omega^{-1}X)^{-1}X^\top\Omega^{-1}\Omega X(X^\top X)^{-1}=(X^\top\Omega^{-1}X)^{-1}$ y $B\Omega B^\top=(X^\top\Omega^{-1}X)^{-1}X^\top\Omega^{-1}\Omega\Omega^{-1}X(X^\top\Omega^{-1}X)^{-1}=(X^\top\Omega^{-1}X)^{-1}$; la resta es cero. Entonces $A\Omega A^\top=(B+D)\Omega(B+D)^\top=B\Omega B^\top+D\Omega D^\top$ (los cruzados se anulan), y $\sigma^2D\Omega D^\top$ es semidefinida positiva por ser $\Omega$ definida positiva. Esa es la diferencia de varianzas.

**Ejercicio 4.7** ★★★. En la demanda trimestral, MCO da una elasticidad precio de $-0{,}393$ y MCGF con $\hat\rho=0{,}896$ da $-0{,}017$. El verdadero efecto de largo plazo es $-0{,}45$. Explica por qué MCGF no «mejoró» la estimación y qué estima. ¿Qué estimaría con $\rho=0$? ¿Y con $\rho=1$?

**Pista.** Piensa en la transformación $y_t-\rho y_{t-1}$ aplicada a una relación de largo plazo y a una de corto plazo.

**Solución.** Con $\rho=0$ la transformación es la identidad: MCGF vuelve a MCO y estima la relación en niveles. Con $\rho=1$ es la primera diferencia: estima cómo responden los cambios de consumo a los cambios de precio, es decir, la pregunta del corto plazo, que en el modelo simulado vale $-0{,}30$ y no es el largo plazo. Con $\hat\rho=0{,}896$ está muy cerca de la diferencia, y por eso da casi lo mismo que la regresión en diferencias ($+0{,}008$): son preguntas distintas, y comparar $-0{,}017$ con $-0{,}45$ no tiene sentido. Además, ni siquiera responde bien la de corto plazo: sale $-0{,}017$ (e.e. $0{,}047$), no $-0{,}30$, porque queda sesgada hacia cero al omitir el término de corrección de errores (cap. 10) y por la simultaneidad (cap. 9). Es «otra pregunta, y mal respondida». Lo que MCO delata es la autocorrelación (Durbin-Watson $1{,}02$), y el remedio es modelar la dinámica ([cap. 8](https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html)), no solo transformar.

**Ejercicio 4.8** ★★★. Con `eco.py`, reproduce la estimación de MCGF de los hogares, itera cinco veces el paso de estimar el exponente $\gamma$ con los residuos del modelo ponderado y comprueba si cambia. Después simula en Python (semilla 2026) la cobertura del intervalo de 95 % de MCO con su error estándar ingenuo, con errores $0{,}0016\cdot\text{ingreso}\cdot z$, en mil muestras.

**Pista.** Para la iteración, recalcula `resid = y - X @ params` del modelo ponderado y repite la regresión de `log(resid**2)` sobre `log(ingreso)`. Para la simulación, `rng = np.random.default_rng(2026)` y `OLS(yy, X).fit()` por muestra.

**Solución.** La iteración no cambia nada: $\hat\gamma=0{,}924$ en las cinco vueltas, con ingreso $0{,}003013$ y error estándar $0{,}000172$. La simulación con $\beta=(2;\,0{,}003;\,2{,}5)$ da una cobertura de $66{,}9\,\%$ con MCO ingenuo y $95{,}7\,\%$ con MCG (media del error estándar ingenuo $0{,}000130$ contra una desviación real de $0{,}000256$).

## Con la IA

### Prompt para la IA: Elige entre MCO robusto, MCG y MCG factibles

```
Te paso un modelo de regresión con su contexto (corte transversal, serie de tiempo, datos agrupados), los residuos contra las variables que me preocupan, el valor del Durbin-Watson o de una prueba de heterocedasticidad, y las estimaciones por MCO con sus errores estándar ingenuos y robustos. Dime, en orden: qué forma de $\Omega$ sugieren los residuos (varianza cambiante, autocorrelación, grupos); si conviene MCO con errores robustos, MCG con una $\Omega$ conocida o MCG factibles, y por qué; qué parámetros de $\Omega$ habría que estimar y con qué regresión auxiliar; qué esperarías ver en el coeficiente y en el error estándar al pasar de MCO a MCG; y qué advertencia darías si $\hat\rho$ resultara cercano a 1. Si falta un dato para decidir, dime cuál.
```

## La idea clave

Con $\operatorname{Var}(\varepsilon)=\sigma^2\Omega$, MCO sigue insesgado, pero su varianza es el sándwich $\sigma^2(X^\top X)^{-1}X^\top\Omega X(X^\top X)^{-1}$, no la fórmula de los programas, y deja de ser el mejor. El estimador de Aitken, $\tilde\beta=(X^\top\Omega^{-1}X)^{-1}X^\top\Omega^{-1}y$, es MCO sobre los datos $(Py,P\,X)$ con $P^\top P=\Omega^{-1}$ y es el mejor lineal insesgado, porque el modelo transformado cumple Gauss-Markov. Si $\Omega$ se estima con los residuos de MCO, el factible tiene la misma distribución límite; en los hogares, $0{,}003086$ con error estándar $0{,}000209$ frente a $0{,}003017$ con el ingenuo $0{,}000161$ (el honesto es $0{,}000295$). El peligro real de ignorar $\Omega$ no es el sesgo sino la inferencia: el intervalo «del 95 %» puede cubrir el $67\,\%$, y con $\hat\rho$ cerca de 1 la transformación casi diferencia y cambia la pregunta.

*Si se conoce la forma del error, se transforman los datos hasta que el error sea esférico y se aplica MCO.*

## Pruébate

### Pruébate

- **¿Qué se conserva y qué se pierde de MCO cuando $\operatorname{Var}(\varepsilon)=\sigma^2\Omega$?**
  Respuesta: Se conserva el insesgamiento; se pierde la eficiencia (ya no es el mejor lineal insesgado) y la fórmula de la varianza, que pasa a ser el sándwich.
- **¿Qué dice el teorema de Aitken?**
  Respuesta: Con Ω conocida, MCG es el mejor estimador lineal insesgado: su varianza es la menor en el orden de matrices; se demuestra transformando con $P$ ($P^\top P=\Omega^{-1}$) y aplicando Gauss-Markov.
- **¿Qué es MCG en términos de MCO?**
  Respuesta: MCO aplicado a los datos transformados $Py$ y $P\,X$, donde $P$ hace que el error sea esférico; con varianza cambiante, es dividir cada fila entre $\sqrt{\omega_i}$.
- **¿Qué cambia entre MCG y MCG factibles?**
  Respuesta: Que Ω se estima con los residuos de MCO; el factible ya no es lineal ni insesgado en muestras finitas, pero es consistente y asintóticamente igual de eficiente si $\hat\Omega$ es consistente.
- **Si el programa reporta un error estándar de $0{,}0987$ y la dispersión real es $0{,}1932$, ¿qué pasa con las pruebas?**
  Respuesta: Los $t$ son demasiado grandes, rechazan hipótesis verdaderas con mucha más frecuencia que el 5 % nominal y los intervalos cubren menos del 95 %.
- **¿Por qué MCGF con $\hat\rho\approx0{,}9$ no «mejora» una regresión en niveles?**
  Respuesta: Porque la transformación casi diferencia la serie y estima el efecto de corto plazo, que es otra pregunta que la del largo plazo.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es la matriz de Cholesky y cómo se usa para calcular $P$ en la práctica?
   Pista: busca «Cholesky decomposition generalized least squares transformation».
2. ¿Qué son los errores estándar agrupados (*clustered standard errors*) y cuándo hacen falta?
   Pista: busca «cluster-robust standard errors Cameron Miller practitioner's guide».
3. ¿En qué consiste la prueba de Hausman para comparar MCO con MCG y qué se concluye si los dos estimadores difieren?
   Pista: busca «Hausman specification test OLS versus GLS».
4. ¿Qué es el estimador de mínimos cuadrados generalizados para ecuaciones aparentemente no relacionadas (SUR, *seemingly unrelated regressions*) de Zellner?
   Pista: busca «seemingly unrelated regressions Zellner feasible GLS».
5. ¿Cómo se estiman errores estándar robustos a heterocedasticidad y a autocorrelación a la vez (HAC, *heteroskedasticity and autocorrelation consistent*)?
   Pista: busca «Newey-West HAC covariance matrix».

## Para saber más

### Para saber más

- [Generalized least squares](https://en.wikipedia.org/wiki/Generalized_least_squares) · el estimador de Aitken y su versión factible, en inglés
- [Weighted least squares](https://en.wikipedia.org/wiki/Weighted_least_squares) · MCG con matriz diagonal, en inglés
- [Teorema de Gauss-Markov](https://en.wikipedia.org/wiki/Gauss%E2%80%93Markov_theorem) · el resultado que se usa en la demostración de Aitken, en inglés
- [Heteroskedasticity-consistent standard errors](https://en.wikipedia.org/wiki/Heteroskedasticity-consistent_standard_errors) · el sándwich de White, en inglés
- [Econometrics with R](https://www.econometrics-with-r.org/) · libro de libre acceso, con ejemplos de errores estándar robustos y MCG
- [Generalized least squares en statsmodels](https://www.statsmodels.org/stable/regression.html) · GLS, WLS y GLSAR en Python, las funciones de la práctica

---

# Heterocedasticidad: pruebas y remedios

*En la encuesta de 600 hogares del mercado del café, el residuo del gasto en café tiene una desviación de 3,2 pesos en el tercio de menor ingreso y de 7,8 en el de mayor ingreso: 2,4 veces más. Los coeficientes de mínimos cuadrados siguen siendo buenos, pero el error estándar que reporta la fórmula clásica para el ingreso (0,000161) es casi la mitad del que se mide con el estimador sándwich de White (0,000295), y un intervalo del 95 % «ingenuo» cubre el valor verdadero solo el 69 % de las veces. Este capítulo **detecta** la heterocedasticidad con las pruebas de Goldfeld-Quandt, Breusch-Pagan (con el estadístico LM, de *Lagrange multiplier*, multiplicador de Lagrange: 136,74), Glejser y White (LM = 151,42), demuestra por qué la prueba es un $nR^2$, **pondera** con mínimos cuadrados ponderados (el error estándar del ingreso baja a 0,000209), deduce el **estimador sándwich** y sus variantes HC1, HC2 y HC3 (*heteroskedasticity-consistent*, consistentes ante heterocedasticidad; corrigen por apalancamiento) y termina con la regla práctica: robustos siempre, ponderar cuando se conoce la forma.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html.

El material de Matemática está en proceso de curado: puede tener errores.

El [cap. 2](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html) estimó la curva de Engel de los hogares y el [cap. 4](https://aaramirez.github.io/mate-econometria/04-minimos-cuadrados-generalizados.html) demostró que, si $\operatorname{Var}(\varepsilon)=\sigma^2\Omega$ con $\Omega\ne I$, MCO (*ordinary least squares*, mínimos cuadrados ordinarios) sigue insesgado pero ya no es el mejor, que pasa a ser MCG (*generalized least squares*, mínimos cuadrados generalizados), y su error estándar usual es el equivocado. Este capítulo trata el primero de los dos tipos de $\Omega$ que importan en economía: la matriz **diagonal**, donde cada observación tiene su propia varianza. La versión estadística, con los residuos de las viviendas, está en [Modelos lineales](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html); aquí se mira con ojos de econometrista: qué causa la varianza desigual en datos económicos, cuáles son las pruebas, cuánto cuesta ignorarla y qué hacer. La otra forma de $\Omega$, errores correlacionados en el tiempo, es el [cap. 6](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html).

El ejemplo son los 600 hogares de la encuesta de 2024 del país inventado: el gasto mensual en café $y_i$ en función del ingreso del hogar y del número de personas, $y_i=\beta_0+\beta_1\,\text{ingreso}_i+\beta_2\,\text{personas}_i+\varepsilon_i$. Todo es ficticio. MCO da $\hat\beta_1=0{,}003017$ (cada peso más de ingreso mensual suma tres milésimas de peso al gasto en café) y $\hat\beta_2=2{,}565$, con $R^2=0{,}609$ y $\hat\sigma=5{,}455$ pesos.

> **Imagínalo así.** Medir con una regla de carpintero un clavo y una casa. Al clavo se le acierta al milímetro; a la casa, al centímetro, con suerte. La regla no es mala: el error crece con el tamaño de lo medido. Un hogar de 1 000 pesos de ingreso solo puede gastar en café unos pocos pesos más o menos que otro igual; uno de 6 000 puede gastar 10 o 40 y las dos cosas son «normales». La recta de gasto sobre ingreso acierta en promedio, pero la nube de hogares ricos es mucho más ancha que la de hogares pobres. Eso es **heterocedasticidad**.

## Causas habituales: escala, agregación y aprendizaje

**Definición 5.1** (homocedasticidad y heterocedasticidad). En el modelo $y=X\beta+\varepsilon$ con errores independientes, hay **homocedasticidad** (*homoskedasticity*) si $\operatorname{Var}(\varepsilon_i\mid X)=\sigma^2$ para todo $i$, y **heterocedasticidad** (*heteroskedasticity*) si $\operatorname{Var}(\varepsilon_i\mid X)=\sigma_i^2$ cambia con la observación. Entonces $\operatorname{Var}(\varepsilon\mid X)=\Omega=\operatorname{diag}(\sigma_1^2,\dots,\sigma_n^2)$, un caso particular del $\sigma^2\Omega$ del cap. 4 (aquí se absorbe $\sigma^2$ en las varianzas individuales).

Con corte transversal es la regla y no la excepción. Tres causas explican casi todos los casos.

- **Escala.** Cuando las unidades difieren mucho en tamaño, el error crece con la variable que mide el tamaño. En los hogares, quien tiene más ingreso tiene más margen para gastar mucho o poco en café, y $\sigma_i\propto x_i$. En el modelo con que se simularon los datos la desviación del error es exactamente $0{,}0016$ veces el ingreso. El remedio que enseña el [cap. 2](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html) a veces funciona: en logaritmos los errores son relativos, y la heterocedasticidad por escala suele ceder (aquí la elasticidad gasto-ingreso es $0{,}342$ y Breusch-Pagan baja de $136{,}74$ a $14{,}01$, aunque todavía rechaza).
- **Agregación.** Si la unidad es el promedio de $n_g$ personas (la provincia, la región, el grupo), el error del promedio tiene varianza $\sigma^2/n_g$: los grupos chicos se mueven más que los grandes. Los datos agregados casi siempre son heterocedásticos con una forma conocida.
- **Aprendizaje.** Con la práctica los errores se encogen: una tostadora nueva se equivoca más al fijar la producción que una con veinte años de oficio, un analista novato más que uno experimentado. La varianza decrece con la experiencia, el tiempo o el tamaño acumulado.

También la producen una **variable omitida** que se reparte desigual (aquí, la región y la zona de residencia, que se omiten) y una **forma funcional equivocada**: no todo abanico es varianza; a veces es una curva mal ajustada con una recta (el cap. 3 trae RESET, *regression specification error test*, prueba de error de especificación de la regresión, para eso).

*Diagrama: **La nube de los 600 hogares.** Gasto mensual en café contra ingreso, con la recta de MCO (evaluada con 3,15 personas, el promedio) y una banda de dos desviaciones estimadas del residuo, que se abre hacia la derecha: la desviación del residuo es $3{,}2$ pesos en el tercio de menor ingreso, $4{,}2$ en el del medio y $7{,}8$ en el de mayor ingreso, $2{,}4$ veces más.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html#05-diagrama-1))

*Diagrama: **Tres causas, tres abanicos.** Con datos simulados (semilla 2026): la escala, donde la desviación crece con $x$; la agregación, donde los puntos son promedios de $n_g$ personas y los círculos grandes (grupos más numerosos) se apartan menos de la recta; el aprendizaje, donde la dispersión se encoge con la experiencia. La recta es siempre la verdadera: MCO acierta en promedio en los tres.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html#05-diagrama-2))

### Qué le pasa a MCO

El [cap. 4](https://aaramirez.github.io/mate-econometria/04-minimos-cuadrados-generalizados.html) demostró que con $\operatorname{Var}(\varepsilon)=\Omega$ el estimador sigue siendo insesgado. Su varianza se calcula sin más que sustituir.

**Proposición 5.2** (varianza de MCO con errores heterocedásticos). Si $\varepsilon_1,\dots,\varepsilon_n$ son independientes con media cero y varianzas $\sigma_i^2$ (dado $X$), entonces $\hat\beta$ es insesgado y

$$
\operatorname{Var}(\hat\beta\mid X)=(X^\top X)^{-1}\Bigl(\sum_{i=1}^n\sigma_i^2\,x_ix_i^\top\Bigr)(X^\top X)^{-1}.\tag{5.1}
$$

En cambio, la fórmula clásica $s^2(X^\top X)^{-1}$ estima otra cosa: $\sigma^2(X^\top X)^{-1}$, que coincide con la anterior solo si $\sum\sigma_i^2x_ix_i^\top=\sigma^2X^\top X$.

**Demostración · [Proposición 5.2](https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html#eco05-var).** De $y=X\beta+\varepsilon$ sale $\hat\beta-\beta=(X^\top X)^{-1}X^\top\varepsilon$, de media cero. Entonces $\operatorname{Var}(\hat\beta\mid X)=(X^\top X)^{-1}X^\top\,E(\varepsilon\varepsilon^\top)\,X(X^\top X)^{-1}$, y $E(\varepsilon\varepsilon^\top)=\operatorname{diag}(\sigma_i^2)$ por la independencia. Como $X^\top\operatorname{diag}(\sigma_i^2)X=\sum_i\sigma_i^2x_ix_i^\top$, queda la fórmula. Si todas las $\sigma_i^2$ valen $\sigma^2$, la suma es $\sigma^2X^\top X$ y se recupera $\sigma^2(X^\top X)^{-1}$. $\blacksquare$

∎

En la regresión simple se ve cuánto se equivoca la fórmula clásica. Sea $d_i=x_i-\bar x$ y $S=\sum d_i^2$. Entonces $\hat\beta_1-\beta_1=\sum d_i\varepsilon_i/S$ y $\operatorname{Var}(\hat\beta_1)=\sum d_i^2\sigma_i^2/S^2$, mientras que la fórmula clásica estima, en promedio y con muestras grandes, $\bar\sigma^2/S$ con $\bar\sigma^2=\tfrac1n\sum\sigma_i^2$ (porque $E\,s^2=\sum\sigma_i^2(1-h_{ii})/(n-2)\approx\bar\sigma^2$ cuando ningún dato tiene apalancamiento grande). El cociente es

$$
\frac{\operatorname{Var}(\hat\beta_1)}{\bar\sigma^2/S}=\frac{\tfrac1n\sum d_i^2\sigma_i^2}{\bigl(\tfrac1n\sum d_i^2\bigr)\bar\sigma^2}=1+\frac{\operatorname{Cov}(d_i^2,\sigma_i^2)}{\overline{d^2}\;\bar\sigma^2},\tag{5.2}
$$

donde la covarianza y las medias son sobre las $n$ observaciones (la igualdad es $\overline{d^2\sigma^2}=\overline{d^2}\,\bar\sigma^2+\operatorname{Cov}$). Si la varianza es mayor donde $x$ está lejos de su media, la covarianza es positiva y la fórmula clásica **subestima** la varianza; si es mayor cerca de la media, la sobrestima. Con $x=(1,1,1,1,10)$ y $\sigma_i^2\propto x_i^2$ el cociente vale $3{,}86$: el dato extremo manda en la pendiente y es el más ruidoso. En los hogares, con unos pocos hogares de ingreso muy alto, el cociente de varianzas entre el sándwich y la fórmula clásica es $3{,}24$ (errores estándar en razón $1{,}80$). La heterocedasticidad no sesga: **engaña sobre la precisión**.

> **Laboratorio interactivo: Ensancha la varianza con el ingreso: mira el abanico, la prueba de Breusch-Pagan y cuánto se queda corto el intervalo ingenuo**
>
> Mueves κ, que dice cuánto crece la desviación del error con el ingreso (κ = 0 es varianza constante, κ = 1 es proporcional), y el número de hogares. El laboratorio simula la muestra con semilla, dibuja la nube con la recta de MCO, la verdadera y la banda de ±2 desviaciones, los residuos, el estadístico del multiplicador de Lagrange (*Lagrange multiplier*, LM) de Breusch-Pagan y, con 400 muestras nuevas, el histograma de la pendiente y la cobertura de los intervalos ingenuos y robustos. Antes de moverlo, apuesta qué fracción de intervalos del 95 % cubre el valor verdadero con κ = 1. ¿A partir de qué κ rechaza Breusch-Pagan con n = 200? ¿Mejora la cobertura al subir n? ¿Y con errores robustos?
>
> Cada hogar gasta B0 + B1·ingreso + error, con B1 = 0,003, y el error tiene desviación proporcional a ingreso^κ (κ = 0: varianza constante). La varianza media del error es la misma para todo κ: solo cambia cómo se reparte. La cobertura sale de 400 muestras nuevas con los mismos ingresos.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html#05-lab-1

## Pruebas de Goldfeld-Quandt, Breusch-Pagan, Glejser y White

Antes de cualquier prueba, el gráfico: los residuos contra la variable sospechosa (o contra los valores ajustados). Un abanico, un embudo o un salto de dispersión son la señal. Las pruebas cuantifican esa impresión.

*Diagrama: **Los residuos de los hogares.** A la izquierda, el residuo contra el ingreso: la banda se abre hacia la derecha. A la derecha, su valor absoluto con la recta de Glejser, de pendiente $0{,}001238$ por peso de ingreso (estadístico $t=13{,}5$): el residuo típico crece con el ingreso.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html#05-diagrama-3))

### Goldfeld-Quandt

Si la varianza depende de una variable $z$ (aquí el ingreso), se ordenan las observaciones por $z$, se quita una fracción central (para separar los dos extremos), y se estima la regresión en el grupo bajo y en el alto, con $n_1$ observaciones cada uno. Si los errores son normales y homocedásticos, $\text{SCR}_j/\sigma^2\sim\chi^2_{n_1-k}$ en cada grupo (la suma de cuadrados de los residuos, *residual sum of squares*, SCR), y los dos grupos son independientes: el cociente $F=\text{SCR}_{\text{alto}}/\text{SCR}_{\text{bajo}}$ tiene distribución $F_{n_1-k,\,n_1-k}$. Se rechaza si $F$ es grande. Con los hogares (240 de cada lado y 120 del centro fuera) las sumas de cuadrados son $2\,602{,}0$ y $12\,941{,}1$: $F=4{,}97$ con 237 y 237 grados de libertad, $p=3\cdot10^{-32}$. (Como el ingreso se redondea a decenas hay empates, y según cómo se ordenen los empates en el corte la tercera cifra de $F$ cambia: $4{,}974$ o $4{,}977$. Con las mitades completas, sin quitar el centro, sale $3{,}99$.)

*Diagrama: **Goldfeld-Quandt con los hogares.** Los 600 hogares ordenados por ingreso: los 240 de menor ingreso (hasta 1 730 pesos), los 120 del centro que se quitan y los 240 de mayor ingreso (desde 2 300). Cada grupo tiene su propia regresión; las sumas de cuadrados son $2\,602{,}0$ y $12\,941{,}1$ y su cociente $F=4{,}97$.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html#05-diagrama-4))

La prueba exige saber **cuál** variable ordena la varianza y que el abanico sea monótono. Si la varianza decrece con $z$ (el aprendizaje), hay que invertir el cociente.

### Breusch-Pagan

Breusch y Pagan modelan la varianza como función de variables $z_i$ (que pueden ser parte o todas las de $X$): $\sigma_i^2=h(\gamma_0+z_i^\top\gamma)$, con $h$ derivable y la hipótesis nula $\gamma=0$ (varianza constante, $\sigma^2=h(\gamma_0)$). No hace falta conocer $h$.

**Teorema 5.3** (Breusch-Pagan como nR²). Sea $e_i$ el residuo de MCO y $R^2$ el coeficiente de determinación de la regresión auxiliar de $e_i^2$ sobre una constante y $z_i$ ($q$ variables en $z$). Con errores normales, el estadístico del multiplicador de Lagrange de $H_0\colon\gamma=0$ es $LM=\tfrac12\,\text{SCE}$ (la suma de cuadrados explicada, *explained sum of squares*) de la regresión de $g_i=e_i^2/\hat\sigma^2-1$ sobre $(1,z_i)$, con $\hat\sigma^2=\text{SCR}/n$. La versión de Koenker, válida sin suponer normalidad, es

$$
LM=n\,R^2\ \xrightarrow{d}\ \chi^2_q\quad\text{bajo }H_0.\tag{5.3}
$$

**Demostración · [Teorema 5.3](https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html#eco05-bp).** **Forma LM con errores normales.** Con $\varepsilon_i\sim N(0,\sigma_i^2)$ independientes, la log-verosimilitud es $\ell=-\tfrac12\sum\log\sigma_i^2-\tfrac12\sum\varepsilon_i^2/\sigma_i^2$. Sea $\tilde z_i=(1,z_i^\top)^\top$. Como $\partial\sigma_i^2/\partial\tilde\gamma=h'\,\tilde z_i$, el puntaje respecto de $\tilde\gamma$ es $\tfrac12\sum(\varepsilon_i^2/\sigma_i^4-1/\sigma_i^2)\,h'\,\tilde z_i$. Evaluado en la hipótesis nula (donde todas las varianzas valen $\sigma^2=h(\gamma_0)$, con los estimadores de máxima verosimilitud restringidos $\hat\beta$ de MCO y $\hat\sigma^2=\text{SCR}/n$), queda $s=\dfrac{h'}{2\hat\sigma^2}\sum g_i\tilde z_i$, con $g_i=e_i^2/\hat\sigma^2-1$. Cada observación normal aporta a la información por una varianza la cantidad $\tfrac12(\partial\sigma_i^2/\partial\tilde\gamma)(\partial\sigma_i^2/\partial\tilde\gamma)^\top/\sigma^4$, y la información cruzada con $\beta$ es cero bajo normalidad; así la información de $\tilde\gamma$ es $\mathcal I=\tfrac12(h'/\hat\sigma^2)^2\sum\tilde z_i\tilde z_i^\top$. El estadístico LM es $s^\top\mathcal I^{-1}s=\tfrac12\bigl(\sum g_i\tilde z_i\bigr)^\top\bigl(\sum\tilde z_i\tilde z_i^\top\bigr)^{-1}\bigl(\sum g_i\tilde z_i\bigr)$: $h'$ se cancela (la prueba no depende de la forma de $h$) y lo que queda es $\tfrac12\,g^\top\tilde Z(\tilde Z^\top\tilde Z)^{-1}\tilde Z^\top g=\tfrac12\text{SCE}$ de la regresión de $g$ sobre $\tilde Z$. **Versión de Koenker.** El factor $\tfrac12$ es $1/\operatorname{Var}(g_i)$ cuando los errores son normales ($\operatorname{Var}(\varepsilon^2)=2\sigma^4$). Si no lo son, se reemplaza por el inverso de la varianza muestral de $g$, $\bigl(\tfrac1n\sum g_i^2\bigr)^{-1}$ (la media de $g$ es cero porque $\sum e_i^2=n\hat\sigma^2$). Queda $LM=\text{SCE}\big/\bigl(\tfrac1n\text{STC}\bigr)=n\,\text{SCE}/\text{STC}=nR^2$, con la suma total de cuadrados (*total sum of squares*, STC) de la regresión, porque $g_i$ es una transformación afín de $e_i^2$ y el $R^2$ no cambia. La distribución $\chi^2_q$ es la asintótica de un LM con $q$ restricciones ($\gamma=0$). $\blacksquare$

∎

Con los hogares, $z=$ (ingreso, personas) y la regresión auxiliar de $e^2$ da $R^2=0{,}2279$: $LM=600\cdot0{,}2279=136{,}74$, contra $5{,}99$ del $\chi^2_2$ al 5 %, valor $p=2\cdot10^{-30}$. Los coeficientes de la auxiliar dicen **quién** mueve la varianza: ingreso ($0{,}0237$, $t=12{,}85$) sí; personas ($-0{,}337$, $t=-0{,}21$) no. La versión original de Breusch-Pagan, con el factor $\tfrac12$, da aquí $393{,}0$: más alta porque supone que $e^2$ tiene la dispersión de una normal con varianza constante y con varianza que crece esa dispersión es mucho mayor. La de Koenker es la que calculan `statsmodels` (`het_breuschpagan`) y R (`lmtest::bptest`, con `studentize=TRUE`).

### Glejser

Glejser (1969) regresa el valor absoluto del residuo sobre las variables sospechosas. Se apoya en que, para un error normal, $E|\varepsilon_i|=\sigma_i\sqrt{2/\pi}$: si $|e_i|$ crece con $x_i$, también $\sigma_i$. Con los hogares, $|e_i|=1{,}097+0{,}001238\cdot\text{ingreso}_i$, con $t=13{,}5$ y $R^2=0{,}234$ (la forma $\sqrt{\text{ingreso}}$ da $t=12{,}6$ y $1/\text{ingreso}$ da $t=-7{,}9$). Es una prueba aproximada, pero tiene dos virtudes: **se ve** (es la recta de la figura) y entrega una estimación de la desviación, $\hat\sigma_i\approx\sqrt{\pi/2}\,(1{,}097+0{,}001238\,x_i)$, que sirve para ponderar.

### White

Breusch-Pagan apuesta a qué variables mueven la varianza. White (1980) no apuesta: contrasta la hipótesis más amplia de que $\sigma_i^2$ no depende de nada que tenga que ver con $X$, regresando $e_i^2$ sobre los regresores, sus cuadrados y sus productos cruzados, y calcula también $LM=nR^2\sim\chi^2_q$. El motivo es que el sándwich de [(5.1)](https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html#eq:eco05-var) se aparta de la fórmula clásica justamente cuando $\operatorname{Cov}(\sigma_i^2,\,x_{ik}x_{il})\ne0$ para algún par de regresores: los cuadrados y cruces son los términos que importan. Con ingreso y personas la auxiliar lleva cinco regresores (ingreso, personas, ingreso², personas², ingreso·personas): $R^2=0{,}2524$ y $LM=151{,}42$ contra $11{,}07$ de $\chi^2_5$ ($p=7\cdot10^{-31}$). El precio es perder grados de libertad con muchos regresores (con $k$ regresores sin contar la constante, la auxiliar lleva $k(k+3)/2$ columnas sin la constante) y que también rechaza cuando el modelo está mal especificado.

*Diagrama: **Breusch-Pagan y White, paso a paso.** Los dos siguen el mismo esqueleto: MCO, cuadrado del residuo, regresión auxiliar, $LM=nR^2$ y comparación con la $\chi^2$. Con los 600 hogares: Breusch-Pagan, $R^2=0{,}2279$ y $LM=136{,}74$ (2 grados de libertad, crítico $5{,}99$); White, $R^2=0{,}2524$ y $LM=151{,}42$ (5 grados de libertad, crítico $11{,}07$). Las dos rechazan con valores $p$ del orden de $10^{-30}$.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html#05-diagrama-5))

| prueba | qué supone | hogares | valor $p$ |
|---|---|---|---|
| Goldfeld-Quandt | varianza ordenada por una variable, errores normales | $F=4{,}97$ | ${3}{\cdot}{10^{-32}}$ |
| Breusch-Pagan (Koenker) | varianza ligada a $z$ (ingreso, personas) | $LM=136{,}74$ | ${2}{\cdot}{10^{-30}}$ |
| Glejser | $E\lvert e\rvert$ lineal en $z$ | $t=13{,}5$ | ${2}{\cdot}{10^{-36}}$ |
| White | ninguna forma; regresa $e^2$ sobre cuadrados y cruces | $LM=151{,}42$ | ${7}{\cdot}{10^{-31}}$ |

## Mínimos cuadrados ponderados

Si se conoce **cómo** crece la varianza, se puede hacer algo mejor que corregir el error estándar: estimar con más cuidado a quien tiene menos ruido.

**Teorema 5.4** (MCP como MCG con Ω diagonal). Sea $y=X\beta+\varepsilon$ con $\operatorname{Var}(\varepsilon)=\sigma^2\Omega$, $\Omega=\operatorname{diag}(k_1,\dots,k_n)$ y $k_i>0$ conocidos. El estimador de **mínimos cuadrados ponderados** (*weighted least squares*, MCP)

$$
\tilde\beta=(X^\top WX)^{-1}X^\top Wy,\qquad W=\Omega^{-1}=\operatorname{diag}(1/k_i),\tag{5.4}
$$

(1) minimiza $\sum_i(y_i-x_i^\top\beta)^2/k_i$; (2) es MCO sobre los datos transformados $y_i/\sqrt{k_i}$, $x_i/\sqrt{k_i}$; (3) es el mejor estimador lineal insesgado, con $\operatorname{Var}(\tilde\beta)=\sigma^2(X^\top WX)^{-1}$.

**Demostración · [Teorema 5.4](https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html#eco05-mcp).** Sea $P=\operatorname{diag}(1/\sqrt{k_i})$, de modo que $P^\top P=W=\Omega^{-1}$. Con $y^*=Py$, $X^*=PX$ y $\varepsilon^*=P\varepsilon$ se tiene $y^*=X^*\beta+\varepsilon^*$ y $\operatorname{Var}(\varepsilon^*)=\sigma^2P\Omega P^\top=\sigma^2I$: el modelo transformado es esférico. (2) MCO sobre él es $(X^{*\top}X^*)^{-1}X^{*\top}y^*=(X^\top P^\top PX)^{-1}X^\top P^\top Py=(X^\top WX)^{-1}X^\top Wy=\tilde\beta$. (1) La suma de cuadrados de $y^*-X^*\beta$ es $\sum(y_i-x_i^\top\beta)^2/k_i$, de modo que MCO transformado y esa suma se minimizan en el mismo punto. (3) Un estimador lineal e insesgado de $\beta$ en función de $y$ lo es también en función de $y^*=Py$, porque $P$ es invertible, y al revés. Las dos clases coinciden, y por Gauss-Markov ([Modelos lineales](https://aaramirez.github.io/mate-modelos-lineales/04-gauss-markov.html)) en el modelo esférico transformado MCO tiene varianza mínima, $\sigma^2(X^{*\top}X^*)^{-1}=\sigma^2(X^\top WX)^{-1}$. $\blacksquare$

∎

Es el teorema de Aitken del cap. 4 con una $\Omega$ que se escribe sin matrices: cada observación se pesa con el inverso de su varianza relativa. Los hogares tienen $k_i=\text{ingreso}_i^2$ (la varianza crece con el cuadrado del ingreso), así que el peso es $1/\text{ingreso}^2$: un hogar de 1 000 pesos de ingreso informa cuatro veces más que uno de 2 000. El resultado es $\tilde\beta_1=0{,}003086$ con error estándar $0{,}000209$ (contra el $0{,}000161$ ingenuo de MCO y el $0{,}000295$ robusto) y $\tilde\beta_2=2{,}609$ con $0{,}103$ (contra $0{,}141$). La estimación apenas se mueve; lo que cambia es la **precisión**.

*Diagrama: **Antes y después de ponderar.** Arriba, el residuo contra el ingreso, con forma de abanico (a la izquierda, un modelo simulado con la desviación exactamente $0{,}0016\cdot\text{ingreso}$; a la derecha, los hogares). Abajo, el residuo dividido entre el ingreso: en lo simulado queda parejo; en los hogares la dispersión ya no crece pero baja un poco (desviaciones $0{,}00325$, $0{,}00211$ y $0{,}00181$ por tercil), porque la regresión omite región y zona de residencia, que agregan una varianza que no depende del ingreso.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html#05-diagrama-6))

Hay una lección en esa figura. La varianza de los hogares no es exactamente $\sigma^2\,\text{ingreso}^2$: es $a+b\,\text{ingreso}^2$, con una parte constante que viene de lo omitido. Si se estima la forma con $\log e_i^2$ sobre $\log\text{ingreso}_i$, el exponente que sale es $0{,}93$ (error estándar $0{,}16$), no $2$. MCP con pesos $1/\text{ingreso}$ da $0{,}003017$ con error estándar $0{,}000173$ (robusto: $0{,}000214$); con $1/\text{ingreso}^2$, $0{,}000209$ (robusto: $0{,}000255$); con $1/\text{ingreso}^3$, $0{,}003155$ con $0{,}000273$ (robusto: $0{,}000507$). Los pesos equivocados **no sesgan** (el estimador sigue siendo insesgado porque $P\varepsilon$ conserva media cero) pero hacen que la fórmula ingenua deje de decir la verdad: con $1/\text{ingreso}^3$ promete un error estándar poco más de la mitad del real. Por eso, cuando la forma de la varianza es una hipótesis y no un hecho, **se pondera y además se informa el error estándar robusto**.

Cuando $k_i$ no se conoce, se estima: es el procedimiento de **MCG factibles** del cap. 4, con una forma paramétrica como $\sigma_i^2\propto\text{ingreso}_i^{\,\delta}$ y $\hat\delta$ de la regresión de $\log e_i^2$. Con $\hat\delta=0{,}925$ se obtiene $0{,}003013$ y error estándar $0{,}000172$. Para datos agregados la forma sí se conoce: un grupo de $n_g$ personas tiene varianza $\sigma^2/n_g$, y el peso natural es $n_g$ (en la encuesta, las regiones tienen 193, 227 y 180 hogares y pesarían distinto en un promedio por región).

> **Laboratorio interactivo: Mínimos cuadrados ponderados: elige los pesos y mira la recta y su error estándar**
>
> Fijas qué tan rápido crece la desviación verdadera (κ) y eliges el exponente $a$ de los pesos $1/\text{ingreso}^a$. El laboratorio dibuja la recta de MCO, la ponderada y la verdadera, y una curva con la dispersión real de la pendiente (en 300 muestras) y el error estándar que anuncia la fórmula para cada $a$ de 0 a 3. ¿Dónde está el mínimo? ¿En qué $a$ el error que anuncia la fórmula deja de ser fiel? ¿Cuánto vale la ganancia de varianza con los pesos correctos frente a MCO?
>
> Con varianza proporcional a ingreso^2κ los pesos que más precisión dan son w = 1/ingreso^2κ, es decir a = 2κ. La curva se calcula con 300 muestras con los mismos ingresos (n = 100, semilla visible en la lectura). Si los pesos son otros, la fórmula ingenua del error estándar deja de ser fiel.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html#05-lab-2

En una simulación con 10 000 muestras y $\sigma_i=0{,}0016\cdot\text{ingreso}_i$ conocida (semilla 2026), MCO tiene desviación real $0{,}000251$ en el coeficiente del ingreso; MCP con los pesos correctos, $0{,}000134$. La varianza se divide entre $3{,}5$. Y los errores estándar anunciados: el ingenuo de MCO promedia $0{,}000130$ (la mitad de la dispersión real) y su intervalo cubre el 68,7 % de las veces; el de MCP promedia $0{,}000135$ y cubre el 95,3 %.

## Errores estándar robustos de White

Hay otro camino cuando no se conoce la forma de la varianza o no se quiere apostar: aceptar MCO y corregir **solo el error estándar**. Es la idea de White (1980).

La fórmula [(5.1)](https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html#eq:eco05-var) tiene una parte que se conoce, $(X^\top X)^{-1}$, el «pan», y un relleno desconocido, $\sum\sigma_i^2x_ix_i^\top$. Para estimar el relleno no hace falta estimar $n$ varianzas (imposible: hay una observación por hogar). Basta estimar **la suma**, y para eso $e_i^2$ sirve: es un mal estimador de $\sigma_i^2$ observación por observación, pero promediado con los pesos $x_ix_i^\top$ converge.

**Definición 5.5** (estimador sándwich de White (HC0)). El **estimador sándwich** (*sandwich estimator*) robusto a heterocedasticidad (*heteroskedasticity-consistent*, HC0) de la covarianza de $\hat\beta$ es

$$
\widehat V_{HC0}=(X^\top X)^{-1}\Bigl(\sum_{i=1}^ne_i^2\,x_ix_i^\top\Bigr)(X^\top X)^{-1}=(X^\top X)^{-1}X^\top\operatorname{diag}(e_i^2)X(X^\top X)^{-1},\tag{5.5}
$$

y el error estándar de $\hat\beta_j$ es la raíz del elemento $(j,j)$.

**Teorema 5.6** (consistencia del sándwich (se enuncia, con la idea)). Si las observaciones son independientes, $E\varepsilon_i^2=\sigma_i^2$ y existen momentos de orden $4+\delta$ de $\varepsilon_i$ y de $x_i$ (acotados uniformemente), con $\tfrac1nX^\top X\to Q$ definida positiva y $\tfrac1n\sum\sigma_i^2x_ix_i^\top\to\Lambda$, entonces

$$
n\,\widehat V_{HC0}\ \xrightarrow{p}\ Q^{-1}\Lambda\,Q^{-1}=\text{la varianza asintótica de }\sqrt n(\hat\beta-\beta).
$$

*Idea de la demostración.* Dos pasos. Primero, $\tfrac1n\sum\varepsilon_i^2x_ix_i^\top-\tfrac1n\sum\sigma_i^2x_ix_i^\top\to0$ por una ley de los grandes números para variables independientes que no tienen la misma distribución ([Probabilidades avanzadas](https://aaramirez.github.io/mate-probabilidades-avanzadas/07-leyes-de-los-grandes-numeros.html)). Segundo, $e_i=\varepsilon_i-x_i^\top(\hat\beta-\beta)$ y $\hat\beta-\beta\to0$ en probabilidad, de modo que $e_i^2=\varepsilon_i^2-2\varepsilon_ix_i^\top(\hat\beta-\beta)+(x_i^\top(\hat\beta-\beta))^2$ difiere de $\varepsilon_i^2$ en términos cuyo promedio, ponderado con $x_ix_i^\top$, se va a cero por los momentos acotados. La parte técnica está en White (1980).

El nombre viene de la forma de [(5.5)](https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html#eq:eco05-hc0): dos rebanadas de pan iguales, y el relleno en medio. Con MCO y varianza constante el relleno sería $s^2X^\top X$ y el sándwich se reduciría a $s^2(X^\top X)^{-1}$.

*Diagrama: **El sándwich armado con los 600 hogares.** Cada matriz es de 3 por 3 (constante, ingreso, personas) y el color más fuerte marca las entradas mayores en relación con la diagonal. El pan, $(X^\top X)^{-1}$, vale $8{,}69\cdot10^{-10}$ en la posición del ingreso; el relleno, $\sum e_i^2x_ix_i^\top$, $3{,}61\cdot10^{11}$. Pan por relleno por pan da la varianza $8{,}38\cdot10^{-8}$ del coeficiente del ingreso (error estándar $0{,}0002894$) contra $2{,}59\cdot10^{-8}$ ($0{,}0001608$) de la fórmula ingenua.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html#05-diagrama-7))

### HC1, HC2 y HC3: correcciones por apalancamiento

$e_i^2$ subestima $\varepsilon_i^2$ porque MCO ajusta la recta a esos mismos datos. Con $P_X=X(X^\top X)^{-1}X^\top$ (la matriz sombrero del [cap. 2](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html)), el **apalancamiento** (*leverage*) de la observación $i$ es $h_{ii}=x_i^\top(X^\top X)^{-1}x_i$, el elemento $i$ de la diagonal de $P_X$. Satisface $0\le h_{ii}\le1$ y $\sum h_{ii}=k$, de modo que su promedio es $k/n$ (en los hogares, $0{,}005$; el máximo es $0{,}044$ en el hogar de 9 500 pesos). Un dato con $h_{ii}$ alto arrastra la recta hacia sí y su residuo sale chico.

**Proposición 5.7** (HC2 es insesgado bajo homocedasticidad). Si $\operatorname{Var}(\varepsilon)=\sigma^2I$, entonces $\operatorname{Var}(e_i)=\sigma^2(1-h_{ii})$, y el estimador con $e_i^2/(1-h_{ii})$ en lugar de $e_i^2$ (HC2) tiene esperanza exactamente $\sigma^2(X^\top X)^{-1}$.

**Demostración · [Proposición 5.7](https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html#eco05-hc2).** Con $M=I-P_X$ simétrica e idempotente, $e=My=M\varepsilon$ (porque $MX=0$). Luego $\operatorname{Var}(e)=\sigma^2MM^\top=\sigma^2M$ y $\operatorname{Var}(e_i)=\sigma^2M_{ii}=\sigma^2(1-h_{ii})$; como $E e_i=0$, $E\,e_i^2=\sigma^2(1-h_{ii})$. Entonces $E\bigl[\sum e_i^2x_ix_i^\top/(1-h_{ii})\bigr]=\sigma^2\sum x_ix_i^\top=\sigma^2X^\top X$, y multiplicando por el pan a ambos lados queda $\sigma^2(X^\top X)^{-1}$. $\blacksquare$

∎

Las variantes son, entonces, factores que multiplican $e_i^2$ en el relleno:

| variante | factor sobre $e_i^2$ | idea |
|---|---|---|
| HC0 | $1$ | White original; consistente |
| HC1 | $n/(n-k)$ | corrección de grados de libertad (la que usa Stata con `robust`) |
| HC2 | $1/(1-h_{ii})$ | insesgado con varianza constante |
| HC3 | $1/(1-h_{ii})^2$ | aproxima el *jackknife* (remuestreo que deja una observación fuera cada vez); la más prudente en muestras chicas |

**Proposición 5.8** (HC3 y el residuo que deja uno fuera). Sea $\hat\beta_{(i)}$ el estimador de MCO calculado sin la observación $i$. Entonces $y_i-x_i^\top\hat\beta_{(i)}=e_i/(1-h_{ii})$.

**Demostración · [Proposición 5.8](https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html#eco05-hc3).** Por la fórmula de Sherman-Morrison, $(X^\top X-x_ix_i^\top)^{-1}=(X^\top X)^{-1}+\dfrac{(X^\top X)^{-1}x_ix_i^\top(X^\top X)^{-1}}{1-h_{ii}}$. Además $X_{(i)}^\top y_{(i)}=X^\top y-x_iy_i$. Entonces $\hat\beta_{(i)}=\hat\beta-(X^\top X)^{-1}x_iy_i+\dfrac{(X^\top X)^{-1}x_i\,(x_i^\top\hat\beta-h_{ii}y_i)}{1-h_{ii}}=\hat\beta-\dfrac{(X^\top X)^{-1}x_i\,e_i}{1-h_{ii}}$ (se agrupan los términos en $y_i$ y se usa $e_i=y_i-x_i^\top\hat\beta$). Multiplicando por $x_i^\top$ y restando de $y_i$: $y_i-x_i^\top\hat\beta_{(i)}=e_i+\dfrac{h_{ii}e_i}{1-h_{ii}}=\dfrac{e_i}{1-h_{ii}}$. $\blacksquare$

∎

HC3 usa ese error de predicción «fuera de muestra» al cuadrado, $e_i^2/(1-h_{ii})^2$, que es lo que haría un remuestreo jackknife. Con los hogares, $h_{ii}$ nunca pasa de $0{,}044$, así que los factores máximos son $1{,}005$ (HC1), $1{,}046$ (HC2) y $1{,}094$ (HC3) y las cuatro variantes dan casi lo mismo.

*Diagrama: **Apalancamiento y las cuatro correcciones.** A la izquierda, $h_{ii}$ de cada hogar contra su ingreso: el promedio es $0{,}005$ y los hogares de ingreso muy alto, escasos y lejos de la media, tienen el mayor apalancamiento ($0{,}044$ el máximo). A la derecha, los factores de HC1, HC2 y HC3 contra $h$: crecen despacio al principio y deprisa después; en esta encuesta no pasan del $9{,}4\,\%$ de HC3.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html#05-diagrama-8))

> **Laboratorio interactivo: El estimador sándwich armado paso a paso: pan, relleno y pan**
>
> Con los hogares reales (8, 20, 60, 200 o las 600 filas, o una muestra distinta con semilla), recorres cinco pasos: la regresión, los residuos con su apalancamiento, el pan $(X^\top X)^{-1}$, el relleno $\sum e_i^2x_ix_i^\top$ con la corrección HC0 a HC3 que elijas, y el sándwich con el error estándar robusto al lado del ingenuo. Los puntos de la nube crecen con $e^2$, que es lo que cada hogar aporta al relleno. ¿Cuántas veces es el robusto el ingenuo? ¿Qué pasa con HC3 frente a HC0 cuando solo hay 8 hogares? ¿Y con las 600?
>
> Modelo: gasto = b0 + b1·ingreso + b2·personas con los hogares reales de la encuesta. Pan = (X′X)⁻¹. Relleno = Σ wᵢ eᵢ² xᵢxᵢ′ con wᵢ = 1 (HC0) o la corrección elegida. Sándwich = pan · relleno · pan. Con las 600 filas se reproducen los errores estándar del texto.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html#05-lab-3

Con todos los hogares: error estándar del ingreso $0{,}0001608$ (ingenuo), $0{,}0002894$ (HC0), $0{,}0002901$ (HC1), $0{,}0002923$ (HC2) y $0{,}0002952$ (HC3); el de personas pasa de $0{,}1408$ a $0{,}1448$ (HC3). El estadístico $t$ del ingreso baja de $18{,}8$ a $10{,}2$: sigue siendo muy significativo, pero el intervalo del 95 % pasa de $[0{,}00270;\,0{,}00333]$ a $[0{,}00244;\,0{,}00360]$, $1{,}8$ veces más ancho. Una conclusión estadística no cambió; **la precisión que se declara, sí**.

> **Laboratorio interactivo: Juego de detección: mira cinco gráficos de residuos, predice cuáles son heterocedásticos y compruébalo con las pruebas de White y de Goldfeld-Quandt**
>
> Cada ronda baraja cinco regresiones simples de 80 observaciones, con la varianza constante, creciente, decreciente, con un salto y una curva mal ajustada con una recta. Antes de comprobar, marcas cuáles crees heterocedásticas. Al comprobar, el laboratorio muestra qué generó cada panel y los valores p de White y de Goldfeld-Quandt. ¿Cuál es el caso más difícil de ver a ojo? ¿Qué pasa con Goldfeld-Quandt cuando el abanico se cierra? ¿Por qué White rechaza con la curva?
>
> Cinco regresiones simples, cada una con 80 observaciones, y el gráfico de sus residuos contra x. Marca las que creas heterocedásticas y pulsa «Comprobar»: verás qué las generó y lo que dicen las pruebas de White y de Goldfeld-Quandt. Cada ronda baraja cinco casos distintos.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html#05-lab-4

## Qué hacer en la práctica: robustos siempre, ponderar cuando se conoce la forma

Las pruebas de este capítulo suelen rechazar con muestras grandes aun cuando la heterocedasticidad sea mínima y casi no cambie nada, y con muestras chicas tienen poca potencia. Si se decide el error estándar según lo que digan, se arrastran los problemas de los contrastes previos. La regla que se usa hoy es más sencilla:

1. **Siempre errores estándar robustos** en corte transversal. Si no hay heterocedasticidad, el robusto casi no se aparta del ingenuo; si la hay, protege. Con $n$ chico (menos de unos 250) y datos con apalancamiento desigual, HC3.
2. **Mirar los residuos igual**, por si el abanico es el síntoma de una forma funcional equivocada: probar logaritmos y RESET ([cap. 3](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html)).
3. **Ponderar** cuando la forma se conoce (agregación, escala con regla clara) o se estima con confianza, **y reportar además el error estándar robusto** del MCP por si los pesos no son exactos.
4. **Si hay tiempo o grupos, la heterocedasticidad es el menor de los problemas**: los errores correlacionados necesitan Newey-West ([cap. 6](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html)) o errores agrupados ([cap. 12](https://aaramirez.github.io/mate-econometria/12-datos-de-panel.html)).

*Diagrama: **El error estándar del coeficiente del ingreso, según el método.** El ingenuo ($0{,}000161$) casi no llega a la mitad de los cuatro robustos de MCO ($0{,}000289$ a $0{,}000295$); MCP con pesos $1/\text{ingreso}^2$ baja a $0{,}000209$ con la fórmula ingenua y a $0{,}000255$ con HC3. Ponderar gana precisión; reportar el robusto del ponderado resta una parte de esa ganancia que la forma exacta de los pesos no garantizaba.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html#05-diagrama-9))

*Diagrama: **Qué error estándar usar.** Se estima por MCO y se mira si hay series de tiempo o grupos (cap. 6 y cap. 12). Si no, se pregunta si los residuos muestran varianza desigual (gráfico, prueba BP de Breusch-Pagan o de White); si no la muestran, vale el ingenuo. Si la muestran, antes de ponderar se descarta una forma funcional equivocada; después, se pondera con más errores robustos si se conoce cómo crece la varianza y se usa MCO con HC3 si no.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html#05-diagrama-10))

### Práctica (en la terminal): Prueba la heterocedasticidad de los hogares y reestima con errores robustos (Python)

Vas a estimar el gasto en café contra el ingreso y las personas con `statsmodels`, aplicar las pruebas de Breusch-Pagan, White y Goldfeld-Quandt, comparar los errores estándar ingenuo, HC0 a HC3 y de mínimos cuadrados ponderados y ver qué cambia en la conclusión. Trabaja en la carpeta `econometria` del [cap. 1](https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html), con el entorno activado; si llegas directo, crea la carpeta y el entorno como dice el cap. 1 y descarga `eco.py`.

```
# Windows
cd $HOME\econometria
.venv\Scripts\activate
curl.exe -O https://aaramirez.github.io/mate-econometria/datos/eco.py

# macOS y Linux
cd ~/econometria
source .venv/bin/activate
curl -O https://aaramirez.github.io/mate-econometria/datos/eco.py
```

1. Guarda este programa como `heterocedasticidad.py`.

```
"""Cap. 5: pruebas de heterocedasticidad y errores estándar robustos con la encuesta de hogares.
Uso: python heterocedasticidad.py   (en la carpeta econometria, con el entorno activado; escribe heterocedasticidad.png)"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.stats.diagnostic import het_breuschpagan, het_goldfeldquandt, het_white

from eco import hogares

h = hogares()                                    # 600 hogares: gasto, ingreso, personas, region, urbano
mco = smf.ols("gasto ~ ingreso + personas", h).fit()
print(mco.params.round(6).to_dict())
X = mco.model.exog                               # constante, ingreso y personas
e = mco.resid

# 1. las pruebas (la hipótesis nula es varianza constante)
bp = het_breuschpagan(e, X)
wh = het_white(e, X)
gq = het_goldfeldquandt(h.gasto, X, idx=1, split=0.4, drop=0.2, result_object=False)   # ordena por ingreso y quita el 20 % central
gl = sm.OLS(np.abs(e), sm.add_constant(h.ingreso)).fit()           # Glejser
print(f"Breusch-Pagan  LM = {bp[0]:.2f}  p = {bp[1]:.2g}")
print(f"White          LM = {wh[0]:.2f}  p = {wh[1]:.2g}")
print(f"Goldfeld-Quandt F = {gq[0]:.2f}  p = {gq[1]:.2g}")
print(f"Glejser: |e| sube {gl.params['ingreso']:.6f} por peso de ingreso (t = {gl.tvalues['ingreso']:.1f})")

# 2. los errores estándar del ingreso con cada fórmula
filas = {}
for cov in ["nonrobust", "HC0", "HC1", "HC2", "HC3"]:
    r = smf.ols("gasto ~ ingreso + personas", h).fit(cov_type=cov)
    filas[cov] = [r.params["ingreso"], r.bse["ingreso"], r.bse["personas"]]
tabla = pd.DataFrame(filas, index=["coef. ingreso", "e.e. ingreso", "e.e. personas"]).T
tabla["t del ingreso"] = tabla["coef. ingreso"] / tabla["e.e. ingreso"]
print(tabla.round(6).to_string())
print("cociente robusto HC3 / ingenuo:", round(tabla.loc["HC3", "e.e. ingreso"] / tabla.loc["nonrobust", "e.e. ingreso"], 2))

# 3. mínimos cuadrados ponderados: la varianza crece con el ingreso al cuadrado, así que el peso es 1/ingreso²
for nombre, peso in [("pesos 1/ingreso", 1 / h.ingreso), ("pesos 1/ingreso²", 1 / h.ingreso ** 2)]:
    w = sm.WLS(h.gasto, X, weights=peso).fit()
    w3 = sm.WLS(h.gasto, X, weights=peso).fit(cov_type="HC3")
    print(f"{nombre}: ingreso {w.params.iloc[1]:.6f}  e.e. {w.bse.iloc[1]:.6f}  con HC3 {w3.bse.iloc[1]:.6f}")

# 4. en logaritmos
ml = smf.ols("np.log(gasto) ~ np.log(ingreso) + personas", h).fit()
print(f"en logaritmos: elasticidad {ml.params.iloc[1]:.3f}; Breusch-Pagan p = {het_breuschpagan(ml.resid, ml.model.exog)[1]:.2g}")

fig, ejes = plt.subplots(1, 3, figsize=(15, 4.2))
ejes[0].scatter(h.ingreso, e, s=6, alpha=0.5)
ejes[0].axhline(0, c="gray", lw=0.8)
ejes[0].set_title("residuos contra ingreso")
ejes[1].scatter(h.ingreso, np.abs(e), s=6, alpha=0.5)
ejes[1].plot(h.ingreso.sort_values(), gl.params["const"] + gl.params["ingreso"] * h.ingreso.sort_values(), c="tab:red")
ejes[1].set_title("|residuo| y la recta de Glejser")
ejes[2].barh(list(tabla.index), tabla["e.e. ingreso"], color="tab:blue")
ejes[2].set_title("error estándar del ingreso")
plt.tight_layout()
plt.savefig("heterocedasticidad.png", dpi=120)
plt.show()
```

2. Córrelo:

```
# Windows
python heterocedasticidad.py

# macOS y Linux
python3 heterocedasticidad.py
```

**Qué observar:** que Breusch-Pagan da $LM=136{,}74$ ($p=2\cdot10^{-30}$), White $151{,}42$ ($p=7\cdot10^{-31}$), Goldfeld-Quandt $F=4{,}97$ y Glejser $t=13{,}5$: las cuatro rechazan la varianza constante; que el error estándar del ingreso pasa de $0{,}000161$ (ingenuo) a $0{,}000289$, $0{,}000290$, $0{,}000292$ y $0{,}000295$ con HC0 a HC3, es decir $1{,}84$ veces con HC3, mientras el coeficiente ($0{,}003017$) no cambia; que $t$ baja de $18{,}8$ a $10{,}2$ y la conclusión (el ingreso importa) no cambia; que MCP con $1/\text{ingreso}^2$ da $0{,}003086$ con error estándar $0{,}000209$ ($0{,}000255$ con HC3); y que en logaritmos la elasticidad es $0{,}342$ y Breusch-Pagan todavía rechaza ($p=0{,}0009$).

> **En la práctica.** **Dónde vive esto.** Casi todo trabajo aplicado con datos de corte transversal informa errores estándar robustos de entrada: en Stata es la opción `vce(robust)` (HC1) y la prueba `estat hettest`; en R, `sandwich::vcovHC` con `lmtest::coeftest` y `lmtest::bptest`; en Python, `cov_type="HC3"` en `statsmodels` y `het_breuschpagan`/`het_white` en `statsmodels.stats.diagnostic`. Las empresas de consumo masivo estiman elasticidades de precio por producto o por tienda y los grandes puntos de venta tienen más variabilidad que los pequeños: sin errores robustos, los intervalos de las elasticidades salen demasiado optimistas. Lo mismo vale para la demanda de datos o de planes por tamaño de cuenta en telecomunicaciones. La ponderación aparece cuando los datos son promedios de grupos de distinto tamaño (encuestas por región, cifras por provincia).

## Ejercicios

**Ejercicio 5.1** ★☆☆. Con $n=200$ observaciones, la regresión auxiliar de $e^2$ sobre tres variables $z$ da $R^2=0{,}06$. Calcula el estadístico de Breusch-Pagan de Koenker y decide al 5 % (crítico de la $\chi^2_3$: $7{,}81$).

**Pista.** $LM=nR^2$ y los grados de libertad son el número de variables en $z$, sin contar la constante.

**Solución.** $LM=200\cdot0{,}06=12$, mayor que $7{,}81$: se rechaza la varianza constante ($p=0{,}0074$). Con un $R^2$ de apenas el 6 % la prueba rechaza porque $n$ es grande: la potencia crece con $n$, y por eso un rechazo no dice que la heterocedasticidad sea grave.

**Ejercicio 5.2** ★☆☆. Se hace Goldfeld-Quandt con $n=90$, $k=3$, quitando el 20 % central. El grupo bajo tiene $\text{SCR}=120$ y el alto $\text{SCR}=300$. ¿Cuántos grados de libertad tiene cada suma, cuánto vale $F$ y se rechaza al 5 % (crítico $F_{33,33}=1{,}79$)?

**Pista.** Se quitan 18 observaciones y quedan 72: 36 en cada grupo; los grados de libertad son $36-3$.

**Solución.** Cada grupo tiene $36-3=33$ grados de libertad y $F=300/120=2{,}5>1{,}79$: se rechaza ($p=0{,}005$). La varianza de los hogares de ingreso alto es unas 2,5 veces la de los de ingreso bajo.

**Ejercicio 5.3** ★★☆. En $y_i=\beta x_i+\varepsilon_i$ (sin constante) con $\operatorname{Var}(\varepsilon_i)=\sigma^2x_i^2$, demuestra que MCP con peso $1/x_i^2$ es $\tilde\beta=\tfrac1n\sum y_i/x_i$ con $\operatorname{Var}(\tilde\beta)=\sigma^2/n$, y compara con la varianza de MCO para $x=(1,2,3)$.

**Pista.** Dividir la ecuación entre $x_i$ deja $y_i/x_i=\beta+\varepsilon_i/x_i$. La varianza de MCO es $\sum x_i^2\sigma_i^2/(\sum x_i^2)^2$.

**Solución.** Dividiendo, $y_i/x_i=\beta+u_i$ con $\operatorname{Var}(u_i)=\sigma^2$: el modelo transformado es una constante más ruido blanco, y MCO es el promedio $\tilde\beta=\tfrac1n\sum y_i/x_i$ con varianza $\sigma^2/n$. MCO original: $b=\sum x_iy_i/\sum x_i^2$ con varianza $\sigma^2\sum x_i^4/(\sum x_i^2)^2$. Con $x=(1,2,3)$ resulta $\sigma^2\cdot98/196=0{,}5\sigma^2$ contra $\sigma^2/3=0{,}333\sigma^2$ de MCP: MCO tiene $1{,}5$ veces la varianza.

**Ejercicio 5.4** ★★☆. Con $\hat\beta_1=0{,}003017$ y errores estándar $0{,}0001608$ (ingenuo) y $0{,}0002952$ (HC3), calcula el estadístico $t$ y el intervalo del 95 % ($\pm1{,}96$ errores estándar) con cada uno y di en cuánto se ensancha el intervalo.

**Pista.** $t=\hat\beta_1/\text{e.e.}$; el ancho del intervalo es $2\cdot1{,}96\cdot\text{e.e.}$, así que el cociente de anchos es el cociente de errores estándar.

**Solución.** $t=18{,}76$ con el ingenuo e intervalo $[0{,}002702;\,0{,}003332]$; $t=10{,}22$ con HC3 e intervalo $[0{,}002438;\,0{,}003596]$. El intervalo se ensancha $0{,}0002952/0{,}0001608=1{,}84$ veces. El efecto del ingreso sigue siendo significativo con los dos, pero el ingenuo promete una precisión casi doble de la real.

**Ejercicio 5.5** ★★☆. Con la recta de Glejser $|e|=1{,}097+0{,}001238\,x$ y $E|\varepsilon|=\sigma\sqrt{2/\pi}$, estima la desviación del error para un hogar con ingreso de 1 000 y para otro con 5 000. ¿Cuántas veces mayor es la segunda?

**Pista.** Despeja $\hat\sigma=\sqrt{\pi/2}\,|e|$ y evalúa la recta en cada ingreso.

**Solución.** $\sqrt{\pi/2}=1{,}2533$. Con 1 000: $|e|=2{,}335$ y $\hat\sigma=2{,}93$. Con 5 000: $|e|=7{,}287$ y $\hat\sigma=9{,}13$. La segunda es $3{,}1$ veces la primera, parecida a la razón de las desviaciones por tercil ($7{,}8/3{,}2=2{,}4$ entre ingresos medios de 3 947 y 1 116).

**Ejercicio 5.6** ★★☆. Demuestra que en la regresión simple con $z=x$ el estadístico de Breusch-Pagan es $n\,r^2$, con $r$ la correlación muestral entre $e_i^2$ y $x_i$, y que con White (regresando $e^2$ sobre $x$ y $x^2$) tiene 2 grados de libertad.

**Pista.** En la regresión simple de $v$ sobre $x$, el $R^2$ es el cuadrado de la correlación. La auxiliar de White agrega la columna $x^2$.

**Solución.** En Breusch-Pagan con $z=x$ la auxiliar es $e^2=a+bx+u$, una regresión simple, y su $R^2$ es $r^2$ con $r=\operatorname{corr}(e^2,x)$; así $LM=nr^2\sim\chi^2_1$. En White los regresores de la auxiliar son $x$ y $x^2$ (el cuadrado de la constante se descarta): dos columnas sin la constante, $LM=nR^2\sim\chi^2_2$.

**Ejercicio 5.7** ★★★. Con $x=(1,1,1,1,10)$ y $\sigma_i^2=\sigma^2x_i^2$, demuestra la igualdad [(5.2)](https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html#eq:eco05-cociente) y calcula el cociente entre la varianza real de $\hat\beta_1$ y la que estima la fórmula clásica. ¿Por qué es tan grande?

**Pista.** $\bar x=2{,}8$, así que $d_i^2=3{,}24$ para los cuatro primeros y $51{,}84$ para el último. Usa $\overline{d^2\sigma^2}/(\overline{d^2}\,\bar\sigma^2)$ con $\sigma_i^2\propto x_i^2$.

**Solución.** La igualdad es la identidad $\overline{ab}=\bar a\bar b+\operatorname{Cov}(a,b)$ aplicada a $a=d^2$, $b=\sigma^2$. Con los números: $\overline{d^2}=12{,}96$, $\overline{x^2}=20{,}8$ y $\overline{d^2x^2}=1\,039{,}4$; el cociente es $1\,039{,}4/(12{,}96\cdot20{,}8)=3{,}86$. El dato $x=10$ concentra casi toda la variabilidad de $x$ (apalancamiento) y a la vez es el de mayor varianza, así que la pendiente depende casi solo de él y la fórmula clásica, que promedia la varianza de los cinco, la subestima.

**Ejercicio 5.8** ★★★. Con Python y la semilla 2026 simula 5 000 muestras de $n=30$ con $x_i$ lognormal (media $\log2000$, desviación $0{,}55$, redondeada a decenas y con mínimo 400), $y_i=2+0{,}003x_i+0{,}0016\,x_i\,\varepsilon_i$ y calcula la cobertura del intervalo del 95 % del coeficiente del ingreso con el error estándar ingenuo y con HC0, HC1, HC2 y HC3. Compara con $n=600$ (texto del capítulo).

**Pista.** Usa `np.random.default_rng(2026)`, `sm.OLS(y, X).fit(cov_type=...)` y cuenta cuántas veces $|\hat\beta_1-0{,}003|\le1{,}96\,\text{e.e.}$

**Solución.** Con $n=30$ salen coberturas de $70{,}9\,\%$ (ingenuo), $78{,}8\,\%$ (HC0), $80{,}1\,\%$ (HC1), $84{,}4\,\%$ (HC2) y $89{,}5\,\%$ (HC3). Con muestras chicas y apalancamiento desigual, HC0 se queda corto y cada corrección acerca la cobertura al $95\,\%$; HC3 es la más cercana, aunque tampoco llega. Con $n=600$ las cuatro rondan el $94$-$95\,\%$ y el ingenuo cubre $68{,}7\,\%$. El script es `ej8_cobertura.py`.

## Con la IA

### Prompt para la IA: Revisa mi diagnóstico de heterocedasticidad

```
Te paso una regresión de corte transversal con n, k, la variable dependiente, los regresores, los resultados de Breusch-Pagan (LM y gl), White y Goldfeld-Quandt, los errores estándar ingenuos y HC3 de cada coeficiente, y un gráfico de residuos contra el ingreso. Dime, en orden: si la evidencia de varianza desigual es fuerte o solo es potencia por n grande; qué variable parece ordenar la varianza; si conviene ponderar y con qué pesos; qué conclusiones cambian al pasar a errores robustos; y si el patrón puede ser una forma funcional equivocada en lugar de heterocedasticidad. Si falta un dato para concluir, dime cuál.
```

### Prompt para la IA: Explícame el sándwich con un ejemplo mío

```
Dame un ejemplo con cinco observaciones, una variable y sin constante, en el que calcules a mano el pan, el relleno y el sándwich, y compáralo con la varianza clásica. Después muestra qué pasa si la observación de mayor $x$ tiene el doble de varianza que las demás.
```

## La idea clave

La heterocedasticidad deja intacto el estimador y falsea su precisión: con $\operatorname{Var}(\varepsilon_i)=\sigma_i^2$, MCO sigue insesgado pero su varianza es el sándwich $(X^\top X)^{-1}\bigl(\sum\sigma_i^2x_ix_i^\top\bigr)(X^\top X)^{-1}$ y no $\sigma^2(X^\top X)^{-1}$; en los hogares el error estándar del ingreso es $0{,}000161$ con la fórmula clásica y $0{,}000295$ con HC3, y un intervalo ingenuo del 95 % cubre el $69\,\%$. Se detecta con el gráfico y con pruebas de $LM=nR^2$ (Breusch-Pagan, White), con el cociente de Goldfeld-Quandt o con la regresión de Glejser. Si se conoce la forma, MCP (que es MCG con $\Omega$ diagonal y pesos $1/k_i$) es el mejor estimador lineal insesgado y baja el error estándar a $0{,}000209$; si no, el estimador de White reemplaza $\sigma_i^2$ por $e_i^2$ en el relleno y HC2 y HC3 corrigen por apalancamiento ($h_{ii}$). En la práctica, errores robustos siempre y ponderar cuando la forma se conoce, sin dejar de mirar si el abanico es una forma funcional equivocada.

*La heterocedasticidad no sesga los coeficientes: sesga la medida de su incertidumbre.*

## Pruébate

### Pruébate

- **¿La heterocedasticidad sesga a MCO?**
  Respuesta: No: el estimador sigue siendo insesgado y consistente; lo que falla es la fórmula de su varianza y la eficiencia.
- **¿Qué es el estadístico de Breusch-Pagan de Koenker?**
  Respuesta: $LM=nR^2$ de la regresión de $e^2$ sobre las variables que se suponen ligadas a la varianza, con $\chi^2$ y tantos grados de libertad como variables.
- **¿Qué diferencia a White de Breusch-Pagan?**
  Respuesta: White no supone cuáles variables mueven la varianza: usa los regresores, sus cuadrados y sus productos cruzados.
- **¿Por qué MCP es el mejor estimador cuando se conocen los $k_i$?**
  Respuesta: Porque es MCO sobre datos transformados con errores esféricos, y ahí vale Gauss-Markov (es el teorema de Aitken).
- **¿Qué relleno usa el estimador sándwich?**
  Respuesta: $\sum e_i^2x_ix_i^\top$: el cuadrado de cada residuo en lugar de una varianza común.
- **¿Por qué HC3 divide entre $(1-h_{ii})^2$?**
  Respuesta: Porque $e_i/(1-h_{ii})$ es el error de predicción que deja la observación fuera; es lo que daría un jackknife.
- **¿Qué se hace si los pesos del MCP no son exactos?**
  Respuesta: Se sigue ponderando (no sesga) y se informa además el error estándar robusto.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es el bootstrap salvaje (*wild bootstrap*) y por qué da mejores intervalos que HC3 con muestras muy chicas y heterocedasticidad?
   Pista: busca «wild bootstrap heteroskedasticity Wu Liu Mammen».
2. ¿Qué diferencia hay entre la heterocedasticidad de corte transversal de este capítulo y la heterocedasticidad condicional de un modelo ARCH?
   Pista: busca «ARCH Engle heteroskedasticity conditional» y mira el cap. 13 de Finanzas cuantitativas.
3. ¿Qué es el *bootstrap* de pares y en qué se diferencia del *wild bootstrap* para estimar el error estándar con heterocedasticidad?
   Pista: busca «pairs bootstrap versus wild bootstrap heteroskedasticity».
4. ¿Qué son los errores estándar agrupados (*clustered*) y cuándo hacen falta aunque no haya series de tiempo?
   Pista: busca «cluster-robust standard errors Cameron Miller practitioner's guide».
5. ¿Qué son los errores estándar de Eicker, Huber y White y por qué llevan tres nombres?
   Pista: busca «Eicker Huber White sandwich estimator history».

## Para saber más

### Para saber más

- [Heteroskedasticity-consistent standard errors](https://en.wikipedia.org/wiki/Heteroskedasticity-consistent_standard_errors) · HC0 a HC3, con la fórmula y las referencias, en inglés
- [Breusch–Pagan test](https://en.wikipedia.org/wiki/Breusch%E2%80%93Pagan_test) · la prueba y su relación con la de White, en inglés
- [Prueba de Goldfeld–Quandt](https://en.wikipedia.org/wiki/Goldfeld%E2%80%93Quandt_test) · el cociente de las dos regresiones, en inglés
- [Heterocedasticidad](https://es.wikipedia.org/wiki/Heterocedasticidad) · el concepto, en español
- [Econometrics with R, sección 5.4](https://www.econometrics-with-r.org/5.4-hah.html) · heterocedasticidad y homocedasticidad con ejemplos en R, de libre acceso, en inglés
- [Pruebas de diagnóstico en statsmodels](https://www.statsmodels.org/stable/diagnostic.html) · het_breuschpagan, het_white y het_goldfeldquandt, las funciones de la práctica
- [White (1980), A heteroskedasticity-consistent covariance matrix estimator](https://doi.org/10.2307/1912934) · el artículo original, en inglés
- [Zeileis, Econometric computing with HC and HAC covariance matrix estimators](https://www.jstatsoft.org/article/view/v011i10) · el paquete sandwich de R, con HC0 a HC3, en inglés

---

# Autocorrelación de los errores

*La demanda estática de café del país inventado, estimada con 120 trimestres, da una elasticidad precio de −0,393 con error estándar 0,0254. Pero sus residuos no son ruido: el de un trimestre se parece al anterior (correlación 0,489), el estadístico de Durbin-Watson vale 1,019 (con errores independientes rondaría 2) y la prueba de Breusch-Godfrey rechaza con LM = 28,79 (el estadístico del multiplicador de Lagrange, *Lagrange multiplier*). Este capítulo explica por qué la autocorrelación hace mentir al error estándar (un intervalo ingenuo del 95 % cubre apenas el 66 % si los errores y el regresor tienen memoria de 0,8), deduce la matriz de covarianzas de un error **AR(1)**, la prueba de **Durbin-Watson** con su zona de indecisión, la de **Breusch-Godfrey** como $nR^2$, los estimadores de **Cochrane-Orcutt** y **Prais-Winsten** (con la matriz $P$ completa) y los errores estándar de **Newey-West** (0,0338 con cuatro rezagos). La lección central: aquí la autocorrelación avisa de una dinámica omitida, y Cochrane-Orcutt, que la «corrige», acaba estimando el corto plazo.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html.

El material de Matemática está en proceso de curado: puede tener errores.

El [cap. 5](https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html) trató la primera forma de $\Omega$: varianzas distintas con errores independientes. Aquí viene la segunda, la que domina en series de tiempo: los errores **no son independientes** y cada uno arrastra algo del anterior. La versión estadística, con las ventas de viviendas ordenadas por fecha, está en [Modelos lineales](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html); este capítulo usa la demanda de café del [cap. 2](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html), estimada con los 120 trimestres de 1995 a 2024, $lq_t=\beta_0+\beta_1\,lp_t+\beta_2\,ly_t+\text{trimestres}+\varepsilon_t$, con $lq$, $lp$ y $ly$ los logaritmos del consumo, el precio y el ingreso. Todo es ficticio. MCO (*ordinary least squares*, mínimos cuadrados ordinarios) da $\hat\beta_1=-0{,}3928$ y $\hat\beta_2=0{,}6195$, con $\hat\sigma=0{,}0204$.

> **Imagínalo así.** Un termómetro que se demora. Si el de hoy marca lo que marcó ayer más una pequeña corrección, los errores de lectura se acumulan en rachas: tres días leyendo de más, cuatro de menos. Contar cada lectura como un dato independiente es creer que se tiene más información de la que hay, y los intervalos salen demasiado angostos. Es lo que ocurre con residuos que se parecen al anterior: cada trimestre cuenta como medio dato nuevo, no como uno entero.

## Naturaleza y causas: inercia, variables omitidas y especificación dinámica

**Definición 6.1** (autocorrelación). Hay **autocorrelación** (*autocorrelation*, *serial correlation*) cuando $\operatorname{Cov}(\varepsilon_t,\varepsilon_s)\ne0$ para algún $t\ne s$, es decir, cuando $\operatorname{Var}(\varepsilon\mid X)=\sigma^2\Omega$ con $\Omega$ no diagonal. Es **positiva** si errores vecinos tienen el mismo signo (rachas) y **negativa** si alternan.

Como en el cap. 5, MCO sigue siendo insesgado (con regresores estrictamente exógenos) pero deja de ser eficiente y su error estándar usual es el equivocado. Hay tres causas, y distinguirlas decide el remedio.

- **Inercia.** Muchas variables económicas se mueven despacio: el consumo, el empleo, el producto. Un choque que las desvía de su nivel esperado dura varios períodos, y el error de un trimestre hereda parte del anterior.
- **Variable omitida.** Si algo que importa y que cambia despacio queda fuera (una preferencia, una regulación, la competencia), su efecto pasa al error y el error hereda su persistencia. Una variable omitida con tendencia produce residuos que ondulan alrededor de cero.
- **Especificación dinámica.** Si el consumo de hoy depende de su valor de ayer y el modelo estático lo ignora, el término omitido $\phi\,lq_{t-1}$ va al error, que hereda la persistencia de $lq$. Ahí es una **dinámica omitida**, y es el caso de este capítulo.

También hay causas «de fabricación»: datos suavizados o interpolados, medias móviles o una forma funcional equivocada (una curva ajustada con una recta deja residuos en rachas).

*Diagrama: **Los residuos de la demanda estática.** Los 120 residuos de 1995T1 a 2024T4, con la banda de dos desviaciones estimadas. En azul y rojo, las rachas de cuatro o más trimestres seguidos con el mismo signo. Si los errores fueran independientes se esperarían unos 59 cambios de signo en 119 pasos; hay 45. La autocorrelación del primer rezago es 0,489 y Durbin-Watson, 1,019.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#06-diagrama-1))

*Diagrama: **Cada residuo contra el anterior, y el correlograma.** A la izquierda, $e_t$ contra $e_{t-1}$: la nube sube con pendiente 0,49. A la derecha, las autocorrelaciones de 1 a 12 rezagos con la banda de $\pm1{,}96/\sqrt{120}=\pm0{,}179$: las dos primeras salen de la banda (0,487 y 0,226) y decaen como $0{,}49^h$ (puntos verdes), el patrón de un AR(1).* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#06-diagrama-2))

## Errores AR(1) y su matriz de covarianzas

El esquema más usado es el **autorregresivo de primer orden**, AR(1): $\varepsilon_t=\rho\,\varepsilon_{t-1}+u_t$ con $|\rho|<1$ y $u_t$ ruido blanco de varianza $\sigma_u^2$ ([Series de tiempo](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html)).

**Proposición 6.2** (covarianzas de un error AR(1)). Si $\varepsilon_t=\rho\varepsilon_{t-1}+u_t$, con $u_t$ ruido blanco de varianza $\sigma_u^2$ no correlacionado con $\varepsilon_s$ para $s<t$, y el proceso es estacionario ($|\rho|<1$), entonces

$$
\operatorname{Var}(\varepsilon_t)=\frac{\sigma_u^2}{1-\rho^2},\qquad\operatorname{Cov}(\varepsilon_t,\varepsilon_{t-h})=\rho^{\,h}\,\frac{\sigma_u^2}{1-\rho^2}.\tag{6.1}
$$

Es decir, $\operatorname{Var}(\varepsilon)=\sigma_\varepsilon^2\,\Omega$ con $\Omega_{ij}=\rho^{|i-j|}$ y $\sigma_\varepsilon^2=\sigma_u^2/(1-\rho^2)$.

**Demostración · [Proposición 6.2](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#eco06-ar1).** Por estacionariedad $\operatorname{Var}(\varepsilon_t)=\operatorname{Var}(\varepsilon_{t-1})=\gamma_0$. Tomando varianza en la definición, y como $u_t$ no se correlaciona con $\varepsilon_{t-1}$, $\gamma_0=\rho^2\gamma_0+\sigma_u^2$, de donde $\gamma_0=\sigma_u^2/(1-\rho^2)$. Multiplicando la definición por $\varepsilon_{t-h}$ ($h\ge1$) y tomando esperanza, $\gamma_h=\rho\gamma_{h-1}+E(u_t\varepsilon_{t-h})=\rho\gamma_{h-1}$, porque $u_t$ no se correlaciona con el pasado. Iterando, $\gamma_h=\rho^h\gamma_0$. $\blacksquare$

∎

Dos consecuencias. La memoria se pierde geométricamente: con $\rho=0{,}5$ la correlación a dos pasos es $0{,}25$; con $\rho=0{,}9$ es $0{,}81$ y todavía vale $0{,}59$ a cinco pasos. Y la varianza del error, $\sigma_\varepsilon^2$, es mayor que la de la innovación: con $\sigma_u=0{,}01$ y $\rho=0{,}9$ es $0{,}01^2/0{,}19=5{,}26\cdot10^{-4}$ (desviación $0{,}0229$, 2,3 veces $\sigma_u$).

*Diagrama: **La matriz $\Omega$ de un AR(1).** Correlaciones de seis errores consecutivos, como mapa de calor. Con $\rho=0{,}5$ (izquierda) cada paso corta la correlación a la mitad; con $\rho=0{,}9$ (derecha) casi no cae: $1$, $0{,}90$, $0{,}81$, $0{,}73$, $0{,}66$, $0{,}59$. La matriz es constante a lo largo de cada diagonal: depende solo de la distancia $|i-j|$.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#06-diagrama-3))

### Por qué miente el error estándar

Con regresor $x_t$ también autocorrelacionado (con coeficiente $\rho_x$), la varianza de la pendiente de MCO es, para $n$ grande y aproximadamente,

$$
\operatorname{Var}(\hat\beta_1)\approx\frac{\sigma_\varepsilon^2}{S_{xx}}\cdot\frac{1+\rho\,\rho_x}{1-\rho\,\rho_x},\tag{6.2}
$$

donde $S_{xx}=\sum(x_t-\bar x)^2$. La fórmula clásica estima solo $\sigma_\varepsilon^2/S_{xx}$ y se pierde el factor. La razón: $\operatorname{Var}\bigl(\sum d_t\varepsilon_t\bigr)=\sum_t\sum_sd_td_s\gamma_{|t-s|}$ con $d_t=x_t-\bar x$; si $x$ y $\varepsilon$ ondulan juntos, los productos $d_td_s$ y $\gamma_{|t-s|}$ tienen el mismo signo en muchos pares y se suman, en lugar de cancelarse. Con $\rho=\rho_x=0{,}8$ el factor es $1{,}64/0{,}36=4{,}56$: la desviación real es $2{,}1$ veces la que anuncia la fórmula y el intervalo ingenuo del 95 % cubre solo el $P(|Z|<1{,}96/2{,}13)=64\,\%$ (66 % en la simulación del laboratorio, con $n=100$). Con $\rho=0{,}5$ y $\rho_x=0{,}8$ el factor es $1{,}4/0{,}6=2{,}33$ y la cobertura baja al $80\,\%$.

Si la autocorrelación es positiva y el regresor también, el error estándar ingenuo **se queda corto** (lo normal en economía: casi todo es persistente). Si fueran de signos opuestos, se pasaría.

> **Laboratorio interactivo: Mueve ρ del error AR(1): mira los residuos ondular, el Durbin-Watson alejarse de 2 y la cobertura caer**
>
> Con el deslizador de ρ (de −0,9 a 0,95) y el tamaño de la muestra, el laboratorio simula y = 1 + 2x + u, con x autocorrelacionado en 0,8, y muestra los residuos en el tiempo, su autocorrelación r₁, el Durbin-Watson de la muestra y, con 400 muestras nuevas, el histograma de la pendiente con la curva que anuncia el error estándar ingenuo y la real, y la cobertura del intervalo ingenuo y del de Newey-West. Antes de moverlo, apuesta qué fracción de intervalos del 95 % cubre el valor verdadero con ρ = 0,8. ¿Qué pasa con la cobertura cuando ρ es negativo? ¿Cuánto vale el Durbin-Watson medio comparado con 2(1 − ρ)? ¿Corrige Newey-West del todo?
>
> Modelo: y = 1 + 2·x + u, con x = AR(1) de coeficiente 0,8 (un regresor con memoria, como el precio o el ingreso) y u = AR(1) de coeficiente ρ. La cobertura sale de 400 muestras nuevas; Newey-West usa L = 4 rezagos, el valor del capítulo (la regla 0,75·n^(1/3) da 3,5 con n = 100 y 3,7 con n = 120: se redondea a 4).
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#06-lab-1

## La prueba de Durbin-Watson y su zona de indecisión

Con los residuos de MCO $e_1,\dots,e_n$ en orden temporal, el estadístico de **Durbin-Watson** (*Durbin-Watson statistic*) es

$$
d=\frac{\sum_{t=2}^n(e_t-e_{t-1})^2}{\sum_{t=1}^ne_t^2}.\tag{6.3}
$$

**Proposición 6.3** (Durbin-Watson ≈ 2(1 − ρ̂)). Sea $r_1=\sum_{t=2}^ne_te_{t-1}\big/\sum_{t=1}^ne_t^2$. Entonces $d=2(1-r_1)-\dfrac{e_1^2+e_n^2}{\sum e_t^2}$, de modo que $d\approx2(1-r_1)$ con $0\le d\le4$ en esencia: cerca de 2 no hay autocorrelación, cerca de 0 es positiva y fuerte, cerca de 4 es negativa y fuerte.

**Demostración · [Proposición 6.3](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#eco06-dw).** Se desarrolla el cuadrado: $\sum_{t=2}^n(e_t-e_{t-1})^2=\sum_{t=2}^ne_t^2+\sum_{t=2}^ne_{t-1}^2-2\sum_{t=2}^ne_te_{t-1}$. Pero $\sum_{t=2}^ne_t^2=S-e_1^2$ y $\sum_{t=2}^ne_{t-1}^2=S-e_n^2$, con $S=\sum_{t=1}^ne_t^2$. Entonces el numerador es $2S-e_1^2-e_n^2-2\sum e_te_{t-1}$, y dividiendo entre $S$ sale la fórmula. Como $e_1^2+e_n^2$ es un término de dos datos entre $n$, se pierde con $n$ grande. $\blacksquare$

∎

Con los residuos de la demanda, $r_1=0{,}489$ y $d=1{,}019$, casi exactamente $2(1-0{,}489)=1{,}022$. De ahí la lectura: $\hat\rho\approx1-d/2=0{,}49$.

*Diagrama: **Durbin-Watson contra la autocorrelación estimada.** En 500 muestras simuladas de 100 observaciones con errores AR(1) de $\rho$ entre $-0{,}9$ y $0{,}97$ (semilla 2026), los puntos caen sobre la recta $d=2(1-\hat\rho)$. A la derecha, la lectura: cerca de 2, nada; cerca de 0, autocorrelación positiva; cerca de 4, negativa.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#06-diagrama-4))

### La zona de indecisión

Bajo la nula $\rho=0$ la distribución de $d$ **depende de $X$**: los residuos son $e=M\varepsilon$ con $M=I-X(X^\top X)^{-1}X^\top$, y el $d$ de cada muestra es un cociente de formas cuadráticas cuya distribución depende de los valores propios de $MA$, con $A$ la matriz de diferencias, y esos cambian con los regresores. Por eso no hay una tabla única de valores críticos. Durbin y Watson (1950 y 1951) demostraron que, para cada $n$ y $k$, el $d$ de cualquier $X$ queda **entre dos estadísticos** que no dependen de $X$, de modo que su valor crítico queda entre dos cotas tabuladas, $d_L$ y $d_U$ (se enuncia sin demostración):

- si $d<d_L$ se rechaza $H_0\colon\rho=0$ a favor de $\rho>0$;
- si $d>d_U$ no se rechaza;
- si $d_L\le d\le d_U$, **la prueba no concluye**.

Para autocorrelación negativa se usa $4-d$ en lugar de $d$. Con $n=120$ y $k=6$ parámetros, al 5 %: $d_L=1{,}616$ y $d_U=1{,}790$. La demanda tiene $d=1{,}019$, muy por debajo de $d_L$: se rechaza (con $n=120$ `R` calcula el valor $p$ con una aproximación normal, $3\cdot10^{-8}$, y el exacto es $4\cdot10^{-9}$). La zona de indecisión se estrecha al crecer $n$ y se ensancha con $k$.

*Diagrama: **Las zonas de Durbin-Watson para la demanda.** El eje de 0 a 4 con $d_L=1{,}616$, $d_U=1{,}790$, $4-d_U=2{,}210$ y $4-d_L=2{,}384$, y el $d$ observado, 1,019, en la zona de rechazo. Abajo, cómo se estrecha la zona con $n$ (con $k=6$): de $1{,}23$–$1{,}79$ con 40 observaciones a $1{,}72$–$1{,}82$ con 200.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#06-diagrama-5))

> **Laboratorio interactivo: Zona de indecisión: mira dónde cae el estadístico de Durbin-Watson frente a dL y dU para distintos n y k**
>
> Con los deslizadores de n (de 15 a 200), de k (de 2 a 8) y de la autocorrelación verdadera ρ, y con un deslizador del propio estadístico d (de 0 a 4) que lo mueve a mano, el laboratorio dibuja el eje de 0 a 4 con las zonas de rechazo, de indecisión y de no rechazo, simula una muestra y marca su $d$ (o el que fijes con el deslizador de d, con la zona en que cae), y con 300 muestras muestra qué fracción cae en cada zona. El botón «La demanda del café» fija n = 120, k = 6 y el $d$ de 1,019. ¿Qué fracción cae en la zona de indecisión con n = 20 y ρ = 0,3? ¿Y con n = 200? ¿A partir de qué ρ rechaza casi siempre?
>
> Mueve el deslizador d y mira en qué zona cae el estadístico frente a dL y dU; al cambiar n, k, ρ o la semilla vuelve el d de una muestra simulada. Las cotas dL y dU (5 %) son las exactas con constante, calculadas con el método de Imhof; para n y k que no están en las tablas se usa la tabla más cercana. La simulación usa regresores normales independientes y errores AR(1); mira cuántas veces el resultado cae en la zona de indecisión.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#06-lab-2

La prueba tiene límites que explican por qué existe la siguiente. Exige **regresores no estocásticos o estrictamente exógenos**: si la dependiente rezagada es un regresor, $d$ se sesga hacia 2 y pierde potencia. Solo ve la autocorrelación de **primer orden**. Y tiene la zona de duda.

## La prueba de Breusch-Godfrey

La prueba de **Breusch-Godfrey** (*Breusch-Godfrey test*) no tiene ninguna de esas limitaciones. Contrasta $H_0$: no hay autocorrelación hasta el orden $p$ en el modelo $\varepsilon_t=\rho_1\varepsilon_{t-1}+\dots+\rho_p\varepsilon_{t-p}+u_t$.

**Teorema 6.4** (Breusch-Godfrey como nR² (se enuncia, con la idea)). Sea $R^2$ el coeficiente de determinación de la regresión de $e_t$ sobre los **regresores originales** $x_t$ y los residuos rezagados $e_{t-1},\dots,e_{t-p}$ (con ceros para los que no existen). Bajo $H_0$ y con regresores predeterminados (incluida la dependiente rezagada), el estadístico $LM=nR^2$ tiene distribución asintótica $\chi^2_p$.

*Idea.* Es el contraste del multiplicador de Lagrange: se estima el modelo restringido ($\rho_j=0$, es decir, MCO), y el puntaje respecto de $\rho_j$ evaluado ahí es proporcional a $\sum_te_te_{t-j}$ (la covarianza muestral de los residuos con su rezago $j$). Como en la prueba de Breusch-Pagan del [cap. 5](https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html), la forma cuadrática del puntaje con su matriz de información equivale a $n$ por el $R^2$ de una regresión auxiliar, **y esa regresión debe incluir $X$**: si la dependiente rezagada es regresor, $e_{t-1}$ está correlacionado con $X$, y al dejar $X$ en la auxiliar se mide solo lo que de $e_{t-1}$ los regresores no explican. Con $X$ en la auxiliar la prueba sigue siendo válida. La demostración completa está en Breusch (1978) y Godfrey (1978).

Con la demanda, la auxiliar con un rezago da $R^2=0{,}2399$ y $LM=120\cdot0{,}2399=28{,}79$ contra $3{,}84$ ($p=8\cdot10^{-8}$); el coeficiente de $e_{t-1}$ es $0{,}492$ ($t=5{,}97$), casi la $\hat\rho$ de Durbin-Watson. Con cuatro rezagos $LM=31{,}51$ contra $9{,}49$ ($p=2{,}4\cdot10^{-6}$): como la mayor parte la aporta el primero, subir de 1 a 4 casi no añade.

*Diagrama: **Breusch-Godfrey, paso a paso.** MCO, residuos, regresión auxiliar de $e_t$ sobre los regresores y $p$ rezagos, $LM=nR^2$ y comparación con la $\chi^2_p$. Con la demanda: $LM=28{,}79$ con un rezago y $31{,}51$ con cuatro.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#06-diagrama-6))

Una situación real en estos datos muestra para qué sirve. Si a la demanda sin ficticias se le agrega la dependiente rezagada ($lq_t$ sobre $lq_{t-1}$, $lp_t$ y $ly_t$, con 119 datos), el coeficiente de $lq_{t-1}$ es $0{,}541$ y Durbin-Watson sube a $1{,}709$, un valor que apenas rozaría la zona de duda y que una lectura apurada tomaría por inofensivo. Breusch-Godfrey con un rezago da $LM=12{,}65$ ($p=0{,}0004$): rechaza. Y cuando se incluyen las ficticias de trimestre, $d=2{,}166$ y Breusch-Godfrey da $p=0{,}194$: ahí sí desaparece la autocorrelación, como verá el [cap. 8](https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html). En simulación (500 muestras de 100 datos, $\phi=0{,}5$, $\rho=0{,}2$, semilla 2026) Breusch-Godfrey rechaza el $32\,\%$ de las veces y Durbin-Watson (con $d<d_L$) el $26\,\%$, y el $d$ medio es $1{,}75$ en lugar de $2(1-0{,}2)=1{,}6$; con $\rho=0$ y $\phi=0{,}6$, Durbin-Watson rechaza apenas el $1{,}4\,\%$, lejos del $5\,\%$ nominal.

> **Laboratorio interactivo: Breusch-Godfrey frente a Durbin-Watson: agrega la dependiente rezagada como regresor y mira cuál de las dos pruebas sigue sirviendo**
>
> Con los deslizadores de φ (la memoria de la dependiente) y de ρ (la autocorrelación del error), el laboratorio simula 500 muestras de y_t = φ y_(t−1) + x_t + u_t con u autocorrelacionado, estima y sobre y_(t−1) y x, y compara la fracción de muestras en que rechazan Durbin-Watson y Breusch-Godfrey, el Durbin-Watson medio contra 2(1 − ρ) y el φ estimado contra el verdadero. ¿Con φ = 0,5 y ρ = 0,2, cuál prueba rechaza más? ¿Cuánto se sesga φ? ¿Qué pasa con ρ = 0?
>
> Modelo: y_t = φ·y_(t−1) + 1·x_t + u_t, con u = AR(1) de coeficiente ρ, n = 100, x normal, 500 muestras. Se estima y sobre y_(t−1) y x. Durbin-Watson rechaza si DW < dL (1,634 para n = 100, k = 3; no cuenta la zona de indecisión, así que es conservadora); Breusch-Godfrey, si su valor p es menor que 0,05.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#06-lab-3

## Estimación de Cochrane-Orcutt y de Prais-Winsten

Si los errores son AR(1) con $\rho$ conocida, el modelo se vuelve esférico con una transformación, y es el caso de MCG (*generalized least squares*, mínimos cuadrados generalizados) del [cap. 4](https://aaramirez.github.io/mate-econometria/04-minimos-cuadrados-generalizados.html). Con $\varepsilon_t=\rho\varepsilon_{t-1}+u_t$,

$$
y_t-\rho\,y_{t-1}=\beta_0(1-\rho)+\beta_1(x_t-\rho\,x_{t-1})+u_t,\qquad t=2,\dots,n,\tag{6.4}
$$

con errores $u_t$ ruido blanco: MCO sobre los datos transformados es MCG, y es el mejor estimador lineal insesgado. Pero $\rho$ no se conoce. El procedimiento de **Cochrane-Orcutt** (*Cochrane-Orcutt*, 1949) lo estima en ciclo:

1. MCO sobre los datos originales; residuos $e_t$.
2. $\hat\rho=\sum_{t\ge2}e_te_{t-1}\big/\sum_{t\ge2}e_{t-1}^2$ (regresión de $e_t$ sobre $e_{t-1}$).
3. Se transforma $y_t-\hat\rho\,y_{t-1}$ y $x_t-\hat\rho\,x_{t-1}$ y se estima por MCO con $n-1$ datos.
4. Con los coeficientes nuevos se recalculan los residuos **de la ecuación original** y se repite desde 2 hasta que $\hat\rho$ no cambie.

El inconveniente es la **primera observación**: no hay $y_0$ y se pierde. En muestras chicas pesa; en 120 trimestres, poco.

**Proposición 6.5** (la transformación de Prais-Winsten). Sea $P$ la matriz de $n\times n$ con primera fila $\bigl(\sqrt{1-\rho^2},0,\dots,0\bigr)$ y, para $t\ge2$, fila $t$ con $-\rho$ en la columna $t-1$ y $1$ en la columna $t$. Si $\varepsilon$ es AR(1) estacionario con $\operatorname{Var}(\varepsilon)=\sigma_\varepsilon^2\Omega$, entonces $P\Omega P^\top=(1-\rho^2)I$, es decir, $\Omega^{-1}=P^\top P/(1-\rho^2)$, y $P\varepsilon$ tiene varianza $\sigma_u^2I$.

**Demostración · [Proposición 6.5](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#eco06-pw).** Sea $\varepsilon^*=P\varepsilon$. Para $t\ge2$, $\varepsilon^*_t=\varepsilon_t-\rho\varepsilon_{t-1}=u_t$, con varianza $\sigma_u^2$. Para $t=1$, $\varepsilon^*_1=\sqrt{1-\rho^2}\,\varepsilon_1$ con varianza $(1-\rho^2)\sigma_u^2/(1-\rho^2)=\sigma_u^2$, por [(6.1)](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#eq:eco06-ar1). Falta que no se correlacionen: para $t\ge2$ y $s<t$, $\operatorname{Cov}(u_t,\varepsilon_s)=0$ porque $u_t$ no se correlaciona con el pasado; como $\varepsilon^*_s$ es combinación de $\varepsilon_s$ y $\varepsilon_{s-1}$, $\operatorname{Cov}(u_t,\varepsilon^*_s)=0$ para $s<t$. Entonces $\operatorname{Var}(\varepsilon^*)=\sigma_u^2I$. Como $\operatorname{Var}(\varepsilon^*)=P\operatorname{Var}(\varepsilon)P^\top=\sigma_\varepsilon^2P\Omega P^\top$ y $\sigma_\varepsilon^2=\sigma_u^2/(1-\rho^2)$, resulta $P\Omega P^\top=(1-\rho^2)I$. $\blacksquare$

∎

Con la matriz $P$, **Prais-Winsten** (1954) aplica MCO al modelo transformado $Py=PX\beta+P\varepsilon$ con **los $n$ datos**: es el MCG de verdad (teorema de Aitken, [cap. 4](https://aaramirez.github.io/mate-econometria/04-minimos-cuadrados-generalizados.html)), con $\hat\rho$ en lugar de $\rho$. La primera observación entra multiplicada por $\sqrt{1-\hat\rho^2}$. **Cochrane-Orcutt es lo mismo sin la primera fila.**

*Diagrama: **La matriz $P$ de Prais-Winsten con $\rho=0{,}9$.** Primera fila: $\sqrt{1-0{,}81}=0{,}436$ y ceros; las demás, $-0{,}9$ en la diagonal anterior y $1$ en la actual. A la derecha, el efecto sobre los datos: $y_1$ se multiplica por 0,436 y los demás se reemplazan por $y_t-\rho y_{t-1}$. Cuadro verde: por qué los errores quedan con varianza $\sigma_u^2$ y sin correlación.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#06-diagrama-7))

*Diagrama: **Cochrane-Orcutt iterado.** El ciclo (MCO, residuos, $\hat\rho$, transformar) a la izquierda y, a la derecha, $\hat\rho$ en cada iteración con la demanda del café: $0{,}489$, $0{,}628$, $0{,}743$, $0{,}834$, $0{,}881$, $0{,}895$, hasta $0{,}900$. La elasticidad precio pasa de $-0{,}29$ a $-0{,}015$ y la del ingreso de $0{,}56$ a $0{,}382$.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#06-diagrama-8))

### Qué estima Cochrane-Orcutt aquí

Aplicado a la demanda estática, el procedimiento no se detiene en $0{,}49$: $\hat\rho$ sube con cada vuelta ($0{,}489$; $0{,}628$; $0{,}743$; $0{,}834$; $0{,}881$; $0{,}895$) hasta $0{,}900$, y los coeficientes se mueven con él: elasticidad precio $-0{,}0154$ (error estándar $0{,}0471$) y de ingreso $0{,}3822$ ($0{,}0825$). Prais-Winsten con ese $\hat\rho$ da $-0{,}0146$ y $0{,}3953$. El valor de Durbin-Watson de la regresión transformada es $2{,}25$: la autocorrelación desapareció.

Pero el precio se fue a cero. ¿Qué pasó? La demanda estática estima una relación de **nivel** y omite la dinámica (el consumo de hoy depende del de ayer). Un $\hat\rho=0{,}9$ cercano a 1 transforma la ecuación en algo parecido a **primeras diferencias**, $\Delta lq_t=\beta_1\Delta lp_t+\beta_2\Delta ly_t+u_t$, que relaciona los cambios de trimestre a trimestre. Eso es el **corto plazo**, y el corto plazo del ingreso es $0{,}38$ (el modelo con que se simularon los datos tiene $0{,}40$: parecido). El precio da casi cero porque en el corto plazo el precio y el consumo se determinan juntos (simultaneidad), que es el tema del [cap. 9](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html): la elasticidad de corto plazo del precio sale sesgada hacia cero.

Esa es la lección del capítulo. Una autocorrelación fuerte no es una molestia que se quita con una transformación: es un **aviso de que al modelo le falta algo**. Cuando lo que falta es la dinámica, Cochrane-Orcutt impone una restricción falsa (que los coeficientes de los rezagos sean $-\rho$ por los contemporáneos, la «restricción de factor común») y termina estimando otra cosa. El [cap. 8](https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html) estima un modelo dinámico (ARDL, *autoregressive distributed lag*, autorregresivo con rezagos distribuidos) que sí agrega el rezago: da una elasticidad de largo plazo del precio de $-0{,}451$ y del ingreso de $0{,}656$, cerca de los valores verdaderos ($-0{,}45$ y $0{,}70$), y residuos sin autocorrelación.

*Diagrama: **La lección.** A la izquierda, las dos elasticidades según el método: MCO estático ($-0{,}393$ y $0{,}620$), Cochrane-Orcutt ($-0{,}015$ y $0{,}382$, el corto plazo), el modelo dinámico del cap. 8 (ARDL) en el largo plazo ($-0{,}451$ y $0{,}656$) y los valores con que se simularon los datos. A la derecha, la autocorrelación de los residuos del modelo estático (0,487 en el primer rezago) y del dinámico (cerca de cero): al agregar la dinámica, la autocorrelación desaparece.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#06-diagrama-9))

> **Laboratorio interactivo: Cochrane-Orcutt paso a paso: mira converger la estimación de ρ**
>
> Con los botones «Siguiente iteración», «Hasta converger» y «Reiniciar», el laboratorio recorre el ciclo de Cochrane-Orcutt con la demanda del café: en cada iteración muestra $\hat\rho$ y las elasticidades precio e ingreso con su error estándar y el Durbin-Watson de la regresión, y al converger compara con Prais-Winsten. ¿Cuántas iteraciones se necesitan para que $\hat\rho$ cambie menos de 0,001? ¿Qué le pasa a la elasticidad precio? ¿Por qué sube $\hat\rho$ en cada vuelta en lugar de quedarse en 0,49?
>
> Iteración 0 es MCO sobre los datos originales. En cada vuelta: se estima ρ con los residuos de la anterior, se transforma y_t − ρ y_(t−1), x_t − ρ x_(t−1) y se estima otra vez por MCO (n − 1 = 119 trimestres). Los 120 datos son los de la tabla trimestral.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#06-lab-4

## Errores estándar de Newey-West

Cuando no se quiere modelar la autocorrelación (o no se sabe si es AR(1)), se hace lo mismo que en el cap. 5: se acepta MCO y se corrige **solo el error estándar**. El estimador sándwich necesita ahora el relleno $\operatorname{Var}\bigl(\sum x_t\varepsilon_t\bigr)=\sum_t\sum_sE(\varepsilon_t\varepsilon_sx_tx_s^\top)$, que ya no es una suma de $n$ términos sino una de $n^2$: las covarianzas entre observaciones vecinas cuentan. Newey y West (1987) proponen estimarlo con las covarianzas muestrales hasta el rezago $L$, pesadas con el núcleo de Bartlett:

$$
\widehat S=\widehat\Gamma_0+\sum_{j=1}^L\Bigl(1-\frac{j}{L+1}\Bigr)\bigl(\widehat\Gamma_j+\widehat\Gamma_j^\top\bigr),\qquad\widehat\Gamma_j=\sum_{t=j+1}^ne_te_{t-j}\,x_tx_{t-j}^\top,\tag{6.5}
$$

y $\widehat V_{NW}=(X^\top X)^{-1}\widehat S\,(X^\top X)^{-1}$. Con $L=0$ es el sándwich de White (solo heterocedasticidad, cap. 5).

El peso $1-j/(L+1)$ no es adorno: **hace $\widehat S$ semidefinida positiva**. Sin pesos (cortar en $L$ y sumar todo igual) la matriz estimada puede tener valores propios negativos, y entonces algún error estándar sería la raíz de un número negativo. Los pesos de Bartlett lo evitan porque equivalen a un promedio de productos del tipo $\bigl(\sum_{t}x_te_t\bigr)\bigl(\sum_{t}x_te_t\bigr)^\top$ sobre ventanas de $L+1$ observaciones, y esas formas son siempre semidefinidas positivas (se enuncia). A cambio, el estimador es consistente solo si $L$ crece con $n$, más despacio que $n$: la regla de Stock y Watson, $L=0{,}75\,n^{1/3}$, da $L=3{,}7\approx4$ con 120 trimestres; $4(n/100)^{2/9}=4{,}2$ da lo mismo.

*Diagrama: **Los pesos de Bartlett y el error estándar según $L$.** A la izquierda, los pesos $1-j/(L+1)$ para $L=4$ y $L=8$: bajan en línea recta hasta cero. A la derecha, el error estándar de Newey-West del precio en la demanda según $L$: $0{,}0236$ con $L=0$, $0{,}0310$ con 2, $0{,}0338$ con 4 y $0{,}0348$ con 8, contra $0{,}0254$ del ingenuo.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#06-diagrama-10))

Con $L=4$ (los errores estándar de este tipo se llaman **HAC**, *heteroskedasticity and autocorrelation consistent*, consistentes ante heterocedasticidad y autocorrelación) el error estándar del precio es $0{,}0338$ ($t=-11{,}6$, no $-15{,}5$) y el intervalo del 95 % pasa de $[-0{,}443;\,-0{,}343]$ a $[-0{,}459;\,-0{,}327]$, un 33 % más ancho. Con $L=0$ (solo heterocedasticidad) el error sale $0{,}0236$, algo menor que el ingenuo: lo que importa aquí es la autocorrelación. El del ingreso casi no cambia ($0{,}0206$ contra $0{,}0189$). La corrección no es perfecta: en simulaciones con $n=100$, errores y regresor con memoria $0{,}8$, el intervalo ingenuo cubre el $66\,\%$ y el de Newey-West con $L=4$, el $82\,\%$ (con $\rho=0{,}5$, $80\,\%$ y $87\,\%$): mejora pero con muestras chicas no llega a $95\,\%$. Y no arregla lo que la autocorrelación **avisa**: los coeficientes siguen siendo los de la demanda estática.

> **Laboratorio interactivo: Newey-West: mueve el número de rezagos del núcleo y mira cambiar el error estándar de la pendiente**
>
> Con el deslizador de rezagos $L$ (de 0 a 12), el laboratorio dibuja los pesos de Bartlett y el error estándar de Newey-West de la elasticidad precio o de ingreso de la demanda del café contra $L$, con el error estándar ingenuo al lado, y calcula el estadístico $t$ y el intervalo del 95 %. ¿En qué $L$ se estabiliza el error estándar del precio? ¿Qué pasa con el del ingreso? ¿Qué $L$ da la regla de Stock y Watson?
>
> Se estima la demanda estática (lq sobre constante, trimestres, lp y ly, 120 trimestres) y se corrige solo el error estándar: los coeficientes no cambian. L = 0 es el sándwich de White (solo heterocedasticidad). Sin corrección de muestra pequeña, como sandwich::NeweyWest con prewhite = FALSE.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#06-lab-5

### Práctica (en la terminal): Prueba la autocorrelación de la demanda de café y reestima con errores estándar de Newey-West (R)

Vas a estimar en R la demanda estática con la tabla trimestral, aplicar las pruebas de Durbin-Watson y de Breusch-Godfrey de `lmtest`, corregir el error estándar con `sandwich::NeweyWest` y repetir a mano el ciclo de Cochrane-Orcutt. Trabaja en la carpeta `econometria` del [cap. 1](https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html), con el entorno activado, y con R instalado (o en [webR](https://webr.r-wasm.org/latest/), donde los paquetes se instalan con `webr::install()`). La tabla se lee directo desde el sitio del curso.

```
# Windows
cd $HOME\econometria
.venv\Scripts\activate
Rscript -e "install.packages(c('lmtest','sandwich'), repos='https://cloud.r-project.org')"

# macOS y Linux
cd ~/econometria
source .venv/bin/activate
Rscript -e "install.packages(c('lmtest','sandwich'), repos='https://cloud.r-project.org')"
```

1. Guarda este programa como `autocorrelacion.R`.

```
# Cap. 6: autocorrelación de la demanda estática y errores estándar de Newey-West (lmtest y sandwich)
# Uso: Rscript autocorrelacion.R   (escribe Rplots.pdf con los residuos y su correlograma)
library(lmtest)
library(sandwich)
d <- read.csv("https://aaramirez.github.io/mate-econometria/datos/trimestral.csv")
d$trim <- factor(rep(1:4, length.out = nrow(d)))     # la tabla empieza en el primer trimestre de 1995
d$lq <- log(d$consumo); d$lp <- log(d$precio); d$ly <- log(d$ingreso)
m <- lm(lq ~ lp + ly + trim, data = d)
print(round(coef(summary(m)), 4))

# 1. las pruebas: la hipótesis nula es que no hay autocorrelación
print(dwtest(m))
print(dwtest(m, exact = TRUE))                     # con n = 120 el valor p por defecto es la aproximación normal
for (p in c(1, 4)) print(bgtest(m, order = p))
e <- resid(m)
cat("autocorrelación de los residuos, rezagos 1 a 4:", round(acf(e, plot = FALSE)$acf[2:5], 3), "\n")

# 2. errores estándar de Newey-West con cuatro rezagos (el núcleo de Bartlett, sin prewhitening)
nw <- NeweyWest(m, lag = 4, prewhite = FALSE, adjust = FALSE)
cat("\nMCO con errores estándar ingenuos y de Newey-West (4 rezagos)\n")
print(round(coeftest(m)[2:3, ], 4))
print(round(coeftest(m, vcov. = nw)[2:3, ], 4))
for (L in c(0, 2, 4, 8)) {
  v <- NeweyWest(m, lag = L, prewhite = FALSE, adjust = FALSE)
  cat("rezagos", L, ": e.e. de lp", round(sqrt(v["lp", "lp"]), 4), " de ly", round(sqrt(v["ly", "ly"]), 4), "\n")
}

# 3. Cochrane-Orcutt a mano: estimar rho con los residuos y transformar, hasta que rho no cambie
X <- model.matrix(m); y <- d$lq; n <- length(y)
b <- solve(t(X) %*% X, t(X) %*% y)
rho <- 0
for (it in 1:30) {
  e <- as.vector(y - X %*% b)
  rho <- sum(e[-1] * e[-n]) / sum(e[-n]^2)
  if (it <= 6) cat("iteración", it, ": rho =", round(rho, 4), "\n")
  ys <- y[-1] - rho * y[-n]
  Xs <- X[-1, ] - rho * X[-n, ]
  b <- solve(t(Xs) %*% Xs, t(Xs) %*% ys)
}
cat("rho final =", round(rho, 4), "\n")
cat("elasticidad precio:  MCO", round(coef(m)["lp"], 4), " Cochrane-Orcutt", round(b["lp", 1], 4), "\n")
cat("elasticidad ingreso: MCO", round(coef(m)["ly"], 4), " Cochrane-Orcutt", round(b["ly", 1], 4), "\n")
par(mfrow = c(1, 2))
plot(resid(m), type = "l", main = "residuos de la demanda estática", ylab = "", xlab = "trimestre (1 = 1995T1)")
abline(h = 0, col = "gray")
acf(resid(m), main = "autocorrelación de los residuos")
```

2. Córrelo:

```
# Windows
Rscript autocorrelacion.R

# macOS y Linux
Rscript autocorrelacion.R
```

**Qué observar:** que Durbin-Watson da $1{,}0195$ ($p=3\cdot10^{-8}$ con la aproximación normal y $4\cdot10^{-9}$ con `exact = TRUE`) y Breusch-Godfrey $LM=28{,}79$ con un rezago y $31{,}5$ con cuatro: las dos rechazan, y los rezagos extra casi no agregan, porque la autocorrelación es de primer orden; que los coeficientes de MCO no cambian ($-0{,}3928$ y $0{,}6195$) pero el error estándar del precio pasa de $0{,}0254$ a $0{,}0338$ con cuatro rezagos de Newey-West (que es el rezago que elige la regla $0{,}75\,n^{1/3}$) y el del ingreso, de $0{,}0189$ a $0{,}0206$; que $\hat\rho$ de Cochrane-Orcutt sube de $0{,}489$ en la primera iteración a $0{,}900$; y que la elasticidad del precio cae de $-0{,}393$ a $-0{,}015$: no porque el café sea insensible al precio, sino porque el procedimiento estima el corto plazo y la demanda estática omite la dinámica.

> **En la práctica.** **Dónde vive esto.** En R, `lmtest::dwtest` y `bgtest` y `sandwich::NeweyWest` (o `vcovHAC`); en Stata, `estat dwatson`, `estat bgodfrey` y la opción `vce(hac nwest #)` de `newey` y `ivregress`; en Python, `durbin_watson`, `acorr_breusch_godfrey` y `cov_type="HAC"` en `statsmodels`, y `GLSAR` para el procedimiento iterado de Cochrane-Orcutt. Los analistas de demanda, de ingresos y de tráfico de una empresa trabajan casi siempre con series: la regla es mirar los residuos en el tiempo, correr Breusch-Godfrey y reportar errores HAC, pero también preguntar **qué falta en el modelo** antes de transformar.

## Ejercicios

**Ejercicio 6.1** ★☆☆. Un modelo con $n=60$ y $k=4$ parámetros da $d=1{,}25$. Con $d_L=1{,}480$ y $d_U=1{,}689$ (5 %), ¿qué decide la prueba y cuánto vale aproximadamente $\hat\rho$?

**Pista.** Compara $d$ con $d_L$, y usa $\hat\rho\approx1-d/2$.

**Solución.** $1{,}25<d_L=1{,}480$: se rechaza la ausencia de autocorrelación positiva. $\hat\rho\approx1-1{,}25/2=0{,}375$.

**Ejercicio 6.2** ★☆☆. Con $n=80$ observaciones, la regresión auxiliar de Breusch-Godfrey de orden 2 da $R^2=0{,}07$. Calcula el estadístico y decide al 5 % (crítico de la $\chi^2_2$: $5{,}99$).

**Pista.** $LM=nR^2$ con $p=2$ grados de libertad.

**Solución.** $LM=80\cdot0{,}07=5{,}6<5{,}99$: no se rechaza al 5 % ($p=0{,}061$), aunque por poco; al 10 % sí se rechazaría. Un valor así pide mirar el correlograma de los residuos antes de concluir.

**Ejercicio 6.3** ★★☆. Un error AR(1) tiene $\rho=0{,}9$ y $\sigma_u=0{,}01$. Calcula su varianza, su desviación estándar y la covarianza a tres rezagos.

**Pista.** Usa [(6.1)](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#eq:eco06-ar1): $\gamma_0=\sigma_u^2/(1-\rho^2)$ y $\gamma_h=\rho^h\gamma_0$.

**Solución.** $\gamma_0=10^{-4}/0{,}19=5{,}26\cdot10^{-4}$, desviación $0{,}0229$. $\gamma_3=0{,}9^3\cdot5{,}26\cdot10^{-4}=0{,}729\cdot5{,}26\cdot10^{-4}=3{,}84\cdot10^{-4}$, correlación $0{,}729$.

**Ejercicio 6.4** ★★☆. Con [(6.2)](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#eq:eco06-var), $\rho=0{,}5$ y $\rho_x=0{,}8$, calcula cuántas veces es la desviación real de la pendiente la anunciada por la fórmula clásica, y la cobertura del intervalo ingenuo del 95 %.

**Pista.** El factor de varianza es $(1+\rho\rho_x)/(1-\rho\rho_x)$; la razón de desviaciones es su raíz, y la cobertura es $P(|Z|<1{,}96/\text{razón})$.

**Solución.** $\rho\rho_x=0{,}4$ y el factor vale $1{,}4/0{,}6=2{,}33$; la razón de desviaciones es $\sqrt{2{,}33}=1{,}53$. La cobertura es $P(|Z|<1{,}96/1{,}53=1{,}28)=80\,\%$, que coincide con la simulación del capítulo ($80{,}2\,\%$). Con $\rho=0{,}9$ el factor sube a $1{,}72/0{,}28=6{,}1$ y la cobertura a la mitad: $P(|Z|<0{,}79)=57\,\%$ ($58\,\%$ simulado).

**Ejercicio 6.5** ★★☆. Con $n=100$ y errores AR(1) de $\rho=0{,}5$, la fórmula $d\approx2(1-\hat\rho)$ da $1$. En 5 000 muestras simuladas (regresor AR(1) de $0{,}8$) el Durbin-Watson medio es $1{,}07$. Explica la diferencia.

**Pista.** La proposición dice $d=2(1-r_1)-(e_1^2+e_n^2)/S$, y $r_1$ de los residuos de MCO no es $\rho$.

**Solución.** Los residuos de MCO ajustan parte de la persistencia del error, de modo que $r_1$ subestima $\rho$ en unas centésimas (en promedio unos $0{,}47$ con $\rho=0{,}5$ y $n=100$), y $2(1-r_1)$ queda algo por encima de $2(1-\rho)=1$. El término de bordes, $(e_1^2+e_n^2)/S$ (dos datos entre 100), baja $d$ en un par de centésimas. Los dos efectos son pequeños con $n=100$ y dejan la media simulada en $1{,}07$.

**Ejercicio 6.6** ★★☆. Con $\rho=0{,}6$ construye la matriz $P$ de Prais-Winsten para $n=3$ y comprueba que $P\Omega P^\top=(1-\rho^2)I$ con $\Omega_{ij}=\rho^{|i-j|}$.

**Pista.** $P=\begin{pmatrix}0{,}8&0&0\\-0{,}6&1&0\\0&-0{,}6&1\end{pmatrix}$ y $\Omega$ tiene $1$ en la diagonal, $0{,}6$ y $0{,}36$ fuera.

**Solución.** Primera fila de $P\Omega$: $0{,}8\,(1;\,0{,}6;\,0{,}36)$. Por $P^\top$, el elemento $(1,1)$ es $0{,}64=1-\rho^2$ y el $(1,2)$ es $0{,}8\cdot(-0{,}6+0{,}6)=0$. Segunda fila de $P\Omega$: $-0{,}6(1;\,0{,}6;\,0{,}36)+(0{,}6;\,1;\,0{,}6)=(0;\,0{,}64;\,0{,}384)$; por $P^\top$, el $(2,2)$ es $0{,}64$ y el $(2,3)$ es $0{,}64\cdot(-0{,}6)+0{,}384=0$. Tercera fila: $-0{,}6(0{,}6;\,1;\,0{,}6)+(0{,}36;\,0{,}6;\,1)=(0;\,0;\,0{,}64)$, el $(3,3)$ vale $0{,}64$. El resultado es $0{,}64\,I$.

**Ejercicio 6.7** ★★★. Con $n=120$, ¿qué $L$ dan las reglas $0{,}75\,n^{1/3}$ y $4(n/100)^{2/9}$? Si se hubiera usado $L=0$ en la demanda, ¿qué error estándar se habría obtenido y qué enseña eso?

**Pista.** $120^{1/3}=4{,}93$ y $(1{,}2)^{2/9}=1{,}041$. Los errores estándar de Newey-West con $L=0$ están en el texto.

**Solución.** $0{,}75\cdot4{,}93=3{,}7$ y $4\cdot1{,}041=4{,}2$: ambas dan $L=4$. Con $L=0$ el error estándar del precio es $0{,}0236$ (el ingenuo, $0{,}0254$): sin rezagos solo se corrige heterocedasticidad, y aquí casi no la hay. El de $L=4$, $0{,}0338$, muestra que lo que corrige el error estándar es la autocorrelación.

**Ejercicio 6.8** ★★★. Con Python y la semilla 2026 simula 5 000 muestras de $n=100$ con $x$ AR(1) de $0{,}8$ y errores AR(1) de $\rho$ en $0$, $0{,}5$ y $0{,}9$, y calcula la cobertura del intervalo del 95 % con el error estándar ingenuo y con Newey-West de 4 rezagos (`cov_type="HAC"`, `maxlags=4`). ¿Por qué Newey-West queda por debajo del 95 %?

**Pista.** Usa `np.random.default_rng(2026)`, `sm.OLS(y, X).fit(cov_type="HAC", cov_kwds={"maxlags": 4})` y cuenta cuántas veces $|\hat\beta-\beta|\le1{,}96\,\text{e.e.}$

**Solución.** Con $\rho=0$: $94{,}3\,\%$ (ingenuo) y $91{,}5\,\%$ (Newey-West); con $0{,}5$: $80{,}2\,\%$ y $87{,}4\,\%$; con $0{,}9$: $58{,}2\,\%$ y $76{,}9\,\%$. Newey-West mejora cuando hay autocorrelación pero no llega al $95\,\%$: con $n=100$ el relleno se estima con ruido y con pocos rezagos (4 es poco cuando $\rho$ es $0{,}9$ y la memoria dura decenas de períodos); y cuando no hay autocorrelación, pierde un poco por estimar covarianzas de más. La solución en $\rho$ alto es modelar la dinámica o usar un $L$ mayor.

## Con la IA

### Prompt para la IA: Revisa mi diagnóstico de autocorrelación

```
Te paso una regresión con series de tiempo: n, k, la frecuencia de los datos, los resultados de Durbin-Watson (con dL y dU si los tengo) y de Breusch-Godfrey con 1 y 4 rezagos, el correlograma de los residuos y los errores estándar ingenuos y de Newey-West de cada coeficiente. Dime, en orden: si hay evidencia de autocorrelación y de qué orden; si la dependiente rezagada está entre los regresores y qué prueba es válida entonces; si el patrón sugiere una dinámica omitida, una variable omitida o una forma funcional equivocada; qué conclusiones cambian al usar errores HAC; y cuál es el siguiente paso antes de aplicar Cochrane-Orcutt. Si falta un dato para concluir, dime cuál.
```

### Prompt para la IA: Explícame Prais-Winsten con números

```
Con $\rho=0{,}8$ y una serie de cinco datos, calcula a mano la matriz $P$, los datos transformados y la regresión de MCO sobre ellos, y compáralos con los que daría Cochrane-Orcutt. Explica qué se gana al conservar la primera observación.
```

## La idea clave

La autocorrelación hace que cada residuo dependa del anterior, y con ella MCO sigue insesgado pero su error estándar miente: con errores y regresor persistentes, la varianza real es el factor $(1+\rho\rho_x)/(1-\rho\rho_x)$ veces la anunciada, y un intervalo ingenuo del 95 % cubre el 66 % ($\rho=\rho_x=0{,}8$). Con un error AR(1), $\Omega_{ij}=\rho^{|i-j|}$ y $\sigma_\varepsilon^2=\sigma_u^2/(1-\rho^2)$. Durbin-Watson mide $d\approx2(1-\hat\rho)$ y tiene una zona de indecisión entre $d_L$ y $d_U$ porque su distribución depende de $X$; Breusch-Godfrey es $nR^2$ de una auxiliar que incluye los regresores y sirve aun con la dependiente rezagada. Cochrane-Orcutt y Prais-Winsten transforman los datos con $P$ (cuya primera fila, $\sqrt{1-\rho^2}$, conserva la primera observación) para volver los errores esféricos; Newey-West deja intacto el estimador y corrige el error estándar con el núcleo de Bartlett. En la demanda de café, $d=1{,}019$ avisa de una dinámica que falta: Cochrane-Orcutt llega a $\hat\rho=0{,}90$ y estima el corto plazo ($-0{,}015$ y $0{,}382$), y solo un modelo dinámico recupera el largo plazo.

*En series de tiempo, un residuo que se parece al anterior avisa de un error en el modelo antes que en el estimador.*

## Pruébate

### Pruébate

- **¿Qué le pasa a MCO con errores autocorrelacionados?**
  Respuesta: Sigue insesgado (con regresores exógenos) pero deja de ser eficiente y su error estándar usual es el equivocado.
- **¿Cuál es la varianza de un error AR(1)?**
  Respuesta: $\sigma_u^2/(1-\rho^2)$, mayor que la de la innovación; y $\operatorname{Cov}(\varepsilon_t,\varepsilon_{t-h})=\rho^h\sigma_u^2/(1-\rho^2)$.
- **¿Qué valor de Durbin-Watson indica autocorrelación positiva fuerte?**
  Respuesta: Un valor cercano a 0, porque $d\approx2(1-\hat\rho)$; con $\hat\rho=0{,}49$ vale 1,02.
- **¿Por qué Durbin-Watson tiene una zona de indecisión?**
  Respuesta: Porque su distribución bajo la nula depende de $X$ y solo se conocen cotas, $d_L$ y $d_U$, que no dependen de $X$.
- **¿Por qué Breusch-Godfrey incluye los regresores en la auxiliar?**
  Respuesta: Para que el rezago $e_{t-1}$ mida solo lo que los regresores no explican, y la prueba siga siendo válida aunque haya dependiente rezagada.
- **¿Qué diferencia hay entre Cochrane-Orcutt y Prais-Winsten?**
  Respuesta: Prais-Winsten conserva la primera observación multiplicándola por $\sqrt{1-\hat\rho^2}$; Cochrane-Orcutt la pierde.
- **¿Qué corrige Newey-West?**
  Respuesta: Solo el error estándar, con covarianzas hasta el rezago $L$ pesadas por el núcleo de Bartlett (que hace semidefinida positiva la matriz); los coeficientes no cambian.
- **¿Qué significa que $\hat\rho$ de Cochrane-Orcutt suba hasta 0,90 con la demanda?**
  Respuesta: Que el modelo estático omite la dinámica; la transformación casi toma diferencias y estima el corto plazo.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Cómo se contrasta la restricción de factor común con la prueba COMFAC (un Wald o una razón de verosimilitudes sobre el modelo con rezagos) y qué se concluye si rechaza?
   Pista: busca «COMFAC test common factor Sargan Hendry» y la opción `linearHypothesis` de `car` en R.
2. ¿Qué hace el *prewhitening* de Andrews y Monahan en los errores HAC y cuándo conviene?
   Pista: busca «Andrews Monahan prewhitening HAC» y la opción `prewhite` de `sandwich::NeweyWest`.
3. ¿Qué son los errores estándar con ancho de banda fijo (Kiefer y Vogelsang) y por qué mejoran la cobertura con muestras chicas?
   Pista: busca «fixed-b asymptotics HAC Kiefer Vogelsang».
4. ¿Cómo se calcula el valor $p$ exacto de Durbin-Watson (método de Imhof o de Pan) y por qué `dwtest` usa una aproximación normal con $n\ge100$?
   Pista: busca «Durbin-Watson exact p-value Imhof Pan lmtest».
5. ¿Por qué una tendencia omitida produce Durbin-Watson bajo, y cómo se distingue de una autocorrelación genuina?
   Pista: agrega una tendencia a la demanda y mira cambiar $d$; busca «spurious regression Granger Newbold».

## Para saber más

### Para saber más

- [Durbin–Watson statistic](https://en.wikipedia.org/wiki/Durbin%E2%80%93Watson_statistic) · el estadístico y su zona de indecisión, en inglés
- [Prueba de Breusch–Godfrey](https://en.wikipedia.org/wiki/Breusch%E2%80%93Godfrey_test) · la prueba y su relación con Durbin-Watson, en inglés
- [Cochrane–Orcutt estimation](https://en.wikipedia.org/wiki/Cochrane%E2%80%93Orcutt_estimation) · el procedimiento iterado, en inglés
- [Prais–Winsten estimation](https://en.wikipedia.org/wiki/Prais%E2%80%93Winsten_estimation) · la variante que conserva la primera observación, en inglés
- [Autocorrelación](https://es.wikipedia.org/wiki/Autocorrelaci%C3%B3n) · el concepto, en español
- [Newey–West estimator](https://en.wikipedia.org/wiki/Newey%E2%80%93West_estimator) · el estimador HAC y el núcleo de Bartlett, en inglés
- [Econometrics with R, errores estándar HAC](https://www.econometrics-with-r.org/15.4-hac-standard-errors.html) · Newey-West con ejemplos en R, de libre acceso, en inglés
- [lmtest en CRAN (Comprehensive R Archive Network, el repositorio oficial de paquetes de R)](https://cran.r-project.org/package=lmtest) · el paquete con dwtest y bgtest, las funciones de la práctica
- [sandwich en CRAN](https://cran.r-project.org/web/packages/sandwich/index.html) · el paquete de CRAN con NeweyWest y vcovHAC, con su documentación
- [Newey y West (1987), A simple, positive semi-definite, heteroskedasticity and autocorrelation consistent covariance matrix](https://doi.org/10.2307/1913610) · el artículo original, en inglés

---

# Endogeneidad y el método de variables instrumentales

*En el mercado mayorista de La Capital, la regresión de la cantidad de café sobre el precio da una elasticidad de −0,707, y el modelo con que se simularon los datos tiene −0,90. El precio no es una variable que alguien fije desde afuera: la fijan a la vez los compradores y los productores, y por eso queda correlacionado con el error. Con la lluvia de la zona cafetera, que mueve la oferta y no la demanda, el método de variables instrumentales da −0,919 (primera etapa con F = 526). Este capítulo demuestra que los mínimos cuadrados ordinarios (MCO) son inconsistentes cuando el regresor es endógeno, construye el estimador de variables instrumentales y el de mínimos cuadrados en dos etapas, explica por qué un instrumento débil sesga de vuelta hacia MCO, contrasta la endogeneidad (Hausman) y la validez de los instrumentos (Sargan) y los reúne en el método generalizado de momentos.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html.

El material de Matemática está en proceso de curado: puede tener errores.

Los capítulos anteriores trataron errores que molestan pero no rompen la estimación: la heterocedasticidad ([cap. 5](https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html)) y la autocorrelación ([cap. 6](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html)) dejan a los mínimos cuadrados ordinarios (MCO, *ordinary least squares*, OLS) insesgados y consistentes, solo con errores estándar equivocados. Este capítulo trata algo más grave. Si una variable explicativa está **correlacionada con el error**, MCO no es consistente: con más datos converge, pero a un número equivocado, y ninguna corrección de los errores estándar lo arregla. Una variable así se llama **endógena** (*endogenous*); una que no tiene esa correlación, **exógena** (*exogenous*).

En el capítulo, $y$ es la variable dependiente genérica, $X$ la matriz de regresores ($n\times k$, con la constante) y $u$ el error; en la demanda del café la dependiente es $q$ (el logaritmo de la cantidad) y el precio es $p$. El modelo es $y=X\beta+u$ y el problema es que $\operatorname{Cov}(x_j,u)\ne0$ para algún regresor.

> **Imagínalo así.** Quieres saber cuánto refresca un ventilador, pero la gente lo enciende cuando tiene calor: comparar habitaciones con ventilador y sin él mezcla el efecto del aire con el del calor que lo motivó. Un **temporizador** que lo enciende a una hora fija, sin mirar a nadie, es un empujón ajeno al calor de las personas. Solo se usa la parte del encendido que viene del temporizador, y esa parte limpia dice cuánto refresca de verdad. Un **instrumento** es ese temporizador.

## Tres fuentes de endogeneidad: errores de medida, simultaneidad y variables omitidas

Casi toda la endogeneidad que se encuentra en la práctica viene de tres causas.

**Variables omitidas** (*omitted variables*). Lo que no se incluye pasa a formar parte del error, y si se mueve junto con un regresor lo contamina. En el [cap. 3](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html), al quitar el ingreso de la demanda del café, la elasticidad precio pasaba de $-0{,}393$ a $+0{,}255$: el precio y el ingreso suben juntos, y el error heredaba el ingreso.

**Error de medida** (*measurement error*). Si el regresor se observa con ruido, lo que se mide ya no es lo que actúa. Un ejemplo: la encuesta de hogares pregunta el ingreso, y la gente lo redondea, lo olvida o lo declara de más. Lo observado es el ingreso verdadero más un error, y el error entra al término de error del modelo con el signo cambiado.

**Simultaneidad** (*simultaneity*). Si dos variables se determinan a la vez, cada una aparece en la ecuación de la otra y ninguna es «dada». En el mercado mayorista de La Capital (312 semanas, de las que quedan 311 al usar la lluvia de la semana anterior) cada semana se observa un precio y una cantidad que son el cruce de la oferta y la demanda. La regresión de $q$ sobre $p$ da $-0{,}707$ (e.e. $0{,}028$), un valor entre la elasticidad de la demanda y la pendiente de la oferta, porque los puntos son equilibrios y no puntos de una sola curva. El [cap. 9](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html) desarrolla los sistemas; aquí se toma la ecuación de demanda y se la repara.

*Diagrama: **Tres caminos hacia un regresor endógeno.** En cada grafo $X$ es el regresor, $Y$ la variable de respuesta y $U$ el error del modelo. Variable omitida: una causa común $W$ que no se observa mueve a $X$ y a $Y$ (la flecha $W\to Y$ entra al error). Error de medida: se observa $X$ y no $X^{*}$, y el error de medición queda en $U$. Simultaneidad: $X$ causa $Y$ y $Y$ causa $X$. En los tres casos queda una asociación entre $X$ y $U$ que no es el efecto de $X$ sobre $Y$.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html#07-diagrama-1))

Las tres se reducen a lo mismo: $\operatorname{Cov}(x,u)\ne0$. El resto del capítulo calcula qué le pasa a MCO y qué se hace.

## Inconsistencia de MCO (demostración)

Se usan la ley de los grandes números y el límite en probabilidad ([Probabilidades avanzadas, cap. 5](https://aaramirez.github.io/mate-probabilidades-avanzadas/05-modos-de-convergencia.html) y [cap. 7](https://aaramirez.github.io/mate-probabilidades-avanzadas/07-leyes-de-los-grandes-numeros.html)): $\operatorname{plim}$ es el valor al que converge un estimador cuando $n$ crece. Para el modelo $y_i=x_i^\top\beta+u_i$, con $Q=\operatorname{E}[x_ix_i^\top]$ invertible, se supone que los promedios $\frac1nX^\top X$ y $\frac1nX^\top u$ convergen a sus esperanzas.

**Teorema 7.1** (inconsistencia de MCO). Si $\operatorname{E}[x_iu_i]=q$, entonces $\operatorname{plim}\hat\beta_{MCO}=\beta+Q^{-1}q$. En regresión simple con constante, la pendiente converge a $\beta+\operatorname{Cov}(x,u)/\operatorname{Var}(x)$. Si $q=0$, MCO es consistente; si $q\ne0$, no lo es, por grande que sea $n$.

**Demostración · [Teorema 7.1](https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html#eco07-incons).** Se sustituye $y=X\beta+u$ en $\hat\beta=(X^\top X)^{-1}X^\top y$ y queda $\hat\beta-\beta=\bigl(\tfrac1nX^\top X\bigr)^{-1}\tfrac1nX^\top u$. Por la ley de los grandes números, $\frac1nX^\top X\to Q$ y $\frac1nX^\top u\to q$ en probabilidad. La inversa de matrices es continua en las matrices invertibles, y el producto de límites en probabilidad es el límite del producto (teorema de Slutsky), de modo que $\hat\beta-\beta\to Q^{-1}q$. En regresión simple con constante, $Q$ se reduce a $\operatorname{Var}(x)$ y $q$ a $\operatorname{Cov}(x,u)$ una vez centrados los datos. $\blacksquare$

∎

Dos consecuencias importan. Primera: el sesgo **no se cura con más datos**. Segunda: con varios regresores, $Q^{-1}q$ reparte el defecto por todos los coeficientes, incluso los de variables exógenas, mientras estén correlacionadas con la endógena. La variable omitida es un caso particular: si el verdadero modelo es $y=x_1\beta_1+x_2\beta_2+\varepsilon$ y se omite $x_2$, el error es $u=x_2\beta_2+\varepsilon$ y $\operatorname{Cov}(x_1,u)=\beta_2\operatorname{Cov}(x_1,x_2)$, que es la fórmula del sesgo del [cap. 3](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html).

El caso del error de medida tiene una fórmula limpia. Se quiere estimar $y=\beta x^{*}+u$, pero se observa $x=x^{*}+e$, con $x^{*}$, $e$ y $u$ independientes entre sí y de media cero.

**Proposición 7.2** (sesgo de atenuación). Con $\sigma_*^2=\operatorname{Var}(x^{*})$ y $\sigma_e^2=\operatorname{Var}(e)$, la pendiente de MCO de $y$ sobre $x$ converge a

$$
\operatorname{plim}\hat\beta=\beta\,\frac{\sigma_*^2}{\sigma_*^2+\sigma_e^2}=\lambda\beta,\qquad 0<\lambda\le1 .\tag{7.1}
$$

**Demostración · [Proposición 7.2](https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html#eco07-atenua).** Como $x^{*}=x-e$, el modelo en términos de lo observado es $y=\beta x+(u-\beta e)$: el error es $v=u-\beta e$. Entonces $\operatorname{Cov}(x,v)=\operatorname{Cov}(x^{*}+e,\,u-\beta e)=-\beta\sigma_e^2$, porque $x^{*}$ y $u$ son independientes de $e$ y de $u$, y $\operatorname{Var}(x)=\sigma_*^2+\sigma_e^2$. Por el teorema [Teorema 7.1](https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html#eco07-incons), $\operatorname{plim}\hat\beta=\beta-\beta\sigma_e^2/(\sigma_*^2+\sigma_e^2)=\beta\sigma_*^2/(\sigma_*^2+\sigma_e^2)$. $\blacksquare$

∎

El factor $\lambda$ es la **confiabilidad** (*reliability*) de la medida: la fracción de la varianza observada que es señal. El error de medida en una variable explicativa empuja el coeficiente hacia cero. Con la encuesta de 600 hogares, el gasto en café sobre el ingreso da $0{,}003795$ pesos por peso de ingreso. Si se contamina el ingreso con un error normal de desviación $0{,}5$ veces la suya (semilla 2026), la confiabilidad es $\lambda=0{,}80$ y la pendiente baja a $0{,}003002$, casi lo que predice la fórmula, $0{,}8\times0{,}003795=0{,}003036$. Si ese mismo ingreso se hubiera declarado una segunda vez, con otro error independiente, el segundo reporte serviría de instrumento: da $0{,}003739$ (e.e. $0{,}000226$), con una primera etapa con $F=1\,078{,}5$.

*Diagrama: **El error de medida achata la recta.** A la izquierda, el gasto de 600 hogares contra su ingreso verdadero, con la recta de MCO ($0{,}003795$). A la derecha, contra el ingreso contaminado con ruido de desviación $0{,}5$ veces la del ingreso: la nube se ensancha en horizontal y la recta baja a $0{,}003002$, cerca del $80\,\%$ de la anterior, que es la confiabilidad $\lambda$. Recta verdadera discontinua.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html#07-diagrama-2))

> **Laboratorio interactivo: Mueve la correlación entre el regresor y el error y mira el sesgo de MCO frente a la estimación por instrumentos**
>
> Con 1 000 muestras de $n=200$ (semilla 2026) del modelo $y=\beta x+u$ con $\beta=1$, mueves $\kappa$, la correlación entre la parte de $x$ que no explica el instrumento y el error. Ves el histograma de las dos estimaciones de $\beta$ (MCO en azul, instrumentos en violeta), la línea verdadera y la media de cada una. Antes de mover nada, apuesta hacia dónde se corre MCO con $\kappa=0{,}5$. ¿Qué pasa con $\kappa=0$? ¿Qué pasa con el ancho de las dos nubes? ¿El sesgo de MCO se achica si subes $n$?
>
> Modelo y = βx + u con β = 1, x = z + e y u independiente de z. κ es la correlación entre e y u: con κ ≠ 0 el regresor es endógeno. El instrumento z tiene fuerza π = 1, así que Var(x) = 2 y el límite de MCO es β + κ/2. Cada histograma resume 1 000 muestras con la semilla que muestra la lectura.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html#07-lab-1

En ese laboratorio, con $\kappa=0{,}5$, MCO promedia $1{,}249$ y el estimador por instrumentos $0{,}997$; la fórmula del teorema da $1+0{,}5/2=1{,}25$. Las dos nubes no tienen el mismo ancho: la de instrumentos es más dispersa ($0{,}070$ contra $0{,}047$), el precio de no usar la variación contaminada.

## Qué es un instrumento: relevancia y exogeneidad

Un **instrumento** (*instrumental variable*) para una variable endógena $x$ es una variable $z$ que cumple tres condiciones.

1. **Relevancia** (*relevance*): $\operatorname{Cov}(z,x)\ne0$. El instrumento mueve al regresor.
2. **Exogeneidad** (*exogeneity*): $\operatorname{Cov}(z,u)=0$. El instrumento no está relacionado con lo que queda en el error.
3. **Exclusión** (*exclusion*): $z$ no aparece en la ecuación de $y$; solo actúa a través de $x$. Es parte de la exogeneidad: si $z$ afectara a $y$ directamente, ese efecto estaría en $u$.

Con varios regresores, la relevancia pide que la matriz $\operatorname{E}[z_ix_i^\top]$ tenga rango $k$ (**condición de rango**, *rank condition*); las variables exógenas del modelo se usan como sus propios instrumentos.

**Definición 7.3** (instrumento). Sea $y=X\beta+u$ con $\operatorname{E}[x_iu_i]\ne0$ para al menos una columna. Una matriz $Z$ de $n\times m$ ($m\ge k$) es un **conjunto de instrumentos** si $\operatorname{E}[z_iu_i]=0$ y $\operatorname{E}[z_ix_i^\top]$ tiene rango $k$. Las columnas exógenas de $X$ se incluyen en $Z$.

En el café, la **lluvia en la zona cafetera del Sur** es un instrumento natural para el precio de La Capital. Relevancia: llueve más, la cosecha se resiente, la oferta se contrae y el precio sube (la correlación entre $\log p$ y la lluvia es $0{,}79$). Exogeneidad: la lluvia del Sur no cambia cuánto café quiere tomar La Capital esa semana. Exclusión: la demanda de La Capital depende del precio y de la temperatura, no de dónde llovió. La **temperatura** de La Capital, en cambio, mueve la demanda y no la oferta: es un instrumento para el precio en la ecuación de **oferta**.

*Diagrama: **El instrumento como grafo.** $Z\to X\to Y$ es el camino limpio; $U\to X$ y $U\to Y$ es el camino sucio que contamina a MCO. El instrumento entra solo por la flecha $Z\to X$ y no tiene flecha hacia $Y$ ni hacia $U$. A la derecha, el mismo grafo con el café: la lluvia en el Sur ($Z$) mueve el precio en La Capital ($X$), y este la cantidad ($Y$); los choques de demanda ($U$) mueven el precio y la cantidad a la vez.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html#07-diagrama-3))

La exogeneidad **no se puede comprobar con los datos** cuando hay tantos instrumentos como regresores endógenos; es un argumento de economía, que se defiende o se ataca. La relevancia sí se comprueba: se regresa $x$ sobre los instrumentos (la **primera etapa**, *first stage*). Con la lluvia, controlando la temperatura, el coeficiente es $0{,}00232$ ($t=22{,}8$): cada milímetro más en el Sur sube el precio, en logaritmos, $0{,}23\,\%$.

La idea del instrumento cabe en un cociente. Si $z$ es binaria, el efecto de $x$ sobre $y$ es la diferencia de $y$ entre los dos grupos de $z$ (la **forma reducida**, *reduced form*) dividida por la diferencia de $x$ (la primera etapa). En los datos de Card, que se usan en la práctica, $z$ vale 1 si la persona creció cerca de una universidad de cuatro años. El logaritmo del salario difiere $0{,}1559$ entre los dos grupos y los años de educación $0{,}829$: el cociente, $0{,}188$, es el efecto de un año más de educación. Es el **estimador de Wald**.

*Diagrama: **La primera etapa con la lluvia.** El logaritmo del precio contra la lluvia semanal del Sur, ambos con la temperatura ya descontada, en las 311 semanas. La recta ajustada, de pendiente $0{,}00232$, resume la parte del precio que la lluvia explica; el resto del precio (los choques de demanda) queda fuera de ella. La primera etapa tiene $F=526{,}3$ y $R^2$ parcial $0{,}629$.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html#07-diagrama-4))

## El estimador de variables instrumentales y mínimos cuadrados en dos etapas para una ecuación

Si hay tantos instrumentos como regresores ($m=k$), la condición de momentos $\operatorname{E}[z_i(y_i-x_i^\top\beta)]=0$ tiene $k$ ecuaciones y $k$ incógnitas. Su análogo muestral, $Z^\top(y-X\beta)=0$, da el estimador.

**Definición 7.4** (estimador de variables instrumentales). Con $Z$ de $n\times k$ y $Z^\top X$ invertible, el **estimador de variables instrumentales** (VI, *instrumental variables*, IV) es $\hat\beta_{VI}=(Z^\top X)^{-1}Z^\top y$. Con $Z=X$ es MCO.

**Teorema 7.5** (consistencia de VI). Si $\operatorname{E}[z_iu_i]=0$ y $\operatorname{E}[z_ix_i^\top]=\Sigma_{zx}$ es invertible, $\hat\beta_{VI}$ es consistente. Si además $\operatorname{Var}(u\mid z)=\sigma^2$, su varianza asintótica se estima con $\hat\sigma^2(Z^\top X)^{-1}Z^\top Z(X^\top Z)^{-1}$, con $\hat\sigma^2=\frac1{n-k}\sum(y_i-x_i^\top\hat\beta_{VI})^2$.

**Demostración · [Teorema 7.5](https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html#eco07-vi-cons).** Con $y=X\beta+u$, $\hat\beta_{VI}-\beta=(Z^\top X)^{-1}Z^\top u=\bigl(\tfrac1nZ^\top X\bigr)^{-1}\tfrac1nZ^\top u$. Por la ley de los grandes números, $\frac1nZ^\top X\to\Sigma_{zx}$ y $\frac1nZ^\top u\to\operatorname{E}[z_iu_i]=0$. Como $\Sigma_{zx}$ es invertible, el límite del producto es $\Sigma_{zx}^{-1}\cdot0=0$. Para la varianza, $\hat\beta_{VI}-\beta=(Z^\top X)^{-1}Z^\top u$ tiene covarianza $\sigma^2(Z^\top X)^{-1}Z^\top Z(X^\top Z)^{-1}$ si $\operatorname{Var}(u)=\sigma^2I$. $\blacksquare$

∎

En regresión simple con constante, $\hat\beta_{VI}=\widehat{\operatorname{Cov}}(z,y)/\widehat{\operatorname{Cov}}(z,x)$: el cociente de la forma reducida entre la primera etapa, como el de Wald.

Cuando hay **más instrumentos que regresores** ($m>k$), $Z^\top X$ no es cuadrada y no hay una única forma de resolver $k$ incógnitas con $m$ ecuaciones. La respuesta es usar la combinación de instrumentos más correlacionada con $X$: sus valores ajustados en la primera etapa. Con la matriz de proyección $P_Z=Z(Z^\top Z)^{-1}Z^\top$ del [cap. 2](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html), $\hat X=P_ZX$.

**Definición 7.6** (mínimos cuadrados en dos etapas). El estimador de **mínimos cuadrados en dos etapas** (MC2E, *two-stage least squares*, 2SLS) es $\hat\beta_{MC2E}=(X^\top P_ZX)^{-1}X^\top P_Zy$. Se calcula en dos pasos. Primera etapa: se regresa cada columna de $X$ sobre $Z$ y se guardan los valores ajustados $\hat X=P_ZX$ (las columnas exógenas de $X$ se reproducen a sí mismas). Segunda etapa: se regresa $y$ sobre $\hat X$.

**Proposición 7.7** (MC2E es VI con los ajustados como instrumento). $\hat\beta_{MC2E}=(\hat X^\top X)^{-1}\hat X^\top y=(\hat X^\top\hat X)^{-1}\hat X^\top y$. Es decir: MC2E es el estimador VI que usa $\hat X$ como instrumento, y es la regresión de $y$ sobre $\hat X$. Si $m=k$, coincide con $\hat\beta_{VI}$.

**Demostración · [Proposición 7.7](https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html#eco07-equiv).** $P_Z$ es simétrica e idempotente, así que $\hat X^\top X=X^\top P_ZX$ y $\hat X^\top\hat X=X^\top P_Z^\top P_ZX=X^\top P_ZX$. Por tanto, $(X^\top P_ZX)^{-1}X^\top P_Zy=(\hat X^\top X)^{-1}\hat X^\top y=(\hat X^\top\hat X)^{-1}\hat X^\top y$. Si $m=k$ y $Z^\top X$ es invertible, $X^\top P_ZX=X^\top Z(Z^\top Z)^{-1}Z^\top X$ se factoriza como producto de tres matrices cuadradas invertibles, y $(X^\top P_ZX)^{-1}X^\top P_Zy=(Z^\top X)^{-1}Z^\top Z\,(X^\top Z)^{-1}X^\top Z(Z^\top Z)^{-1}Z^\top y=(Z^\top X)^{-1}Z^\top y$. $\blacksquare$

∎

Una advertencia práctica: la segunda etapa, hecha a mano, da los coeficientes correctos y los errores estándar equivocados. El programa de la regresión calcula $\hat\sigma^2$ con los residuos $y-\hat X\hat\beta$, y los residuos correctos son $y-X\hat\beta$, con la $X$ original. La función `IV2SLS` de `linearmodels` lo hace bien.

La demanda semanal del café, con $q_t=\alpha+\beta p_t+\gamma\,\text{temp}_t+u_t$ y la temperatura como control exógeno ($n=311$):

| estimador | $\hat\beta$ (precio) | e.e. | primera etapa |
|---|---|---|---|
| MCO | $-0{,}707$ | $0{,}028$ |  |
| VI con la lluvia | $-0{,}919$ | $0{,}038$ | $F=526{,}3$ |
| VI con la lluvia de la semana anterior | $-0{,}872$ | $0{,}082$ | $F=46{,}2$ |
| MC2E con las dos lluvias | $-0{,}911$ | $0{,}035$ | $F=512{,}6$ |

La primera etapa con las dos lluvias da coeficientes de $0{,}00234$ y $0{,}00108$ y un $R^2$ de $0{,}902$. Con cualquiera de los instrumentos el efecto del precio pasa de $-0{,}71$ a cerca de $-0{,}9$, lo que acerca la estimación a lo que realmente se simuló (elasticidad $-0{,}90$). Con la oferta pasa lo simétrico: instrumentando el precio con la temperatura se obtiene una pendiente de oferta de $+0{,}636$ (e.e. $0{,}050$, $F=360{,}6$), mientras que MCO da $0{,}326$.

Una precisión sobre la fila de la lluvia de la semana anterior: con ella sola como instrumento, VI da $-0{,}872$. El [cap. 9](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html) obtiene $-0{,}874$ como razón de formas reducidas porque esa forma reducida usa las dos lluvias a la vez; son cálculos distintos y por eso difieren en el tercer decimal.

*Diagrama: **Mínimos cuadrados en dos etapas.** Primera etapa: regresar el precio sobre los instrumentos (la lluvia, y la temperatura como control) y guardar el precio ajustado $\hat p$, la parte del precio que se mueve por la oferta. Segunda etapa: regresar la cantidad sobre $\hat p$ y la temperatura, y leer la pendiente. Sale $-0{,}911$ con las dos lluvias, frente a $-0{,}707$ de MCO. Los errores estándar se calculan con los residuos de la ecuación original, no con los de la segunda etapa.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html#07-diagrama-5))

> **Laboratorio interactivo: Dos etapas animadas: primera etapa, valores ajustados y segunda etapa, con la pendiente final al lado de la de MCO**
>
> Con las 311 semanas del mercado de La Capital (con la temperatura ya descontada) eliges el instrumento: la lluvia, la lluvia de la semana anterior o las dos. El gráfico de la izquierda muestra la primera etapa; el de la derecha, cada semana se desplaza del precio observado al precio ajustado mientras mueves el deslizador, y la recta de la segunda etapa gira de la pendiente de MCO a la de MC2E. Antes de mover el deslizador, apuesta si la pendiente va a ser más empinada o más plana. ¿Por qué los puntos ajustados forman una nube más angosta? ¿Cuál instrumento da el error estándar menor?
>
> Mercado mayorista de La Capital, 311 semanas. Por el teorema de Frisch-Waugh-Lovell se dibujan las variables con la temperatura ya descontada: así la pendiente que se ve es la del precio en el modelo completo. A la izquierda, la primera etapa. A la derecha, el precio de cada semana se desliza hacia su valor ajustado (la parte que explican los instrumentos) y la recta de la cantidad sobre esa abscisa es la segunda etapa de MC2E.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html#07-lab-2

Los ajustados tienen menos dispersión que el precio observado, y esa dispersión perdida es justamente la que venía de los choques de demanda. Por eso los errores estándar de los estimadores con instrumentos son mayores que los de MCO: se paga con precisión la ausencia de sesgo.

> **En la práctica.** **Dónde vive esto.** Las variables instrumentales son la herramienta de la evaluación de políticas cuando no hay experimento: la distancia a una escuela, un sorteo del servicio militar o la lluvia como fuente de variación de precios. En Python, `linearmodels.iv` ofrece `IV2SLS`, `IVLIML` e `IVGMM`; en R, `AER::ivreg` y `fixest::feols`. Stata (`ivregress`), EViews y gretl (`tsls`) lo traen. Las empresas de consumo masivo lo usan para estimar la elasticidad precio de sus productos con variación de costos o de impuestos que no depende de la demanda.

### Práctica (en la terminal): Estima los rendimientos de la educación con variables instrumentales (datos de Card)

Vas a estimar cuánto aumenta el salario un año más de educación con los datos de Card (1995), incluidos en el paquete `wooldridge`: primero con MCO y después con `linearmodels.iv.IV2SLS`, usando como instrumento vivir cerca de una universidad. Trabaja en la carpeta `econometria` del [cap. 1](https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html), con el entorno activado; si llegas directo, crea la carpeta y el entorno como dice el cap. 1 e instala los paquetes de ese capítulo (`linearmodels` y `wooldridge` entre ellos). Este programa no usa `eco.py`: los datos vienen del paquete `wooldridge`.

```
# Windows
cd $HOME\econometria
.venv\Scripts\activate

# macOS y Linux
cd ~/econometria
source .venv/bin/activate
```

1. Guarda este programa como `iv_educacion.py`.

```
"""Cap. 7: los rendimientos de la educación con variables instrumentales (datos de Card, del paquete wooldridge).
Uso: python iv_educacion.py   (en la carpeta econometria, con el entorno activado; escribe iv_educacion.png)"""
import matplotlib.pyplot as plt
import statsmodels.formula.api as smf
import wooldridge
from linearmodels.iv import IV2SLS

c = wooldridge.data("card")
c = c.dropna(subset=["lwage", "educ", "exper", "expersq", "black", "smsa", "south", "nearc4", "nearc2"])
ctl = "exper + expersq + black + smsa + south"
print(f"observaciones: {len(c)}")

# 1. MCO: el retorno de un año más de educación, con controles
mco = smf.ols(f"lwage ~ educ + {ctl}", c).fit()
print(f"\nMCO:                 educ = {mco.params['educ']:.4f}  (e.e. {mco.bse['educ']:.4f})")

# 2. VI con vivir cerca de una universidad de cuatro años (nearc4) como instrumento
f1 = IV2SLS.from_formula(f"lwage ~ 1 + {ctl} + [educ ~ nearc4]", c).fit(cov_type="unadjusted")
d = f1.first_stage.diagnostics
print(f"VI con nearc4:       educ = {f1.params['educ']:.4f}  (e.e. {f1.std_errors['educ']:.4f})")
print(f"  primera etapa: F = {d.loc['educ', 'f.stat']:.2f}, R2 parcial = {d.loc['educ', 'partial.rsquared']:.4f}")
pe = smf.ols(f"educ ~ nearc4 + {ctl}", c).fit()
print(f"  nearc4 en la primera etapa: {pe.params['nearc4']:.3f} años (t = {pe.tvalues['nearc4']:.2f})")
print(f"  Durbin (endogeneidad de educ): {f1.durbin().stat:.2f}  (p = {f1.durbin().pval:.3f})")

# 3. Dos instrumentos (nearc4 y nearc2): hay una restricción de más y se puede probar con Sargan
f2 = IV2SLS.from_formula(f"lwage ~ 1 + {ctl} + [educ ~ nearc4 + nearc2]", c).fit(cov_type="unadjusted")
print(f"\nMC2E nearc4+nearc2:  educ = {f2.params['educ']:.4f}  (e.e. {f2.std_errors['educ']:.4f})")
print(f"  primera etapa: F = {f2.first_stage.diagnostics.loc['educ', 'f.stat']:.2f};  Sargan = {f2.sargan.stat:.2f}  (p = {f2.sargan.pval:.3f})")

# 4. La educación de los padres como instrumentos (solo quienes la declaran: la muestra baja)
p = c.dropna(subset=["fatheduc", "motheduc"])
m3 = smf.ols(f"lwage ~ educ + {ctl}", p).fit()
f3 = IV2SLS.from_formula(f"lwage ~ 1 + {ctl} + [educ ~ fatheduc + motheduc]", p).fit(cov_type="unadjusted")
print(f"\nCon padres ({len(p)} obs.): MCO = {m3.params['educ']:.4f}  VI = {f3.params['educ']:.4f}  (e.e. {f3.std_errors['educ']:.4f})")
print(f"  primera etapa: F = {f3.first_stage.diagnostics.loc['educ', 'f.stat']:.1f};  Sargan = {f3.sargan.stat:.2f}  (p = {f3.sargan.pval:.3f})")

# 5. Las estimaciones con su intervalo del 95 %
filas = [("MCO", mco.params["educ"], mco.bse["educ"]), ("VI nearc4", f1.params["educ"], f1.std_errors["educ"]),
         ("MC2E nearc4 + nearc2", f2.params["educ"], f2.std_errors["educ"]), ("VI padres", f3.params["educ"], f3.std_errors["educ"])]
fig, ax = plt.subplots(figsize=(7, 3.2))
for k, (nombre, b, e) in enumerate(filas[::-1]):
    ax.errorbar(b, k, xerr=1.96 * e, fmt="o", color="tab:blue" if nombre != "MCO" else "black", capsize=4)
ax.set_yticks(range(len(filas)), [f[0] for f in filas[::-1]])
ax.axvline(mco.params["educ"], color="gray", ls="--", lw=0.8)
ax.set_xlabel("efecto de un año más de educación sobre log del salario")
plt.tight_layout()
plt.savefig("iv_educacion.png", dpi=120)
plt.show()
```

2. Córrelo:

```
# Windows
python iv_educacion.py

# macOS y Linux
python3 iv_educacion.py
```

**Qué observar:** que MCO da $0{,}0740$ (e.e. $0{,}0035$) y el instrumento `nearc4` da $0{,}1323$ (e.e. $0{,}0492$), casi el doble y con un error estándar catorce veces mayor; que la primera etapa tiene $F=16{,}76$ y $R^2$ parcial $0{,}0055$, con un instrumento relevante pero no fuerte (cerca de una universidad se estudian $0{,}337$ años más, $t=4{,}09$); que la prueba de Durbin no rechaza la exogeneidad de la educación ($1{,}54$, $p=0{,}214$) justamente porque el estimador VI es tan impreciso; que con dos instrumentos (`nearc4` y `nearc2`) el efecto sube a $0{,}1608$ con $F=9{,}48$, por debajo de $10$, y Sargan no rechaza ($2{,}65$, $p=0{,}103$); y que con la educación de los padres, en la submuestra de $2\,220$ personas, MCO da $0{,}0761$, el instrumento $0{,}0999$ (e.e. $0{,}0127$), $F=128{,}2$ y Sargan $2{,}05$ ($p=0{,}152$). Si `plt.show()` no abre ventana, mira `iv_educacion.png`.

## Instrumentos débiles y la regla del F mayor que 10

Un instrumento **débil** (*weak instrument*) es el que se correlaciona poco con el regresor endógeno. La consistencia del teorema [Teorema 7.5](https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html#eco07-vi-cons) se mantiene mientras la correlación no sea exactamente cero, pero en la práctica, con $n$ finito, un instrumento débil hace dos daños.

Primero, **el estimador queda sesgado hacia MCO**. Cuando la correlación entre $z$ y $x$ tiende a cero, $\hat\beta_{VI}=\operatorname{Cov}(z,y)/\operatorname{Cov}(z,x)$ se vuelve un cociente de dos números pequeños y ruidosos: sin esperanza finita en el caso de un instrumento, y con la mediana en el límite de MCO. Segundo, **la distribución se ensancha** y sus colas dan valores absurdos. Además, una violación pequeña de la exogeneidad (una $\operatorname{Cov}(z,u)$ chica) se amplifica al dividir por una covarianza chica, como muestra el último laboratorio del capítulo.

**Observación 7.8** (el límite de un instrumento sin relevancia). En el modelo simulado de los laboratorios, $x=\pi z+e$ con $\operatorname{Corr}(e,u)=\kappa$ y $\operatorname{Var}(x)=\pi^2+1$. Cuando $\pi\to0$, la mediana de $\hat\beta_{VI}$ se acerca a $\beta+\kappa$, que es el límite de MCO ($\beta+\kappa/(\pi^2+1)$ con $\pi=0$). Se enuncia sin demostrar: sale de la distribución del cociente de dos normales correlacionadas.

¿Cuánta relevancia basta? Staiger y Stock (1997) proponen mirar el **estadístico $F$ de la primera etapa** (*first-stage F-statistic*) contra la hipótesis de que los coeficientes de los instrumentos excluidos son cero. La regla práctica es desconfiar si **$F<10$** y pedir **$F>10$**; Stock y Yogo (2005) dieron después valores críticos más finos, que dependen del número de instrumentos. Es una regla de dedo, no una prueba exacta.

Se calcula $F$ de la primera etapa, no el $t$ de una sola variable: si hay $m_1$ instrumentos excluidos, $F$ contrasta que sus $m_1$ coeficientes son cero, y con un solo instrumento $F=t^2$. Con las dos lluvias, $F=512{,}6$. Con los datos de Card, $F=16{,}76$ para `nearc4` ($t^2=4{,}09^2$), pasa la regla de $10$ con poco margen; con `nearc4` y `nearc2` baja a $9{,}48$. La relación con el $R^2$ parcial $\rho^2$ de los instrumentos es $F=\dfrac{\rho^2}{1-\rho^2}\cdot\dfrac{n-k_1}{m_1}$, con $k_1$ el número de coeficientes de la primera etapa (todas las columnas de la primera etapa, incluido el instrumento: constante, controles e instrumentos). Esa es la convención clásica; `linearmodels` divide la suma de cuadrados entre $n$ y no entre $n-k_1$, y por eso informa $526{,}3$ donde la fórmula da $521{,}2$. El $R^2$ parcial de `nearc4` es de $0{,}0055$: un instrumento puede ser estadísticamente significativo y aun así débil.

*Diagrama: **El instrumento débil se aplana hacia MCO.** Mediana (línea) y banda del 5 al 95 % del estimador VI en 1 000 muestras de $n=100$ (semilla 2026), con $\beta=1$ y $\kappa=0{,}5$, para valores decrecientes de la fuerza $\pi$, contra el $F$ medio de la primera etapa. Con $F$ cerca de $100$ la banda va de $0{,}82$ a $1{,}15$; con $F\approx7$ ya abarca de $-0{,}42$ a $1{,}61$; con $F\approx2$ la mediana es $1{,}23$, casi a medio camino del sesgo de MCO.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html#07-diagrama-6))

> **Laboratorio interactivo: Debilita el instrumento y mira cómo la distribución del estimador IV se ensancha y se sesga**
>
> Con 1 000 muestras de $n=100$ (semilla 2026) mueves la fuerza del instrumento $\pi$ de $1$ a $0{,}05$ en el mismo modelo del primer laboratorio, con $\kappa=0{,}5$. Ves el histograma del estimador por instrumentos (recortado al rango visible), su mediana, la media de MCO y la fracción de muestras con $F<10$. Antes de bajar $\pi$, apuesta con qué $\pi$ la mediana del estimador VI deja de estar cerca de $1$. ¿Qué pasa con las colas? ¿Con qué $F$ medio la mediana se corre? ¿Es mejor usar MCO cuando el instrumento es muy débil?
>
> Modelo y = βx + u con β = 1 y x = πz + e; la correlación entre e y u es κ. Con π grande el estimador VI se centra en 1; con π chico se ensancha y su mediana camina hacia el límite de MCO, 1 + κ. Se dibuja entre −3 y 5; lo que cae fuera se cuenta en la lectura.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html#07-lab-3

Con $\pi=1$ el $F$ medio es $103{,}4$ y la mediana del estimador es $0{,}999$. Con $\pi=0{,}5$ el $F$ medio baja a $26{,}6$ y con $\pi=0{,}25$ a $7{,}5$: el $74\,\%$ de las muestras cae bajo $10$, la mediana sigue en $1{,}000$ y los percentiles $5$ y $95$ van de $-0{,}42$ a $1{,}61$. Con $\pi=0{,}1$ el $F$ medio es $2{,}1$ y la mediana $1{,}23$; con $\pi=0{,}05$, $1{,}3$ y $1{,}40$. MCO promedia $1{,}25$ cuando el instrumento es fuerte y se acerca a $1{,}5$ cuando es débil. La moraleja práctica: se informa siempre el $F$ de la primera etapa, y si es bajo, mejor un instrumento más relevante que un método más sofisticado.

## Prueba de Hausman de endogeneidad y prueba de Sargan de sobreidentificación

Si el regresor resultara exógeno, MCO sería preferible: es más preciso. ¿Cómo decidir entre MCO y VI? La **prueba de Hausman** (*Hausman test*) compara los dos estimadores. Si $x$ es exógena, los dos son consistentes y deben parecerse; si es endógena, MCO converge a otro valor y la diferencia es grande.

**Lema 7.9** (varianza de la diferencia). Sea $\hat\beta_0$ un estimador eficiente bajo $H_0$ y $\hat\beta_1$ otro consistente bajo $H_0$ y bajo la alternativa. Bajo $H_0$, $\operatorname{Cov}(\hat\beta_0,\hat\beta_1)=\operatorname{Var}(\hat\beta_0)$ y por tanto $\operatorname{Var}(\hat\beta_1-\hat\beta_0)=\operatorname{Var}(\hat\beta_1)-\operatorname{Var}(\hat\beta_0)$.

**Demostración · [Lema 7.9](https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html#eco07-hausman).** Sea $q=\hat\beta_1-\hat\beta_0$ y, para un escalar $a$, $\hat\beta_a=\hat\beta_0+aq$, que también es consistente bajo $H_0$. Su varianza es $\operatorname{Var}(\hat\beta_0)+2a\operatorname{Cov}(\hat\beta_0,q)+a^2\operatorname{Var}(q)$. Como $\hat\beta_0$ es eficiente, $a=0$ la minimiza; la derivada en $a=0$ debe anularse, y es $2\operatorname{Cov}(\hat\beta_0,q)$. Entonces $\operatorname{Cov}(\hat\beta_0,q)=0$, es decir $\operatorname{Cov}(\hat\beta_0,\hat\beta_1)=\operatorname{Var}(\hat\beta_0)$. Luego $\operatorname{Var}(q)=\operatorname{Var}(\hat\beta_1)+\operatorname{Var}(\hat\beta_0)-2\operatorname{Cov}(\hat\beta_0,\hat\beta_1)=\operatorname{Var}(\hat\beta_1)-\operatorname{Var}(\hat\beta_0)$. $\blacksquare$

∎

Con $\hat\beta_0=\hat\beta_{MCO}$ (eficiente si $x$ es exógena) y $\hat\beta_1=\hat\beta_{VI}$, el estadístico es

$$
H=(\hat\beta_{VI}-\hat\beta_{MCO})^\top\bigl[\widehat{\operatorname{Var}}(\hat\beta_{VI})-\widehat{\operatorname{Var}}(\hat\beta_{MCO})\bigr]^{-1}(\hat\beta_{VI}-\hat\beta_{MCO}),\tag{7.2}
$$

que bajo la nula se distribuye $\chi^2$ con tantos grados de libertad como regresores se sospechan endógenos. Con $\hat\sigma^2$ de MCO en las dos varianzas, la demanda del café da $H=175{,}3$ ($p<10^{-39}$): el precio es endógeno. En la práctica se usa la versión (asintóticamente equivalente) de **regresión aumentada** (Durbin, Wu): se guarda el residuo $\hat v$ de la primera etapa y se agrega a la ecuación original; si su coeficiente es distinto de cero, $x$ es endógena. Aquí $\hat v$ tiene coeficiente $0{,}878$ y $t=20{,}14$; $t^2=405{,}7$ es el estadístico de Wu-Hausman, y el de Durbin vale $177{,}0$. Los tres (Hausman $175{,}3$, Durbin $177{,}0$ y Wu-Hausman $405{,}7$) no coinciden en esta muestra: solo son equivalentes asintóticamente y bajo la hipótesis nula de exogeneidad, y por eso sus valores difieren aunque la conclusión sea la misma. Con los datos de Card, el de Durbin es $1{,}54$ ($p=0{,}214$): con ese instrumento no hay evidencia de que la educación sea endógena. Pero no rechazar no prueba exogeneidad: el estimador VI es tan impreciso ($0{,}0492$) que la prueba tiene poca potencia.

*Diagrama: **MCO o instrumentos: la decisión en orden.** Primero, ¿hay una razón económica para sospechar endogeneidad? Segundo, ¿el instrumento es relevante ($F>10$ en la primera etapa)? Si no, no sigas: busca otro. Tercero, estima por VI y por MCO y aplica Hausman. Si no rechaza, MCO es consistente y más preciso; si rechaza, usa VI. Cuarto, si hay más instrumentos que regresores, Sargan: si rechaza, algún instrumento falla. Con el café: $F=512{,}6$, Hausman rechaza ($175{,}3$) y Sargan no ($0{,}258$, $p=0{,}611$).* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html#07-diagrama-7))

> **Laboratorio interactivo: Prueba de Hausman: vuelve exógeno o endógeno el regresor y mira el estadístico comparar MCO con variables instrumentales**
>
> Con $\kappa$ (la endogeneidad) en un deslizador, simulas una muestra de $n=200$ (semilla 2026) y ves las dos estimaciones con su intervalo del 95 %, el valor de $H$ y la decisión al 5 % ($\chi^2_1$: $3{,}84$). Debajo, el histograma de $H$ en 1 000 muestras y el porcentaje de rechazos. Antes de mover nada, apuesta qué fracción rechaza con $\kappa=0$. ¿Con qué $\kappa$ casi siempre rechaza? ¿Qué pasa con el rechazo si el instrumento es débil?
>
> Modelo y = βx + u con β = 1, x = πz + e; κ es la correlación entre e y u. El estadístico es H = (b_VI − b_MCO)² / (Var_VI − Var_MCO), con la varianza de MCO en las dos. Bajo la nula (κ = 0) sigue una χ² con un grado de libertad. La primera muestra se dibuja a la izquierda; las 1 000 muestras, a la derecha.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html#07-lab-4

Con $\kappa=0$ la prueba rechaza el $4{,}8\,\%$ de las veces (el tamaño nominal es $5\,\%$) y con $\kappa=0{,}5$ rechaza el $100\,\%$.

La segunda prueba es para cuando sobran instrumentos. Si $m>k$, hay $m-k$ **restricciones de sobreidentificación** (*overidentifying restrictions*): se puede estimar con subconjuntos distintos de instrumentos y si todos son válidos las estimaciones deben coincidir. La **prueba de Sargan** (*Sargan test*) lo contrasta con los residuos del estimador MC2E: se regresan sobre todos los instrumentos $Z$ y

$$
J=n\,R^2_{aux}\ \xrightarrow{\ d\ }\ \chi^2_{m-k}\quad\text{bajo }H_0:\ \operatorname{E}[z_iu_i]=0\tag{7.3}
$$

(se enuncia, sin demostrar; el método generalizado de momentos de la próxima sección da una forma que no exige homocedasticidad). En el café, con las dos lluvias y un solo regresor endógeno, hay una restricción de más: $J=0{,}258$ ($p=0{,}611$, $\chi^2_1$): no se rechaza que las dos lluvias dan lo mismo. Con Card, `nearc4` y `nearc2` dan $2{,}65$ ($p=0{,}103$) y los padres $2{,}05$ ($p=0{,}152$).

Hay dos precauciones con Sargan. Se necesita al menos un instrumento válido: si todos fallan **de la misma manera**, la prueba no lo ve. Y con $m=k$ no hay prueba posible: la exogeneidad solo se argumenta.

> **Laboratorio interactivo: Contraejemplo: viola poco a poco la exogeneidad del instrumento y mira el estimador IV sesgarse más que MCO**
>
> Con $\operatorname{Cov}(z,u)=\delta$ en un deslizador (de $0$ a $0{,}3$), en 1 000 muestras de $n=200$ (semilla 2026), con $\pi=0{,}5$ y $\kappa=0{,}3$. Ves el histograma de las dos estimaciones, el límite en probabilidad de cada una (líneas verticales) y el valor de $\delta$ a partir del cual el estimador por instrumentos es peor que MCO. Antes de mover nada, apuesta si con $\delta=0{,}1$ conviene más MCO o VI. ¿Qué pasa si además debilitas el instrumento? ¿Qué te dice eso de la exogeneidad como supuesto?
>
> Modelo y = βx + u con β = 1, u = δz + u*, x = πz + e, κ = 0,3 la correlación entre e y u*. Si δ ≠ 0 el instrumento no es exógeno: Cov(z, u) = δ. Límites: MCO, 1 + (πδ + κ)/(π² + 1); VI, 1 + δ/π. El sesgo de VI supera al de MCO cuando δ > πκ. n = 200, 1 000 muestras.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html#07-lab-5

El resultado detrás del laboratorio es una comparación de sesgos. Con $\operatorname{Cov}(z,u)\ne0$, el mismo cálculo del teorema [Teorema 7.5](https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html#eco07-vi-cons) da $\operatorname{plim}\hat\beta_{VI}=\beta+\operatorname{Cov}(z,u)/\operatorname{Cov}(z,x)$, contra $\beta+\operatorname{Cov}(x,u)/\operatorname{Var}(x)$ de MCO. Pasando a correlaciones, el sesgo de VI supera al de MCO cuando

$$
\frac{|\operatorname{Corr}(z,u)|}{|\operatorname{Corr}(z,x)|}>|\operatorname{Corr}(x,u)| .\tag{7.4}
$$

Un instrumento casi exógeno pero débil puede ser peor que no instrumentar. En el laboratorio con $\pi=0{,}5$ y $\kappa=0{,}3$ el cruce está en $\delta=\pi\kappa=0{,}15$: con $\delta=0{,}1$ la mediana de VI es $1{,}200$ contra $1{,}28$ de MCO (todavía gana VI), y con $\delta=0{,}3$ llega a $1{,}598$ contra $1{,}361$.

*Diagrama: **El sesgo cuando el instrumento no es exógeno.** Límite en probabilidad de MCO (casi plana) y de VI (la de mayor pendiente) contra $\operatorname{Cov}(z,u)=\delta$, con $\pi=0{,}5$ y $\kappa=0{,}3$: MCO crece despacio, de $1{,}24$ a $1{,}36$, y VI crece al doble de pendiente que $\delta$ ($\delta/\pi$) y cruza a MCO en $\delta=\pi\kappa=0{,}15$. Los puntos son las medianas de 1 000 muestras de $n=200$ del laboratorio.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html#07-diagrama-8))

## El método generalizado de momentos como marco común

Todos los estimadores de este capítulo parten de una **condición de momentos** (*moment condition*): una combinación de los datos y del parámetro que vale cero en promedio si el parámetro es el verdadero. Aquí es $\operatorname{E}[z_i(y_i-x_i^\top\beta)]=0$. Su contraparte muestral es $g_n(\beta)=\frac1nZ^\top(y-X\beta)$, con $m$ ecuaciones y $k$ incógnitas. El **método generalizado de momentos** (MGM, *generalized method of moments*, GMM; Hansen, 1982) elige el $\beta$ que acerca $g_n(\beta)$ a cero, midiendo la distancia con una matriz de ponderación $W$ simétrica definida positiva:

$$
\hat\beta_{MGM}(W)=\arg\min_\beta\ g_n(\beta)^\top W\,g_n(\beta).\tag{7.5}
$$

**Proposición 7.10** (VI, MC2E y MCO son casos del MGM). (a) Si $m=k$ y $Z^\top X$ es invertible, cualquier $W$ da $\hat\beta_{VI}$. (b) Con $W=(\frac1nZ^\top Z)^{-1}$, $\hat\beta_{MGM}=\hat\beta_{MC2E}$. (c) Con $Z=X$, es MCO.

**Demostración · [Proposición 7.10](https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html#eco07-mgm-casos).** (a) $g_n(\beta)=0$ tiene la solución $\beta=(Z^\top X)^{-1}Z^\top y$, y ahí el criterio vale cero, su mínimo, para cualquier $W$ definida positiva; esa solución es única porque $Z^\top X$ es invertible. (b) El criterio es $\frac1n(y-X\beta)^\top Z(Z^\top Z)^{-1}Z^\top(y-X\beta)=\frac1n(y-X\beta)^\top P_Z(y-X\beta)$. Se deriva respecto de $\beta$ y se iguala a cero: $X^\top P_Z(y-X\beta)=0$, es decir $\beta=(X^\top P_ZX)^{-1}X^\top P_Zy$. (c) Con $Z=X$, $P_Z=P_X$ y la condición del caso (b) se reduce a $X^\top(y-X\beta)=0$, las ecuaciones normales. $\blacksquare$

∎

Cuando hay sobreidentificación, la elección de $W$ importa. El resultado de Hansen: la matriz que da la menor varianza asintótica es $W=S^{-1}$, con $S=\operatorname{E}[u_i^2z_iz_i^\top]$ la covarianza de los momentos (se enuncia). Con errores homocedásticos, $S=\sigma^2\operatorname{E}[z_iz_i^\top]$ y $S^{-1}\propto(Z^\top Z)^{-1}$: **MC2E es el MGM óptimo bajo homocedasticidad**. Con heterocedasticidad, el MGM con $\hat S$ estimada en una primera pasada es más eficiente. Y el valor mínimo del criterio, $J=n\,g_n(\hat\beta)^\top\hat S^{-1}g_n(\hat\beta)$, es la versión robusta de la prueba de Sargan, con la misma distribución $\chi^2_{m-k}$.

*Diagrama: **Una familia, una idea.** Cada estimador resuelve «acercar el promedio de $z_iu_i$ a cero»: MCO con los regresores como instrumentos, VI con tantos instrumentos como regresores, MC2E con la ponderación $(Z^\top Z)^{-1}$, y MGM con la ponderación óptima $S^{-1}$. A la derecha, la demanda del café con cada uno: $-0{,}707$, $-0{,}919$, $-0{,}911$ y $-0{,}915$.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html#07-diagrama-9))

Con los datos del mercado semanal y las dos lluvias, el MGM con matriz robusta da $-0{,}915$ (e.e. $0{,}029$) y $J=0{,}345$ ($p=0{,}557$); el MC2E con errores estándar robustos tiene error estándar $0{,}030$, casi el mismo. Es la señal de que con estos datos la heterocedasticidad es leve y el estimador de dos etapas ya es casi óptimo.

*Diagrama: **El cap. 7 en una página.** Un regresor endógeno (omisión, medida o simultaneidad) hace inconsistente a MCO. Un instrumento relevante ($F>10$) y exógeno permite aislar la variación limpia: VI y MC2E. Hausman dice si hacía falta, Sargan si los instrumentos sobrantes se contradicen, y el MGM reúne los estimadores. El café pasó de $-0{,}707$ (MCO) a $-0{,}911$ (MC2E), cerca del $-0{,}90$ con que se simularon los datos.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html#07-diagrama-10))

## Ejercicios

**Ejercicio 7.1** ★☆☆. En un modelo con un regresor, $\operatorname{Var}(x)=4$, $\operatorname{Cov}(x,u)=0{,}6$ y $\beta=2$. ¿A qué converge la pendiente de MCO? Y si $\operatorname{Var}(x)$ se duplica por una fuente exógena, con la misma $\operatorname{Cov}(x,u)$, ¿qué cambia?

**Pista.** Usa el teorema [Teorema 7.1](https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html#eco07-incons): el sesgo es $\operatorname{Cov}(x,u)/\operatorname{Var}(x)$.

**Solución.** $\operatorname{plim}\hat\beta=2+0{,}6/4=2{,}15$. Si $\operatorname{Var}(x)=8$ con la misma covarianza, el sesgo baja a $0{,}075$ y el límite es $2{,}075$: más variación exógena en $x$ diluye la contaminación.

**Ejercicio 7.2** ★☆☆. El ingreso de los hogares tiene desviación típica $1\,437{,}9$ pesos y se mide con un error de desviación $718{,}9$. Calcula la confiabilidad y el valor al que converge la pendiente si la verdadera es $0{,}003795$.

**Pista.** Usa la ecuación [(7.1)](https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html#eq:eco07-atenua) con varianzas, no con desviaciones.

**Solución.** $\lambda=1/(1+0{,}25)=0{,}80$, porque $718{,}9^2/1\,437{,}9^2=0{,}25$. La pendiente converge a $0{,}8\times0{,}003795=0{,}003036$.

**Ejercicio 7.3** ★☆☆. En los datos de Card, los que crecieron cerca de una universidad de cuatro años ganan $0{,}1559$ más en logaritmos y estudian $0{,}829$ años más. Calcula el estimador de Wald e interprétalo. ¿Por qué difiere de $0{,}1323$, el de la práctica?

**Pista.** El estimador de Wald es el cociente de la forma reducida y la primera etapa; la práctica agrega controles.

**Solución.** $0{,}1559/0{,}829=0{,}188$: cada año más de educación, inducido por la cercanía de una universidad, sube el salario cerca de un $19\,\%$. Con los controles (experiencia, raza, región urbana y sur) el estimador baja a $0{,}1323$: parte de la diferencia de salarios entre los dos grupos es de composición.

**Ejercicio 7.4** ★☆☆. Con $n=311$ y los instrumentos de la demanda del café, la regresión auxiliar de los residuos de MC2E sobre $Z$ tiene $R^2=0{,}000830$. Calcula $J$ y decide al 5 % (crítico $\chi^2_1$: $3{,}84$).

**Pista.** $J=nR^2_{aux}$, con $m-k=1$ grado de libertad.

**Solución.** $J=311\times0{,}000830=0{,}258$, menor que $3{,}84$: no se rechaza. Es el valor de Sargan del texto.

**Ejercicio 7.5** ★★☆. Demuestra que, en regresión simple con constante, $\hat\beta_{VI}=\widehat{\operatorname{Cov}}(z,y)/\widehat{\operatorname{Cov}}(z,x)$, y que si $z$ es binaria es el estimador de Wald: $(\bar y_1-\bar y_0)/(\bar x_1-\bar x_0)$.

**Pista.** Con datos centrados, $Z^\top X=\sum(z_i-\bar z)(x_i-\bar x)$. Para $z$ binaria, $\sum(z_i-\bar z)y_i=n_1(1-\bar z)(\bar y_1-\bar y_0)$ con $\bar z=n_1/n$.

**Solución.** Con la constante, el estimador VI de la pendiente es $\sum(z_i-\bar z)y_i\big/\sum(z_i-\bar z)x_i$, el cociente de covarianzas muestrales. Con $z$ binaria y $n_1$ unos, $\sum(z_i-\bar z)y_i=n_1\bar y_1-n_1\bar y=n_1(1-n_1/n)(\bar y_1-\bar y_0)$, porque $\bar y=(n_1\bar y_1+n_0\bar y_0)/n$. El mismo cálculo vale para $x$, y el factor común $n_1(1-n_1/n)$ se cancela. Queda $(\bar y_1-\bar y_0)/(\bar x_1-\bar x_0)$.

**Ejercicio 7.6** ★★☆. En MC2E con $X=(x_1,x_2)$, $x_1$ exógena y $x_2$ endógena, los residuos correctos son $e=y-X\hat\beta$ y los de la segunda etapa hecha a mano son $e_2=y-\hat X\hat\beta$. Demuestra que $e=e_2-\hat\beta_2\hat v_2$, con $\hat v_2$ el residuo de la primera etapa de $x_2$, y explica por qué la varianza de $e_2$ no estima $\sigma^2$.

**Pista.** Escribe $X=\hat X+M_ZX$ con $M_Z=I-P_Z$ y mira qué columnas de $M_ZX$ no son cero.

**Solución.** $X-\hat X=M_ZX$ tiene ceros en las columnas exógenas, porque están en $Z$ y $M_Z$ las anula, y en la de $x_2$ vale $\hat v_2=M_Zx_2$, el residuo de la primera etapa. Entonces $e=y-X\hat\beta=y-\hat X\hat\beta-\hat\beta_2\hat v_2=e_2-\hat\beta_2\hat v_2$. Como $y=X\beta+u=\hat X\beta+\beta_2\hat v_2+u$, el residuo de la segunda etapa estima $u+\beta_2v_2$, no $u$: su varianza es $\sigma^2+\beta_2^2\operatorname{Var}(v_2)+2\beta_2\operatorname{Cov}(u,v_2)$, y con endogeneidad $\operatorname{Cov}(u,v_2)\ne0$. Usar $e_2$ para $\hat\sigma^2$ da errores estándar equivocados, para más o para menos según el signo.

**Ejercicio 7.7** ★★★. Demuestra que con $\operatorname{Cov}(z,u)=\delta\ne0$ el estimador VI converge a $\beta+\operatorname{Cov}(z,u)/\operatorname{Cov}(z,x)$ y que su límite está más lejos de $\beta$ que el de MCO si y solo si $|\operatorname{Corr}(z,u)|/|\operatorname{Corr}(z,x)|>|\operatorname{Corr}(x,u)|$.

**Pista.** Divide el numerador y el denominador de cada sesgo por $\sigma_x\sigma_u$ y por $\sigma_z\sigma_u$. El sesgo de MCO es $\operatorname{Corr}(x,u)\,\sigma_u/\sigma_x$.

**Solución.** $\hat\beta_{VI}-\beta=(\sum z_iu_i)/(\sum z_ix_i)\to\operatorname{Cov}(z,u)/\operatorname{Cov}(z,x)$ por la ley de los grandes números y Slutsky. En correlaciones, $\operatorname{Cov}(z,u)/\operatorname{Cov}(z,x)=\operatorname{Corr}(z,u)\sigma_u/(\operatorname{Corr}(z,x)\sigma_x)$, y el sesgo de MCO es $\operatorname{Corr}(x,u)\sigma_u/\sigma_x$. El sesgo de VI es mayor en valor absoluto si y solo si $|\operatorname{Corr}(z,u)|/|\operatorname{Corr}(z,x)|>|\operatorname{Corr}(x,u)|$, que es la ecuación [(7.4)](https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html#eq:eco07-peor). $\blacksquare$

**Ejercicio 7.8** ★★★. Con `numpy` (semilla `np.random.default_rng(2026)`), simula 1 000 muestras de $n=100$ de $x=0{,}25z+e$, $e=0{,}5u^{*}+\sqrt{0{,}75}\,w$, $y=x+u^{*}$ con $z$, $u^{*}$ y $w$ normales estándar. Calcula en cada muestra la pendiente de MCO sin constante, la de VI con $z$ y el $F$ de la primera etapa. Informa la media de MCO, la mediana de VI, el $F$ medio y cuántas muestras tienen $F<10$.

**Pista.** $\hat\beta_{MCO}=x^\top y/x^\top x$, $\hat\beta_{VI}=z^\top y/z^\top x$, y $F=\hat\pi^2z^\top z/\hat\sigma^2_v$ con $\hat\pi=z^\top x/z^\top z$ y $\hat\sigma_v^2$ la varianza de los residuos de la primera etapa.

**Solución.** Con esa semilla en `numpy` sale: MCO promedia $1{,}475$, la mediana de VI es $1{,}019$, el $F$ medio es $7{,}35$ y el $73\,\%$ de las muestras tiene $F<10$; los percentiles 5 y 95 de VI son $-0{,}22$ y $1{,}60$ (con la semilla del laboratorio, que usa otro generador, salen cifras cercanas). El sesgo de MCO es el de la fórmula, $\kappa/(\pi^2+1)=0{,}47$, y VI está centrada pero dispersa.

## Con la IA

### Prompt para la IA: Revisa mi instrumento antes de usarlo

```
Quiero estimar el efecto de X sobre Y con la variable Z como instrumento. Te cuento el contexto: qué es X, Y y Z, cómo se midió cada una y qué otras variables incluyo. Dime, en orden: qué fuente de endogeneidad hace sospechosa a X (omitida, medida o simultaneidad); por qué Z podría ser relevante y qué F de primera etapa esperarías; qué historia habría que contar para que Z no afecte a Y directamente; qué otros caminos de Z a Y se te ocurren; y qué prueba de sobreidentificación podría haber si tuviera un segundo instrumento. Si algo falta para concluir, dime qué.
```

## La idea clave

Si una variable explicativa se correlaciona con el error (por una omisión, un error de medida o la simultaneidad), MCO converge a $\beta+Q^{-1}q$ y no a $\beta$; con error de medida el coeficiente se atenúa por la confiabilidad $\lambda=\sigma_*^2/(\sigma_*^2+\sigma_e^2)$. Un instrumento relevante y exógeno permite usar solo la parte de la variable que se mueve por razones ajenas al error: $\hat\beta_{VI}=(Z^\top X)^{-1}Z^\top y$ es consistente y MC2E es la regresión sobre $\hat X=P_ZX$. Los instrumentos débiles (con $F<10$) se sesgan hacia MCO y se dispersan; Hausman dice si hacía falta instrumentar, Sargan si los instrumentos de más se contradicen, y el MGM reúne todos los estimadores. En el mercado semanal de La Capital la elasticidad pasa de $-0{,}707$ con MCO a $-0{,}911$ con las dos lluvias.

*Un instrumento mueve la variable explicativa sin tocar el error, y esa variación limpia es la que identifica el efecto.*

## Pruébate

### Pruébate

- **¿A qué converge la pendiente de MCO si $\operatorname{Cov}(x,u)\ne0$?**
  Respuesta: A $\beta+\operatorname{Cov}(x,u)/\operatorname{Var}(x)$ en regresión simple, y a $\beta+Q^{-1}q$ en general; no se corrige con más datos.
- **¿Hacia dónde empuja el error de medida en el regresor?**
  Respuesta: Hacia cero: la pendiente converge a $\lambda\beta$, con la confiabilidad $\lambda=\sigma_*^2/(\sigma_*^2+\sigma_e^2)$.
- **¿Qué dos condiciones debe cumplir un instrumento?**
  Respuesta: Relevancia, $\operatorname{Cov}(z,x)\ne0$, y exogeneidad (incluida la exclusión), $\operatorname{Cov}(z,u)=0$; solo la primera se comprueba con datos.
- **¿Por qué MC2E es VI?**
  Respuesta: Porque $X^\top P_ZX=\hat X^\top X=\hat X^\top\hat X$: es VI con $\hat X$ como instrumento y la regresión de $y$ sobre $\hat X$.
- **¿Qué hace un instrumento débil?**
  Respuesta: Sesga a MC2E hacia MCO y ensancha su distribución; la regla práctica pide $F>10$ en la primera etapa.
- **¿Qué contrasta Hausman y qué contrasta Sargan?**
  Respuesta: Hausman, que MCO y VI coinciden (el regresor es exógeno); Sargan, que los $m-k$ instrumentos de más son compatibles con los demás.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué estima realmente VI cuando el efecto del tratamiento es distinto en cada persona (el efecto local promedio, *local average treatment effect*, LATE, de Imbens y Angrist)?
   Pista: busca «LATE local average treatment effect compliers».
2. ¿Qué es la prueba de Anderson y Rubin y por qué sirve con instrumentos débiles?
   Pista: busca «Anderson-Rubin test weak instruments confidence set».
3. ¿Qué es el estadístico F efectivo de Olea y Pflueger y cuándo reemplaza a la regla de 10?
   Pista: busca «Olea Pflueger effective F-statistic».
4. ¿Qué es un instrumento de tipo Bartik o de «shift-share»?
   Pista: busca «Bartik instrument shift-share».
5. ¿Cómo se parece una regresión discontinua a un estimador de variables instrumentales?
   Pista: busca «fuzzy regression discontinuity instrumental variables».

## Para saber más

### Para saber más

- [Instrumental variables estimation](https://en.wikipedia.org/wiki/Instrumental_variables_estimation) · definición, condiciones y ejemplos, en inglés
- [Generalized method of moments](https://en.wikipedia.org/wiki/Generalized_method_of_moments) · el MGM de Hansen, en inglés
- [Hausman specification test](https://en.wikipedia.org/wiki/Hausman_specification_test) · la prueba y sus usos, en inglés
- [Sargan–Hansen test](https://en.wikipedia.org/wiki/Sargan%E2%80%93Hansen_test) · la prueba de sobreidentificación, en inglés
- [linearmodels: modelos de variables instrumentales](https://bashtage.github.io/linearmodels/) · IV2SLS, IVLIML e IVGMM de la práctica
- [Econometrics with R: instrumental variables regression](https://www.econometrics-with-r.org/12-ivr.html) · el mismo método con AER::ivreg, de libre acceso, en inglés
- [wooldridge en PyPI](https://pypi.org/project/wooldridge/) · los datos de Card y los demás de Introductory Econometrics

---

# Modelos dinámicos: rezagos distribuidos, expectativas y ajuste parcial

*La demanda estática del café del cap. 2 da una elasticidad precio de −0,393, y sus residuos delatan una dinámica omitida (estadístico de Durbin-Watson, DW, de 1,019). Con un rezago de cada variable, el modelo ARDL(1,1,1) (*autoregressive distributed lag*, rezagos distribuidos autorregresivos) estima un multiplicador de impacto del precio de −0,057 y uno de largo plazo de −0,451, un efecto de largo plazo del ingreso de 0,656 y una velocidad de ajuste de 0,400 por trimestre: el consumo cierra 40 % de la distancia a su nivel deseado cada trimestre. El capítulo deduce los multiplicadores de un rezago distribuido finito, la transformación de Koyck y su rezago medio λ/(1−λ), las expectativas adaptativas y el ajuste parcial (la misma ecuación estimable con errores distintos), y demuestra por qué los mínimos cuadrados ordinarios (MCO) son inconsistentes cuando hay una dependiente rezagada y errores autocorrelacionados: con φ = 0,6 y ρ = 0,5 converge a 0,846.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html.

El material de Matemática está en proceso de curado: puede tener errores.

En el [cap. 2](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html) la demanda de café se estimó como si el consumo de este trimestre respondiera por completo al precio y al ingreso de este trimestre, y en el [cap. 6](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html) los residuos mostraron que esa suposición es falsa: tenían un estadístico DW (de Durbin-Watson) de $1{,}019$ y la autocorrelación avisaba de **dinámica omitida**. Este capítulo la incluye. Se usa la tabla trimestral (120 trimestres, 1995T1 a 2024T4), con $q$ el logaritmo del consumo, $p$ el del precio, $y$ el del ingreso y $T_2,T_3,T_4$ las ficticias de estación del cap. 2. Para evitar choques con el cap. 7, en las demostraciones genéricas la variable explicativa es $x_t$ y la dependiente $y_t$; en el café son $y_t$ (el ingreso) y $q_t$ (el consumo), y el capítulo avisa cuando se pasa de uno a otro.

El capítulo escribe el **operador de retardo** (*lag operator*) con $L$: $Lx_t=x_{t-1}$ y $\Delta=1-L$. Es el mismo operador que [Series de tiempo](https://aaramirez.github.io/mate-series-de-tiempo/01-nociones-basicas.html) escribe $B$; en econometría la tradición es $L$.

> **Imagínalo así.** Subes el termostato de un cuarto frío. El aire no salta a la temperatura nueva: cada hora cierra una fracción de la distancia que le falta, y el cuarto llega primero casi hasta ahí y después despacio. Si preguntas «¿cuánto cambia la temperatura hoy por subir el termostato?» y «¿cuánto cambiará al final?», recibes dos respuestas distintas: la de **impacto** y la de **largo plazo**. Una ecuación que mezcla las dos da una sola cifra, que no describe ninguna.

## El papel del tiempo y de los rezagos en economía

Una variable económica rara vez responde de inmediato. Hay tres razones. **Psicológicas** (*habit persistence*): el consumidor mantiene el hábito aunque suba el precio del café. **Tecnológicas**: una tostadora que quiere más capacidad tarda en comprar y montar una máquina. **Institucionales**: los contratos, los precios de lista y los impuestos cambian de a trozos. En todos los casos el efecto de un cambio en $x$ se reparte en varios periodos.

*Diagrama: **Un cambio en el tiempo, un efecto repartido.** El ingreso sube una vez, en el trimestre 0 (flecha superior). La respuesta del consumo se reparte en el trimestre 0 (impacto), el 1, el 2 y los siguientes, y la suma de los efectos es el efecto de largo plazo. Debajo, los dos usos del modelo: el multiplicador de impacto responde a «¿cuánto cambia hoy?» y el de largo plazo a «¿cuánto cambia cuando todo se ajustó?».* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html#08-diagrama-1))

El modelo dinámico más simple es el **rezago distribuido** (*distributed lag*): la respuesta depende de $x$ de hoy y de los últimos $m$ periodos. Cuando además $y_{t-1}$ entra como regresor, el modelo se llama **autorregresivo** y cambia la teoría de los mínimos cuadrados ordinarios (*ordinary least squares*, MCO): un regresor deja de ser fijo. Todo el capítulo cabe en esas dos ideas.

## Rezagos distribuidos finitos: multiplicadores de impacto, intermedios y de largo plazo

**Definición 8.1** (rezago distribuido finito). El modelo de **rezago distribuido finito** de orden $m$ es

$$
y_t=\alpha+\beta_0x_t+\beta_1x_{t-1}+\cdots+\beta_mx_{t-m}+u_t=\alpha+\beta(L)x_t+u_t,\qquad \beta(L)=\sum_{j=0}^m\beta_jL^j .\tag{8.1}
$$

El coeficiente $\beta_j$ es el efecto sobre $y_t$ de $x_{t-j}$, y la sucesión $\beta_0,\dots,\beta_m$ se llama **perfil de rezagos** (*lag profile*).

**Proposición 8.2** (multiplicadores). En [(8.1)](https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html#eq:eco08-dl), (a) un aumento de una unidad de $x$ solo en el periodo $s$ cambia $y_{s+j}$ en $\beta_j$; el **multiplicador de impacto** (*impact multiplier*) es $\beta_0$. (b) Un aumento permanente de una unidad desde $s$ cambia $y_{s+k}$ en $\sum_{j=0}^{k}\beta_j$ (el **multiplicador intermedio** de $k$ periodos), que desde $k=m$ vale $\beta(1)=\sum_{j=0}^m\beta_j$, el **multiplicador de largo plazo** (*long-run multiplier*).

**Demostración · [Proposición 8.2](https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html#eco08-mult).** (a) Se compara dos trayectorias de $x$ que difieren en $\delta=1$ solo en $s$. El único término de $y_{s+j}$ que cambia es $\beta_jx_{s}$, porque $x_s$ aparece en $y_{s+j}$ solo con el coeficiente $\beta_j$. (b) Con un aumento permanente, $x_{s+k-j}$ aumenta en $1$ para todos los $j$ tales que $s+k-j\ge s$, es decir $j\le k$, y no cambia para $j>k$. Entonces $y_{s+k}$ cambia en $\sum_{j\le k}\beta_j$. Para $k\ge m$ entran todos los coeficientes. $\blacksquare$

∎

Estimar un perfil libre tiene un problema práctico: $x_t,x_{t-1},\dots$ son casi la misma serie. Con el ingreso trimestral y cuatro rezagos (116 trimestres, con el precio sin rezagos y las ficticias), las correlaciones del ingreso con sus rezagos 1, 2 y 4 son $0{,}998$, $0{,}996$ y $0{,}990$, y los factores de inflación de la varianza pasan de $220$. Los coeficientes del ingreso son $0{,}457$, $-0{,}086$, $0{,}036$, $0{,}333$ y $-0{,}116$ (e.e. entre $0{,}20$ y $0{,}28$): saltan de signo y ninguno es significativo. Pero su **suma** está bien medida: $0{,}625$ con e.e. $0{,}020$. Individualmente no se puede separar el efecto de un rezago del otro, aunque el efecto total sí.

*Diagrama: **Los rezagos libres del ingreso: cada coeficiente es incierto, la suma no.** Los cinco coeficientes del ingreso (rezagos 0 a 4) con su intervalo del 95 %: oscilan y los intervalos cruzan el cero; la línea punteada es el efecto de largo plazo, la suma, de $0{,}625$, con e.e. $0{,}020$. Es la colinealidad entre los rezagos: la información alcanza para el total, no para el reparto.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html#08-diagrama-2))

La salida es **imponer una forma** al perfil, con pocos parámetros. Las dos formas clásicas son la geométrica de Koyck y la polinomial de Almon.

## Rezagos de Koyck y polinomiales de Almon

**Koyck** supone que los efectos decaen geométricamente: $\beta_j=\beta_0\lambda^j$ con $0<\lambda<1$ y $j=0,1,2,\dots$ (una cola infinita). El modelo es $y_t=\alpha+\beta_0\sum_{j\ge0}\lambda^jx_{t-j}+u_t$, con dos parámetros en vez de infinitos. Se estima con la **transformación de Koyck**.

**Proposición 8.3** (transformación de Koyck). Si $y_t=\alpha+\beta_0\sum_{j=0}^{\infty}\lambda^jx_{t-j}+u_t$ con $|\lambda|<1$, entonces

$$
y_t=\alpha(1-\lambda)+\lambda y_{t-1}+\beta_0x_t+v_t,\qquad v_t=u_t-\lambda u_{t-1}.\tag{8.2}
$$

El multiplicador de largo plazo es $\beta_0/(1-\lambda)$.

**Demostración · [Proposición 8.3](https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html#eco08-koyck).** Se rezaga la ecuación un periodo y se multiplica por $\lambda$: $\lambda y_{t-1}=\lambda\alpha+\beta_0\sum_{j\ge0}\lambda^{j+1}x_{t-1-j}+\lambda u_{t-1}$. La suma de la derecha es $\sum_{i\ge1}\lambda^{i}x_{t-i}$. Se resta de la original: las sumas se cancelan salvo el primer término, $\beta_0x_t$. Queda $y_t-\lambda y_{t-1}=\alpha(1-\lambda)+\beta_0x_t+u_t-\lambda u_{t-1}$. El multiplicador de largo plazo es $\sum_j\beta_0\lambda^j=\beta_0/(1-\lambda)$, la suma de una serie geométrica. $\blacksquare$

∎

Dos resúmenes del perfil: cuánto tarda en ocurrir el efecto. El **rezago medio** (*mean lag*) es el promedio de los rezagos ponderado por la fracción del efecto total que cae en cada uno, y la **mediana** el rezago en el que ya ocurrió la mitad.

**Proposición 8.4** (rezago medio y mediano de Koyck). Con pesos $w_j=(1-\lambda)\lambda^j$ (los $\beta_j$ divididos entre $\sum\beta_j$), el rezago medio es $\sum_jjw_j=\lambda/(1-\lambda)$. Si el efecto de $j$ se reparte en el intervalo $[j,j+1)$, la fracción del efecto ocurrida antes de $m$ es $1-\lambda^m$, y la **mediana** es $m=-\log2/\log\lambda$.

**Demostración · [Proposición 8.4](https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html#eco08-medio).** Sea $S(\lambda)=\sum_{j\ge0}\lambda^j=1/(1-\lambda)$. Derivando término a término, $\sum_{j\ge1}j\lambda^{j-1}=1/(1-\lambda)^2$, así que $\sum_jj\lambda^j=\lambda/(1-\lambda)^2$. Entonces $\sum_jjw_j=(1-\lambda)\lambda/(1-\lambda)^2=\lambda/(1-\lambda)$. Para la mediana, $\sum_{j<m}w_j=(1-\lambda)(1-\lambda^m)/(1-\lambda)=1-\lambda^m$; igualada a $1/2$ da $\lambda^m=1/2$ y $m=\log(1/2)/\log\lambda$. $\blacksquare$

∎

Con $\lambda=0{,}6$, el efecto de largo plazo es $2{,}5$ veces el de impacto, el rezago medio es $1{,}5$ y la mediana $1{,}36$ trimestres; con $\lambda=0{,}9$ son $10$ veces, rezago medio $9$ y mediana $6{,}58$: el efecto está lejos de terminar.

*Diagrama: **La transformación de Koyck en tres pasos.** Arriba, el modelo con infinitos rezagos y dos parámetros. Primer paso: rezagar un periodo y multiplicar por $\lambda$. Segundo: restar de la ecuación original; las colas infinitas se cancelan. Resultado: una regresión de $y_t$ sobre $y_{t-1}$ y $x_t$, con error $v_t=u_t-\lambda u_{t-1}$, un MA(1) (*moving average* de orden 1, media móvil: el error de hoy mezcla el ruido de hoy con el de ayer) correlacionado con $y_{t-1}$. De ella salen $\hat\lambda$ (el coeficiente de $y_{t-1}$) y el multiplicador $\hat\beta_0/(1-\hat\lambda)$.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html#08-diagrama-3))

*Diagrama: **El perfil de Koyck según λ.** Los pesos $\beta_j=\beta_0\lambda^j$ para $\lambda=0{,}3$, $0{,}6$ y $0{,}9$, con $\beta_0=0{,}262$ (el impacto del ingreso en el café). Con $\lambda=0{,}3$ casi todo ocurre en el primer trimestre (largo plazo $0{,}374$); con $\lambda=0{,}6$ (cercano al del café) el largo plazo es $0{,}655$; con $\lambda=0{,}9$ el perfil se arrastra más de veinte trimestres y el largo plazo es $2{,}62$.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html#08-diagrama-4))

> **Laboratorio interactivo: Mueve λ en la transformación de Koyck y mira el perfil de los pesos de los rezagos y el multiplicador de largo plazo**
>
> Con el impacto $\beta_0=0{,}262$ del ingreso sobre el consumo, mueves $\lambda$ de $0$ a $0{,}95$ y ves los pesos $\beta_j=\beta_0\lambda^j$ (barras), el efecto acumulado que sube hacia el largo plazo $\beta_0/(1-\lambda)$ y los marcadores del rezago medio y del mediano. Antes de mover nada, apuesta cuántos trimestres tarda en ocurrir el $90\,\%$ del efecto con $\lambda=0{,}9$. ¿Qué pasa con el largo plazo cuando $\lambda$ se acerca a $1$? ¿Con qué $\lambda$ el rezago medio y el mediano coinciden más?
>
> Perfil de Koyck con el impacto del café β_0 = 0,262. A la izquierda, los pesos del perfil verdadero. A la derecha, el multiplicador de largo plazo estimado con la regresión de Koyck (y sobre su rezago y x) en 200 muestras de 120 trimestres con la semilla que muestra la lectura: cuanto mayor es λ, más se dispersa la estimación.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html#08-lab-1

Con $\lambda=0{,}9$, el $90\,\%$ del efecto ocurre al cabo de $\log(0{,}1)/\log(0{,}9)=21{,}9$ trimestres. Es una de las razones por las que el modelo de Koyck es peligroso cuando $\lambda$ es grande: el multiplicador de largo plazo se vuelve extremadamente sensible a $\hat\lambda$.

**Almon** (Shirley Almon, 1965) hace otra apuesta: el perfil finito $\beta_0,\dots,\beta_m$ sigue un polinomio de grado $d<m$ en el rezago $j$.

$$
\beta_j=a_0+a_1j+a_2j^2+\cdots+a_dj^d,\qquad j=0,\dots,m .\tag{8.3}
$$

Se sustituye en [(8.1)](https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html#eq:eco08-dl) y queda $y_t=\alpha+\sum_{k=0}^da_kz_{kt}+u_t$ con $z_{kt}=\sum_{j=0}^mj^kx_{t-j}$: se estiman $d+1$ coeficientes por MCO y se recuperan los $\beta_j$. Es una regresión con $m-d$ restricciones lineales (que el polinomio de grado $d$ pase por los $m+1$ puntos), así que se contrasta contra el perfil libre con la $F$ de restricciones del [cap. 3](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html). Con los cuatro rezagos del ingreso: el polinomio de grado $2$ da pesos $0{,}303$; $0{,}161$; $0{,}072$; $0{,}036$ y $0{,}052$, que suman $0{,}624$, y su suma de cuadrados de residuos es $0{,}04621$ contra $0{,}04552$ del perfil libre. La $F$ de las dos restricciones vale $0{,}81$ ($p=0{,}450$): el polinomio no empeora el ajuste, y el perfil queda suave en vez de oscilar.

*Diagrama: **Almon contra rezagos libres con el ingreso del café.** Barras: los coeficientes del ingreso con cuatro rezagos libres (oscilantes) y con un polinomio de grado 2. Los dos suman casi lo mismo (alrededor de $0{,}62$), pero Almon reparte el efecto de manera decreciente. Con grado 3 el polinomio ya vuelve a oscilar y su ajuste es casi el del modelo libre.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html#08-diagrama-5))

> **Laboratorio interactivo: Rezagos de Almon: elige el grado del polinomio y mira la forma que impone a los pesos frente a los rezagos estimados libres**
>
> Con un perfil verdadero con joroba (ocho rezagos, de $0{,}05$ a $0{,}30$ y de vuelta) y un regresor muy autocorrelacionado (semilla 2026), estimas los pesos libremente y con un polinomio del grado que elijas (1 a 5). Ves el perfil verdadero, el libre y el de Almon, la suma de cuadrados y el efecto total estimado. Antes de mover el grado, apuesta qué grado mínimo reproduce la joroba. ¿Qué pasa si subes el ruido? ¿Qué pasa con grado 1?
>
> Perfil verdadero con joroba en ocho rezagos (de 0,05 a 0,30 y de vuelta). El regresor es muy persistente (autocorrelación 0,95) y se simulan 120 trimestres con la semilla de la lectura. Con rezagos libres, la colinealidad hace oscilar los coeficientes; Almon ahorra parámetros e impone una forma suave. La F contrasta las restricciones del polinomio contra el perfil libre.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html#08-lab-2

El grado se elige con la $F$ contra el perfil libre y con criterios de información; el largo $m$ también es una decisión: demasiado corto sesga, demasiado largo pierde grados de libertad.

## El modelo de expectativas adaptativas

Muchas decisiones dependen de lo que se **espera**, no de lo que ocurre. El productor planta café según el precio que **espera** para la próxima cosecha, y esa expectativa no se observa. El modelo de **expectativas adaptativas** (*adaptive expectations*) de Cagan y Nerlove la reemplaza por una regla: la expectativa se corrige cada periodo una fracción $\gamma$ del error con que se equivocó.

**Definición 8.5** (expectativas adaptativas). El modelo es $y_t=\alpha+\beta x_t^{*}+u_t$, con $x_t^{*}$ la expectativa (no observada) y la regla

$$
x_t^{*}-x_{t-1}^{*}=\gamma\,(x_t-x_{t-1}^{*}),\qquad 0<\gamma\le1 .\tag{8.4}
$$

Si $\gamma=1$, la expectativa es el dato de hoy; si $\gamma$ es chico, la expectativa tarda en moverse. Resolver la regla da $x_t^{*}=\gamma\sum_{j\ge0}(1-\gamma)^jx_{t-j}$: un promedio con pesos geométricos de todo lo observado, y por eso el modelo es un Koyck disfrazado. La forma estimable:

**Proposición 8.6** (la forma estimable de las expectativas adaptativas). En el modelo de expectativas adaptativas,

$$
y_t=\alpha\gamma+(1-\gamma)\,y_{t-1}+\beta\gamma\,x_t+v_t,\qquad v_t=u_t-(1-\gamma)u_{t-1}.\tag{8.5}
$$

**Demostración · [Proposición 8.6](https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html#eco08-ea-forma).** Se rezaga $y_t=\alpha+\beta x_t^{*}+u_t$ y se multiplica por $(1-\gamma)$: $(1-\gamma)y_{t-1}=(1-\gamma)\alpha+\beta(1-\gamma)x_{t-1}^{*}+(1-\gamma)u_{t-1}$. Restando, $y_t-(1-\gamma)y_{t-1}=\alpha\gamma+\beta\bigl(x_t^{*}-(1-\gamma)x_{t-1}^{*}\bigr)+u_t-(1-\gamma)u_{t-1}$. De la regla [(8.4)](https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html#eq:eco08-ea), $x_t^{*}-(1-\gamma)x_{t-1}^{*}=\gamma x_t$. Se sustituye. $\blacksquare$

∎

El coeficiente de $y_{t-1}$ da $\hat\gamma=1-\hat\lambda$ y el de $x_t$ da $\hat\beta=\hat c/\hat\gamma$, el efecto de largo plazo. El error $v_t$ es un MA(1) correlacionado con $y_{t-1}$ (la sección sobre consistencia lo demuestra), de modo que MCO es inconsistente.

*Diagrama: **La expectativa persigue a la serie.** Una serie que cambia de nivel en el trimestre 20 y las expectativas adaptativas con $\gamma=0{,}2$ (lenta) y $\gamma=0{,}6$ (rápida). La lenta tarda en alcanzar el nuevo nivel (rezago medio $(1-\gamma)/\gamma=4$ trimestres); la rápida cubre el $90\,\%$ de la brecha en tres trimestres. Ninguna se adelanta: la expectativa adaptativa siempre llega tarde a un cambio de tendencia.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html#08-diagrama-6))

> **Laboratorio interactivo: Expectativas adaptativas: mueve el coeficiente de ajuste y mira la expectativa perseguir una serie que cambia de nivel**
>
> Una serie con un escalón (o una tendencia, o un ciclo, a tu elección) y la expectativa $x_t^{*}$ que se corrige una fracción $\gamma$ del error cada trimestre. Ves la serie y la expectativa, los pesos geométricos $\gamma(1-\gamma)^j$ sobre el pasado y el rezago medio. Antes de mover $\gamma$, apuesta cuántos trimestres tarda la expectativa en cubrir la mitad del escalón con $\gamma=0{,}2$. ¿Qué pasa con una tendencia? ¿Con un ciclo?
>
> La expectativa se corrige cada trimestre una fracción γ del error con que se equivocó: x*_t = x*_t−1 + γ(x_t − x*_t−1). Resuelta, es un promedio con pesos γ(1 − γ)^j de lo observado. Con γ pequeño es lenta y suave; con γ = 1 copia el dato. Ante una tendencia queda siempre por detrás.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html#08-lab-3

Con $\gamma=0{,}2$ la mitad del escalón se cubre en $\log(0{,}5)/\log(0{,}8)=3{,}1$ trimestres, es decir en el cuarto; con una tendencia, la expectativa nunca la alcanza y queda siempre por detrás por $(1-\gamma)/\gamma$ trimestres de crecimiento.

## El modelo de ajuste parcial

El **ajuste parcial** (*partial adjustment*) de Nerlove tiene una historia distinta. Hay un nivel **deseado** $y_t^{*}$ (por ejemplo, el consumo que el hogar querría dados el precio y el ingreso de hoy), pero ajustarse cuesta, y solo se cierra una fracción $\delta$ de la brecha cada periodo.

**Definición 8.7** (ajuste parcial). El modelo es $y_t^{*}=\alpha+\beta x_t+u_t$ y $y_t-y_{t-1}=\delta\,(y_t^{*}-y_{t-1})$, con $0<\delta\le1$ el **coeficiente de ajuste** (*adjustment coefficient*).

**Proposición 8.8** (la forma estimable del ajuste parcial). En el modelo de ajuste parcial,

$$
y_t=\delta\alpha+(1-\delta)\,y_{t-1}+\delta\beta\,x_t+\delta u_t .\tag{8.6}
$$

El error $\delta u_t$ es ruido blanco si $u_t$ lo es.

**Demostración · [Proposición 8.8](https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html#eco08-ap-forma).** De la regla, $y_t=(1-\delta)y_{t-1}+\delta y_t^{*}$. Se sustituye $y_t^{*}=\alpha+\beta x_t+u_t$ y queda [(8.6)](https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html#eq:eco08-ap-forma). $\blacksquare$

∎

La ecuación es la misma de las expectativas adaptativas, con $\lambda=1-\delta$. Lo que cambia es el error: aquí es $\delta u_t$, sin media móvil, y $y_{t-1}$ solo depende de errores pasados $u_{t-1},u_{t-2},\dots$, de modo que está **incorrelacionado** con $u_t$ y **MCO es consistente**. Se cumplen las condiciones del [cap. 2](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html) con $y_{t-1}$ predeterminado, no exógeno estricto: MCO es sesgado en muestras finitas pero consistente.

*Diagrama: **El consumo se acerca a su nivel deseado.** El nivel deseado sube un escalón en el trimestre 10 y la variable real se acerca con $\delta=0{,}2$, $0{,}4$ y $0{,}8$. Con $\delta=0{,}4$ (el del café) cubre la mitad de la brecha en $1{,}4$ trimestres y el $90\,\%$ en $4{,}5$; con $\delta=0{,}2$ tarda más del doble; con $\delta=0{,}8$ casi todo ocurre de inmediato.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html#08-diagrama-7))

> **Laboratorio interactivo: Simula un modelo de ajuste parcial y mira la variable acercarse a su nivel deseado**
>
> El nivel deseado $y_t^{*}=\alpha+\beta x_t$ cambia de escalón y la variable real cierra una fracción $\delta$ de la brecha cada trimestre, con un ruido pequeño (semilla 2026). Ves el nivel deseado, la trayectoria real, el tiempo en cubrir la mitad y el $90\,\%$ de la brecha, y la estimación de $\delta$ por MCO sobre los datos simulados. Antes de mover $\delta$, apuesta cuántos trimestres tarda en cubrir el $90\,\%$ de la brecha con $\delta=0{,}4$. ¿Qué pasa con $\delta=1$? ¿Cuánto se equivoca la estimación si subes el ruido?
>
> El nivel deseado vale y* = 1 + 2x, con x que sube de 0 a 1 en el trimestre 10 y baja a 0,5 en el 45. La variable real cumple y_t = y_t−1 + δ(y*_t − y_t−1) más un ruido. Abajo, la fracción de la brecha que queda tras el primer escalón. La lectura estima δ con MCO sobre los 80 trimestres simulados.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html#08-lab-4

Las tres rutas, Koyck (un perfil geométrico), expectativas adaptativas (una expectativa) y ajuste parcial (un costo de ajuste), llevan a la misma ecuación con $y_{t-1}$ y $x_t$. Los **coeficientes no permiten distinguirlas**; las separa el error, y por eso la estimación depende de cuál sea la historia.

*Diagrama: **Tres historias, una ecuación.** Koyck, expectativas adaptativas y ajuste parcial desembocan en $y_t=a+\lambda y_{t-1}+c\,x_t+v_t$. Con ajuste parcial, el error es ruido blanco y MCO es consistente; con Koyck y con expectativas adaptativas el error es un MA(1) correlacionado con $y_{t-1}$ y MCO no lo es. A la derecha, la lectura de los coeficientes en cada historia: $\lambda=\lambda$, $1-\gamma$ o $1-\delta$, y el efecto de largo plazo $c/(1-\lambda)$.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html#08-diagrama-8))

El modelo con un rezago de cada variable es el **ARDL** (*autoregressive distributed lag*), $y_t=\alpha+\lambda y_{t-1}+\beta_0x_t+\beta_1x_{t-1}+u_t$ (en general ARDL($p$, $q$): $p$ rezagos de la dependiente y $q$ de las explicativas), de multiplicadores $\beta_0$ (impacto) y $(\beta_0+\beta_1)/(1-\lambda)$ (largo plazo): el rezago de $x$ deja que el perfil no sea geométrico desde el principio. Con el café, para la demanda con las ficticias:

| coeficiente | ARDL(1,1,1) | e.e. |
|---|---|---|
| $q_{t-1}$ | $0{,}6003$ | $0{,}0662$ |
| precio $p_t$ | $-0{,}0569$ | $0{,}0432$ |
| precio $p_{t-1}$ | $-0{,}1232$ | $0{,}0456$ |
| ingreso $y_t$ | $0{,}2621$ | $0{,}1282$ |
| ingreso $y_{t-1}$ | $0{,}0002$ | $0{,}1351$ |

El multiplicador de impacto del precio es $-0{,}057$ y el de largo plazo $-0{,}451$ (e.e. $0{,}046$, por el método delta; intervalo del 95 % de $-0{,}540$ a $-0{,}361$); el del ingreso, $0{,}262$ de impacto y $0{,}656$ de largo plazo (e.e. $0{,}034$; $0{,}590$ a $0{,}723$); y la velocidad de ajuste es $1-0{,}6003=0{,}400$ por trimestre. Las ficticias son $-0{,}0515$, $-0{,}0502$ y $0{,}0248$. El modelo con que se simularon los datos tiene una elasticidad precio de largo plazo de $-0{,}45$, un ingreso de $0{,}70$ y una velocidad de $0{,}40$: el ARDL los recupera y el modelo estático del [cap. 2](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html) (con $-0{,}393$ y $0{,}620$) no. La forma de Koyck sin el rezago de $x$ ($q_t$ sobre $q_{t-1}$, $p_t$, $y_t$ y las ficticias) da $\hat\lambda=0{,}659$ (e.e. $0{,}061$), un coeficiente de precio de $-0{,}148$ y de ingreso de $0{,}220$, así que $\hat\delta=0{,}341$ y los efectos de largo plazo son $-0{,}434$ y $0{,}647$. El rezago medio es $0{,}659/0{,}341=1{,}94$ trimestres y la mediana $1{,}66$.

> **En la práctica.** **Dónde vive esto.** Los modelos de rezagos distribuidos y de corrección de errores son la forma habitual de estimar la respuesta de la demanda a un precio (las promociones de una empresa de consumo masivo tienen efecto inmediato y efecto en los meses siguientes), de la inversión a la tasa de interés y del consumo al ingreso. En Python, `statsmodels.tsa.ardl.ARDL` (con `ardl_select_order` para elegir los rezagos) y `linearmodels` para las versiones con instrumentos; en R, `dynlm`, `ARDL` y `dLagM` (que trae Koyck y Almon). Stata (`regress` con operadores de rezago), EViews y gretl hacen Almon con una opción. El efecto de largo plazo con su error estándar por el método delta se pide a `nlcom` en Stata y a `deltaMethod` en R.

### Práctica (en la terminal): Estima un ARDL de la demanda trimestral de café y calcula sus multiplicadores (statsmodels)

Vas a estimar un ARDL(1,1,1) del consumo de café sobre el precio y el ingreso, con las ficticias de estación, y a calcular a mano, con los coeficientes, la velocidad de ajuste, los multiplicadores de impacto y de largo plazo, su error estándar por el método delta y la respuesta a un aumento permanente. Trabaja en la carpeta `econometria` del [cap. 1](https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html), con el entorno activado; si llegas directo, crea la carpeta y el entorno como dice el cap. 1 e instala los paquetes de ese capítulo.

```
# Windows
cd $HOME\econometria
.venv\Scripts\activate
curl.exe -O https://aaramirez.github.io/mate-econometria/datos/eco.py

# macOS y Linux
cd ~/econometria
source .venv/bin/activate
curl -O https://aaramirez.github.io/mate-econometria/datos/eco.py
```

1. Guarda este programa como `ardl_cafe.py`.

```
"""Cap. 8: un ARDL(1,1,1) de la demanda trimestral de café y sus multiplicadores de impacto y de largo plazo.
Uso: python ardl_cafe.py   (en la carpeta econometria, con el entorno activado; escribe ardl_cafe.png)"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from statsmodels.stats.stattools import durbin_watson
from statsmodels.tsa.ardl import ARDL

from eco import trimestral

d = trimestral()
d.index = pd.period_range("1995Q1", periods=len(d), freq="Q")
estaciones = pd.get_dummies(d["trim"], prefix="T", drop_first=True).astype(float)   # ficticias de T2, T3 y T4

# ARDL(1,1,1): lq sobre su rezago, y precio e ingreso con su rezago, más las ficticias estacionales
mod = ARDL(d["lq"], 1, d[["lp", "ly"]], {"lp": 1, "ly": 1}, trend="c", fixed=estaciones)
res = mod.fit()
b, cov = res.params, res.cov_params()
print(f"observaciones usadas: {int(res.nobs)}")
print(b.round(4).to_string())
print(f"Durbin-Watson de los residuos: {durbin_watson(res.resid):.3f}")

lam = b["lq.L1"]
print(f"\nvelocidad de ajuste (1 - coeficiente de lq rezagada): {1 - lam:.4f}")
for var, (c0, c1) in {"precio": ("lp.L0", "lp.L1"), "ingreso": ("ly.L0", "ly.L1")}.items():
    lp_mult = (b[c0] + b[c1]) / (1 - lam)                  # multiplicador de largo plazo
    g = pd.Series(0.0, index=["lq.L1", c0, c1])            # gradiente para el método delta
    g[c0] = g[c1] = 1 / (1 - lam)
    g["lq.L1"] = lp_mult / (1 - lam)
    ee = float(np.sqrt(g.values @ cov.loc[g.index, g.index].values @ g.values))
    print(f"{var}: impacto {b[c0]:.4f}, largo plazo {lp_mult:.4f} (e.e. {ee:.4f}), IC 95 % {lp_mult - 1.96 * ee:.3f} a {lp_mult + 1.96 * ee:.3f}")

# respuesta a un aumento permanente de 1 unidad en el logaritmo de la variable, trimestre a trimestre
H = 13
fig, ax = plt.subplots(figsize=(7, 3.6))
for var, (c0, c1), color in (("ingreso", ("ly.L0", "ly.L1"), "tab:blue"), ("precio", ("lp.L0", "lp.L1"), "tab:red")):
    resp = np.zeros(H)
    for k in range(H):
        resp[k] = (b[c0] if k == 0 else lam * resp[k - 1] + b[c0] + b[c1])
    ax.plot(range(H), resp, "o-", color=color, label=var)
    ax.axhline((b[c0] + b[c1]) / (1 - lam), color=color, ls=":", lw=0.8)
    print(f"{var}: respuesta acumulada tras 0, 1, 4 y 12 trimestres = {resp[0]:.3f}, {resp[1]:.3f}, {resp[4]:.3f}, {resp[12]:.3f}")
ax.axhline(0, color="gray", lw=0.6)
ax.set_xlabel("trimestres desde el aumento permanente")
ax.set_ylabel("cambio en log del consumo")
ax.legend()
plt.tight_layout()
plt.savefig("ardl_cafe.png", dpi=120)
plt.show()
```

2. Córrelo:

```
# Windows
python ardl_cafe.py

# macOS y Linux
python3 ardl_cafe.py
```

**Qué observar:** que se usan 119 trimestres (se pierde el primero por el rezago) y que el coeficiente de $q_{t-1}$ es $0{,}6003$, es decir una velocidad de ajuste de $0{,}3997$; que el multiplicador de impacto del precio es $-0{,}0569$ y el de largo plazo $-0{,}4506$ (e.e. $0{,}0459$, intervalo de $-0{,}540$ a $-0{,}361$, que contiene el $-0{,}45$ con que se simularon los datos); que el del ingreso es $0{,}2621$ de impacto y $0{,}6563$ de largo plazo (e.e. $0{,}0339$, de $0{,}590$ a $0{,}723$); que el Durbin-Watson de los residuos es $2{,}018$; y que tras un aumento permanente del ingreso el consumo ha cubierto $0{,}262$ en el trimestre 0, $0{,}420$ en el 1, $0{,}605$ en el 4 y $0{,}655$ en el 12 (el precio, $-0{,}057$, $-0{,}214$, $-0{,}399$ y $-0{,}450$). Si `plt.show()` no abre ventana, mira `ardl_cafe.png`.

## Dependiente rezagada con errores autocorrelacionados: por qué MCO es inconsistente y la h de Durbin

Cuando el modelo tiene $y_{t-1}$ entre los regresores, MCO sigue siendo consistente si el error no está autocorrelacionado, como en el ajuste parcial. Pero si $u_t$ sí lo está (expectativas adaptativas, Koyck, o una dinámica omitida), $y_{t-1}$ contiene $u_{t-1}$, que está correlacionado con $u_t$: el regresor es **endógeno** y el [cap. 7](https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html) dice qué pasa. El caso más simple se resuelve completo.

**Teorema 8.9** (inconsistencia de MCO con dependiente rezagada y error AR(1)). Sea $y_t=\phi y_{t-1}+u_t$ con $u_t=\rho u_{t-1}+\varepsilon_t$, $|\phi|<1$, $|\rho|<1$, $\varepsilon_t$ ruido blanco de varianza $\sigma_\varepsilon^2$ y $\phi\rho\ne-1$. Entonces la pendiente de MCO de $y_t$ sobre $y_{t-1}$ converge a

$$
\operatorname{plim}\hat\phi=\phi+\frac{\rho\,(1-\phi^2)}{1+\phi\rho}.\tag{8.7}
$$

**Demostración · [Teorema 8.9](https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html#eco08-incons).** Por la inconsistencia de MCO del [cap. 7](https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html), $\operatorname{plim}\hat\phi-\phi=\operatorname{Cov}(y_{t-1},u_t)/\operatorname{Var}(y_{t-1})$. Sea $\sigma_u^2=\operatorname{Var}(u_t)=\sigma_\varepsilon^2/(1-\rho^2)$ y $c=\operatorname{Cov}(y_t,u_t)$. (i) Como $u_t=\rho u_{t-1}+\varepsilon_t$ y $\varepsilon_t$ es independiente de $y_{t-1}$, $\operatorname{Cov}(y_{t-1},u_t)=\rho\operatorname{Cov}(y_{t-1},u_{t-1})=\rho c$. (ii) De $y_t=\phi y_{t-1}+u_t$: $c=\phi\operatorname{Cov}(y_{t-1},u_t)+\sigma_u^2=\phi\rho c+\sigma_u^2$, de donde $c=\sigma_u^2/(1-\phi\rho)$. (iii) Elevando $y_t=\phi y_{t-1}+u_t$ al cuadrado: $\operatorname{Var}(y)(1-\phi^2)=\sigma_u^2+2\phi\rho c=\sigma_u^2\,(1+\phi\rho)/(1-\phi\rho)$. Dividiendo (i) con $c$ de (ii) entre $\operatorname{Var}(y)$ de (iii): $\dfrac{\rho\sigma_u^2/(1-\phi\rho)}{\sigma_u^2(1+\phi\rho)/[(1-\phi\rho)(1-\phi^2)]}=\dfrac{\rho(1-\phi^2)}{1+\phi\rho}$. $\blacksquare$

∎

Con $\phi=0{,}6$ y $\rho=0{,}5$, el límite es $0{,}6+0{,}5\cdot0{,}64/1{,}3=0{,}846$, y una simulación de $n=5\,000$ da $0{,}845$. El sesgo es **positivo** cuando $\rho>0$ y no se reduce con $n$: con $\phi=0{,}3$ el límite es $0{,}696$; con $\phi=0{,}9$, $0{,}966$ (la serie parece una raíz unitaria); con $\rho=-0{,}3$ y $\phi=0{,}6$ el límite es $0{,}366$, por debajo del verdadero: el sesgo es negativo. Con expectativas adaptativas el mismo cálculo da un sesgo negativo, porque $\operatorname{Cov}(y_{t-1},v_t)=-(1-\gamma)\sigma_u^2<0$.

*Diagrama: **El sesgo de MCO que no desaparece.** Límite en probabilidad de $\hat\phi$ contra la autocorrelación $\rho$ del error, para $\phi=0{,}3$, $0{,}6$ y $0{,}9$ (curvas) y, con $\phi=0{,}6$, las medias de $\hat\phi$ en 500 simulaciones de $n=120$ (puntos). Con $\rho=0$ no hay sesgo; con $\rho=0{,}5$, $\phi=0{,}6$ el límite es $0{,}846$.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html#08-diagrama-9))

> **Laboratorio interactivo: Dependiente rezagada con error AR(1): simula con semilla y mira el sesgo de MCO que no desaparece al crecer la muestra, con la h de Durbin al lado**
>
> Con $\phi=0{,}6$ y el error autocorrelacionado $\rho$ que elijas, 500 simulaciones (semilla 2026) de $y_t=\phi y_{t-1}+u_t$ (o con un regresor exógeno $x_t$, y entonces también ves el estimador por variables instrumentales con $x_{t-1}$). Ves el histograma de $\hat\phi$, su media a cinco tamaños (de $30$ a $2\,000$) contra el límite teórico, y la fracción de simulaciones en que la h de Durbin rechaza $\rho=0$. Antes de subir $n$, apuesta si el sesgo con $\rho=0{,}5$ a $n=2\,000$ es menor que a $n=30$. ¿Qué pasa con $\rho=0$? ¿Con $\rho<0$?
>
> 500 simulaciones por tamaño (semilla 2026). Con ρ ≠ 0, MCO converge a φ + ρ(1 − φ²)/(1 + φρ) y no al verdadero: la nube se angosta con n, pero alrededor de un número equivocado. A la derecha: la media de MCO por tamaño y el porcentaje de muestras en que la h de Durbin rechaza ρ = 0 (con el segundo modelo se agrega la mediana de VI).
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html#08-lab-5

En el laboratorio, con $\phi=0{,}6$ y $\rho=0{,}5$, la media de $\hat\phi$ es $0{,}817$ con $n=30$, $0{,}834$ con $60$, $0{,}838$ con $120$, $0{,}844$ con $500$ y $0{,}846$ con $2\,000$: el sesgo no baja, la nube sí se angosta (de $0{,}090$ a $0{,}009$) y por eso el estimador se vuelve cada vez más seguro de un número equivocado.

La consecuencia práctica es que el **Durbin-Watson** deja de servir. En un modelo con $y_{t-1}$, el estadístico se sesga hacia $2$ y parece indicar «sin autocorrelación» aun cuando la hay. **Durbin** (1970) propuso la prueba $h$ para $H_0:\rho=0$ con una dependiente rezagada:

$$
h=\hat\rho\sqrt{\frac{n}{1-n\,\widehat{\operatorname{Var}}(\hat\lambda)}},\qquad \hat\rho\approx1-\tfrac{DW}2 ,\tag{8.8}
$$

con $\widehat{\operatorname{Var}}(\hat\lambda)$ la varianza estimada del coeficiente de $y_{t-1}$. Bajo la nula, $h$ es aproximadamente $N(0,1)$ (se enuncia, sin demostrar). No se puede calcular si $n\widehat{\operatorname{Var}}(\hat\lambda)\ge1$. En el laboratorio, con $\rho=0{,}5$, $h$ rechaza el $45\,\%$ de las veces con $n=30$, el $92\,\%$ con $n=120$ y casi el $100\,\%$ con $n\ge500$; con $\rho=0$ rechaza el $6{,}2\,\%$ con $n=120$.

En la demanda del café con el modelo de ajuste parcial y las ficticias, $DW=2{,}166$ ($\hat\rho=-0{,}083$) y $n\widehat{\operatorname{Var}}(\hat\lambda)=0{,}447$, así que $h=-0{,}083\sqrt{119/(1-0{,}447)}=-1{,}22$: no rechaza al $5\,\%$. La prueba de **Breusch-Godfrey** del [cap. 6](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html), que sirve con dependiente rezagada, da $LM=1{,}69$ con un rezago ($p=0{,}194$). El aviso lo da el mismo modelo sin ficticias: $DW=1{,}709$ y Breusch-Godfrey con $p=0{,}0004$. Si falta la estación, el error hereda la autocorrelación y MCO sería inconsistente; con las ficticias, no.

## Estimar con variables instrumentales

Si hay autocorrelación en $v_t$, la solución es la del [cap. 7](https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html): un instrumento para $y_{t-1}$, una variable correlacionada con él y no con $v_t$. La candidata natural es $x_{t-1}$ (y $x_{t-2},\dots$): $y_{t-1}$ depende de $x_{t-1}$ por la propia ecuación, y si $x$ es **exógena estricta** no está correlacionada con ningún $u$. El estimador es el MC2E (mínimos cuadrados en dos etapas) de $y_t$ sobre $y_{t-1}$, $x_t$ y las ficticias con instrumentos $x_{t-1}$, $x_{t-2}$ (y los exógenos); Liviatan (1963) lo propuso para Koyck. Lo que cuesta es la **relevancia**: $x_{t-1}$ y $x_t$ están muy correlacionados, así que lo que $x_{t-1}$ agrega a $x_t$ para explicar $y_{t-1}$ es poco.

Con la demanda del café (119 trimestres, precio e ingreso rezagados como instrumentos de $q_{t-1}$):

| estimador | $\hat\lambda$ | e.e. | $F$ | Sargan $p$ |
|---|---|---|---|---|
| MCO | $0{,}659$ | $0{,}061$ |  |  |
| VI, 2 instrumentos | $0{,}921$ | $0{,}150$ | $13{,}4$ | $0{,}082$ |
| VI, 4 instrumentos | $0{,}768$ | $0{,}104$ | $15{,}2$ | $0{,}097$ |

Los dos conjuntos son $p_{t-1},y_{t-1}$ y, el segundo, también $p_{t-2},y_{t-2}$; $F$ es la de la primera etapa y el estadístico de Sargan vale $3{,}03$ y $6{,}33$.

Los estimadores por instrumentos se mueven hacia arriba y sus errores estándar son entre $1{,}7$ y $2{,}5$ veces el de MCO. Con el segundo conjunto, la prueba de Durbin-Wu-Hausman de endogeneidad de $q_{t-1}$ da $1{,}67$ ($p=0{,}197$): no rechaza que MCO sea consistente, como se sabía por la $h$ de arriba. En este mercado la historia verdadera es el ajuste parcial, MCO es consistente y más preciso, y los instrumentos son un seguro que se paga con precisión; con errores que sí tuvieran autocorrelación, serían la única opción consistente.

*Diagrama: **Estimar una dinámica: la decisión en orden.** Incluir $y_{t-1}$ y las ficticias; probar la autocorrelación de los residuos con $h$ de Durbin o con Breusch-Godfrey (no con Durbin-Watson). Si no rechaza, MCO es consistente (ajuste parcial). Si rechaza, primero buscar la dinámica omitida (ficticias, otro rezago); si sigue, usar variables instrumentales con los rezagos de $x$, y comprobar la primera etapa. Con el café: $h=-1{,}22$ y Breusch-Godfrey $p=0{,}194$, así que MCO es consistente.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html#08-diagrama-10))

## Ejercicios

**Ejercicio 8.1** ★☆☆. Un rezago distribuido finito de orden 3 tiene $\beta=(0{,}20;\ 0{,}30;\ 0{,}25;\ 0{,}10)$. Calcula el multiplicador de impacto, los intermedios de uno y dos periodos y el de largo plazo.

**Pista.** Los intermedios son sumas acumuladas de los coeficientes.

**Solución.** Impacto $0{,}20$; intermedio de un periodo $0{,}50$; de dos, $0{,}75$; largo plazo $0{,}85$.

**Ejercicio 8.2** ★☆☆. Con $\beta_0=0{,}262$ y $\lambda=0{,}6$ en un perfil de Koyck, calcula el multiplicador de largo plazo, el rezago medio, la mediana y los trimestres para cubrir el $90\,\%$ del efecto.

**Pista.** Usa $\beta_0/(1-\lambda)$, $\lambda/(1-\lambda)$, $-\log2/\log\lambda$ y $\log(0{,}1)/\log\lambda$.

**Solución.** Largo plazo $0{,}262/0{,}4=0{,}655$; rezago medio $1{,}5$; mediana $-0{,}693/(-0{,}511)=1{,}357$; para el $90\,\%$, $\log0{,}1/\log0{,}6=4{,}51$ trimestres.

**Ejercicio 8.3** ★☆☆. Una regresión de ajuste parcial da $q_t=\dots+0{,}660\,q_{t-1}-0{,}148\,p_t+0{,}220\,y_t$. Calcula el coeficiente de ajuste $\delta$, y las elasticidades de largo plazo del precio y del ingreso.

**Pista.** $\hat\delta=1-\hat\lambda$ y los efectos de largo plazo son los coeficientes divididos entre $\hat\delta$.

**Solución.** $\hat\delta=0{,}340$. Largo plazo del precio: $-0{,}148/0{,}340=-0{,}435$; del ingreso, $0{,}220/0{,}340=0{,}647$. (Con el valor sin redondear, $\hat\lambda=0{,}6593$, salen $-0{,}434$ y $0{,}647$.)

**Ejercicio 8.4** ★☆☆. Con $n=119$, $\hat\rho=-0{,}083$ y $n\widehat{\operatorname{Var}}(\hat\lambda)=0{,}447$, calcula $h$ de Durbin y decide al $5\,\%$.

**Pista.** $h=\hat\rho\sqrt{n/(1-n\widehat{\operatorname{Var}})}$ y se compara con $1{,}96$.

**Solución.** $h=-0{,}083\sqrt{119/0{,}553}=-0{,}083\cdot14{,}67=-1{,}22$, con $|h|<1{,}96$: no se rechaza la ausencia de autocorrelación.

**Ejercicio 8.5** ★★☆. Demuestra que en el modelo de expectativas adaptativas con $u_t$ ruido blanco de varianza $\sigma_u^2$, $\operatorname{Cov}(y_{t-1},v_t)=-(1-\gamma)\sigma_u^2$ con $v_t=u_t-(1-\gamma)u_{t-1}$, y deduce el signo del sesgo de MCO en el coeficiente de $y_{t-1}$.

**Pista.** $y_{t-1}$ depende de $u_{t-1}$ con coeficiente $1$ y es independiente de $u_t$ y de lo posterior a $t-1$.

**Solución.** $y_{t-1}=\alpha+\beta x_{t-1}^{*}+u_{t-1}$ y $x_{t-1}^{*}$ depende solo de $x$ hasta $t-1$ (que se toma exógeno). Entonces $\operatorname{Cov}(y_{t-1},u_t)=0$ y $\operatorname{Cov}(y_{t-1},u_{t-1})=\sigma_u^2$. Por tanto $\operatorname{Cov}(y_{t-1},v_t)=0-(1-\gamma)\sigma_u^2<0$ y el sesgo de $\hat\lambda$ es negativo: MCO subestima la persistencia y sobrestima la velocidad de ajuste.

**Ejercicio 8.6** ★★☆. Para el café, el rezago libre del ingreso con 4 rezagos tiene $SCR_L=0{,}04552$ con $106$ grados de libertad residuales y el polinomio de grado $2$, $SCR_R=0{,}04621$. Calcula la $F$ de las restricciones de Almon, su número de restricciones y decide al $5\,\%$ (crítico $F_{2;106}\approx3{,}08$).

**Pista.** Con $m=4$ rezagos hay $5$ coeficientes y el polinomio de grado $2$ usa $3$ parámetros: la diferencia es el número de restricciones.

**Solución.** Hay $5-3=2$ restricciones. $F=\dfrac{(0{,}04621-0{,}04552)/2}{0{,}04552/106}=\dfrac{0{,}000345}{0{,}000429}=0{,}80$, menor que $3{,}08$ ($p=0{,}45$): no se rechaza el polinomio.

**Ejercicio 8.7** ★★☆. Calcula el límite de MCO para $y_t=\phi y_{t-1}+u_t$ con error AR(1) en tres casos: $\phi=0{,}6$ y $\rho=0{,}5$; $\phi=0{,}3$ y $\rho=0{,}5$; $\phi=0{,}6$ y $\rho=-0{,}3$. ¿Crece el sesgo con $\phi$? ¿Por qué el límite igual se acerca a $1$?

**Pista.** Usa la fórmula [(8.7)](https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html#eq:eco08-incons).

**Solución.** $0{,}6+0{,}5\cdot0{,}64/1{,}3=0{,}846$; $0{,}3+0{,}5\cdot0{,}91/1{,}15=0{,}696$; $0{,}6+(-0{,}3)\cdot0{,}64/0{,}82=0{,}366$. El sesgo $\rho(1-\phi^2)/(1+\phi\rho)$ no crece con $\phi$ (el factor $1-\phi^2$ baja), pero el límite $\phi+\text{sesgo}$ sí se acerca a $1$ y confunde una serie persistente con una raíz unitaria.

**Ejercicio 8.8** ★★★. Demuestra que la varianza asintótica del multiplicador de largo plazo del ARDL(1,1), $\theta=(\beta_0+\beta_1)/(1-\lambda)$, por el método delta, es $g^\top Vg$ con $g=\bigl(\theta/(1-\lambda),\,1/(1-\lambda),\,1/(1-\lambda)\bigr)$ para $(\lambda,\beta_0,\beta_1)$ y $V$ la covarianza estimada. Calcula $\hat\theta$ para el precio con $\hat\lambda=0{,}6003$, $\hat\beta_0=-0{,}0569$ y $\hat\beta_1=-0{,}1232$.

**Pista.** Deriva $\theta$ respecto de cada parámetro: $\partial\theta/\partial\lambda=(\beta_0+\beta_1)/(1-\lambda)^2$.

**Solución.** $\partial\theta/\partial\beta_0=\partial\theta/\partial\beta_1=1/(1-\lambda)$ y $\partial\theta/\partial\lambda=(\beta_0+\beta_1)/(1-\lambda)^2=\theta/(1-\lambda)$. El método delta da $\operatorname{Var}(\hat\theta)\approx g^\top Vg$. Con los datos, $\hat\theta=(-0{,}0569-0{,}1232)/0{,}3997=-0{,}4506$ y, con la covarianza del ARDL, el error estándar es $0{,}0459$.

## Con la IA

### Prompt para la IA: Revisa mi modelo dinámico

```
Estimé un modelo con la dependiente rezagada y estos regresores: te paso los coeficientes, sus errores estándar, $n$, el Durbin-Watson y la prueba de Breusch-Godfrey. Dime, en orden: si el coeficiente de la dependiente rezagada es plausible para un ajuste parcial (entre 0 y 1) y qué velocidad de ajuste implica; qué multiplicadores de impacto y de largo plazo salen y cómo calcular el error estándar del segundo con el método delta; por qué no debo usar Durbin-Watson aquí y qué prueba usar en su lugar; y si hay motivos para temer endogeneidad de la dependiente rezagada y qué instrumentos propondrías. Si falta un dato, dime cuál.
```

## La idea clave

Un efecto que se reparte en el tiempo se resume en tres números: el **impacto** $\beta_0$, el **intermedio** $\sum_{j\le k}\beta_j$ y el de **largo plazo** $\sum_j\beta_j$. Estimar el perfil libre da coeficientes inestables por la colinealidad entre rezagos, aunque la suma esté bien medida; Koyck y Almon imponen una forma. La transformación de Koyck, las expectativas adaptativas y el ajuste parcial llevan a la misma ecuación $y_t=a+\lambda y_{t-1}+c\,x_t+v_t$, con rezago medio $\lambda/(1-\lambda)$ y efecto de largo plazo $c/(1-\lambda)$, y se distinguen solo por el error: con ajuste parcial es ruido blanco y MCO es consistente; con los otros dos hay un MA(1) y no. Con errores autocorrelacionados, MCO con dependiente rezagada converge a $\phi+\rho(1-\phi^2)/(1+\phi\rho)$ y Durbin-Watson no lo ve: se usa la $h$ de Durbin o Breusch-Godfrey y, si hace falta, instrumentos con los rezagos de $x$. En el café, el ARDL recupera un largo plazo de $-0{,}451$ para el precio y de $0{,}656$ para el ingreso, con una velocidad de $0{,}400$.

*Una dependiente rezagada resume en un solo coeficiente una cola infinita de efectos pasados.*

## Pruébate

### Pruébate

- **¿Qué mide el multiplicador de largo plazo de un rezago distribuido?**
  Respuesta: El efecto total de un aumento permanente de $x$ en $y$, la suma de todos los coeficientes del perfil, $\beta(1)$.
- **¿Por qué el rezago medio de Koyck es $\lambda/(1-\lambda)$?**
  Respuesta: Porque con pesos $(1-\lambda)\lambda^j$, el promedio $\sum j\,w_j$ es $\lambda/(1-\lambda)$ (derivada de la serie geométrica).
- **¿Qué distingue al ajuste parcial de las expectativas adaptativas?**
  Respuesta: Nada en la ecuación estimable, todo en el error: ruido blanco en el primero (MCO es consistente) y MA(1) en el segundo (MCO no lo es).
- **¿A qué converge MCO en $y_t=\phi y_{t-1}+u_t$ con $u_t$ AR(1) de parámetro $\rho$?**
  Respuesta: A $\phi+\rho(1-\phi^2)/(1+\phi\rho)$: un sesgo que no desaparece con $n$.
- **¿Por qué no se usa Durbin-Watson con dependiente rezagada?**
  Respuesta: Porque se sesga hacia 2 y no ve la autocorrelación; se usa la $h$ de Durbin o Breusch-Godfrey.
- **¿Qué instrumentos se usan para $y_{t-1}$?**
  Respuesta: Los rezagos de las explicativas exógenas, $x_{t-1}$, $x_{t-2}$; funcionan mientras no sean débiles.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es la prueba de límites (*bounds test*) de Pesaran, Shin y Smith para un ARDL?
   Pista: busca «Pesaran Shin Smith bounds testing approach cointegration».
2. ¿Cómo se elige el número de rezagos de un ARDL con un criterio de información: AIC (de Akaike) o BIC (bayesiano)?
   Pista: busca «ardl_select_order statsmodels».
3. ¿Qué son los rezagos distribuidos de Shiller (con suavidad) y cuándo se prefieren a Almon?
   Pista: busca «Shiller distributed lag smoothness prior».
4. ¿Qué diferencia hay entre una variable exógena estricta y una predeterminada?
   Pista: busca «strict exogeneity predetermined variable dynamic regression».
5. ¿Qué son las expectativas racionales y por qué la crítica de Lucas pesa sobre un modelo de expectativas adaptativas?
   Pista: busca «rational expectations Muth Lucas critique adaptive expectations».

## Para saber más

### Para saber más

- [Distributed lag](https://en.wikipedia.org/wiki/Distributed_lag) · rezagos distribuidos, Koyck y Almon, en inglés
- [Durbin–Watson statistic](https://en.wikipedia.org/wiki/Durbin%E2%80%93Watson_statistic) · el estadístico que pierde validez con dependiente rezagada, en inglés
- [Adaptive expectations](https://en.wikipedia.org/wiki/Adaptive_expectations) · la hipótesis de Cagan y Nerlove, en inglés
- [statsmodels: ARDL](https://www.statsmodels.org/stable/generated/statsmodels.tsa.ardl.ARDL.html) · la clase de la práctica, con sus argumentos
- [Econometrics with R: estimation of dynamic causal effects](https://www.econometrics-with-r.org/15-eodce.html) · rezagos distribuidos y multiplicadores con R, de libre acceso, en inglés

---

# Modelos de ecuaciones simultáneas

*En el mercado mayorista de La Capital, la regresión de la cantidad sobre el precio da −0,347 y la de la oferta sobre el precio, +0,326: ninguna de las dos es una curva, porque el precio y la cantidad los fijan a la vez compradores y vendedores. El modelo con que se simularon los datos tiene una demanda de −0,90 y una oferta de +0,60. Este capítulo plantea el sistema completo, demuestra que MCO es inconsistente en él y explica cuándo se puede recuperar cada ecuación, con la condición de rango demostrada. Con la temperatura, que mueve solo la demanda, y la lluvia, que mueve solo la oferta, la oferta queda exactamente identificada (mínimos cuadrados indirectos: 0,636) y la demanda sobreidentificada (dos etapas: −0,911), y el sistema completo en tres etapas confirma las dos.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html.

El material de Matemática está en proceso de curado: puede tener errores.

El [cap. 7](https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html) mostró que un regresor correlacionado con el error vuelve inconsistente a los **mínimos cuadrados ordinarios** (MCO, *ordinary least squares*, OLS), y que una variable instrumental lo arregla. Una de las tres fuentes de esa correlación era la **simultaneidad** (*simultaneity*): el precio del café no cae del cielo, lo fijan a la vez quienes compran y quienes venden. Allí se corrigió **una** ecuación. Aquí se mira el sistema entero: qué ecuaciones lo forman, cuándo se pueden recuperar una por una (la **identificación**) y cómo se estiman todas juntas. En este capítulo $y_t$ es el vector de las variables determinadas dentro del sistema (cantidad y precio), no el ingreso del [cap. 2](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html).

> **Imagínalo así.** Un apretón de manos: dos manos se mueven a la vez y no tiene sentido preguntar cuál movió a cuál. En el mercado, la cantidad que se vende y el precio al que se vende son ese apretón. Quien mira la foto del apretón (un solo par de números por semana) no puede decir cuánto empujó cada mano. Solo puede si alguien mueve **una** mano desde afuera, sin tocar la otra: la lluvia que castiga a los cafetales empuja la oferta, y el frío que da ganas de tomar más café empuja la demanda.

*Diagrama: **Del sistema a su estimación.** Para cada ecuación se revisa primero la condición de orden (necesaria) y después la de rango (suficiente). Si falla alguna, la ecuación está subidentificada y no hay estimador que la recupere. Si se cumple con igualdad (tantas exclusiones como G − 1), está exactamente identificada y se estima por mínimos cuadrados indirectos, que equivalen a variables instrumentales; si sobran exclusiones, está sobreidentificada y se estima por dos etapas. Con todo el sistema a la vez se usa tres etapas o máxima verosimilitud con información limitada. En el café, la oferta es exacta y la demanda sobreidentificada.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html#09-diagrama-1))

## El problema de la simultaneidad: oferta y demanda

El mercado mayorista de La Capital da una observación por semana: la cantidad vendida $q_t$ y el precio $p_t$, los dos en logaritmos, de 312 semanas entre enero de 2019 y diciembre de 2024. Todo el país, el café y los datos son ficticios. Dos conductas los determinan. Los compradores demandan más con frío y menos cuando el precio sube; los productores ofrecen menos cuando llueve demasiado y más cuando el precio sube. El modelo, con la temperatura $T_t$ (°C en La Capital) y la lluvia $L_t$ (mm en la zona cafetera del Sur), es

$$
\text{demanda: } q_t=a_d+\beta_d\,p_t+\gamma\,T_t+u_t,\qquad \text{oferta: } q_t=a_s+\beta_s\,p_t+\delta\,L_t+v_t.\tag{9.1}
$$

Los errores $u_t$ y $v_t$ recogen todo lo demás que mueve a cada lado. Como el precio observado es el que iguala las dos ecuaciones, **depende** de los dos errores: si una semana un rumor sube la demanda ($u_t$ alto), sube la cantidad pero también el precio. Por eso el precio queda correlacionado con $u_t$ y MCO sobre una sola ecuación falla. La proposición mide el sesgo.

**Proposición 9.1** (el sesgo de simultaneidad de MCO). En el sistema [(9.1)](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html#eco09-sistema), con $\gamma=0$ (o con la temperatura ya descontada), sean $u_t$ y $v_t$ independientes, con media cero y varianzas $\sigma_u^2$ y $\sigma_v^2$, y $L_t$ exógena, independiente de ellos, con varianza $\sigma_L^2$. Si $\beta_s\ne\beta_d$, la pendiente de MCO de $q$ sobre $p$ en la ecuación de demanda converge a

$$
\operatorname{plim}\hat\beta_d^{\,\text{MCO}}=\beta_d+\frac{\sigma_u^2\,(\beta_s-\beta_d)}{\delta^2\sigma_L^2+\sigma_u^2+\sigma_v^2}.\tag{9.2}
$$

**Demostración · [Proposición 9.1](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html#eco09-sesgo).** Se iguala la demanda con la oferta: $\beta_dp+u=\beta_sp+\delta L+v$ (las constantes se omiten, trabajando con variables centradas). Despejando, $p=\dfrac{\delta L+v-u}{\beta_d-\beta_s}$. MCO converge a $\beta_d+\operatorname{Cov}(p,u)/\operatorname{Var}(p)$, porque $q=\beta_dp+u$ y $\hat\beta=\operatorname{Cov}(p,q)/\operatorname{Var}(p)$. Como $L$, $u$ y $v$ son independientes, $\operatorname{Cov}(p,u)=\dfrac{-\sigma_u^2}{\beta_d-\beta_s}=\dfrac{\sigma_u^2}{\beta_s-\beta_d}$ y $\operatorname{Var}(p)=\dfrac{\delta^2\sigma_L^2+\sigma_v^2+\sigma_u^2}{(\beta_d-\beta_s)^2}$. Al dividir, $\operatorname{Cov}(p,u)/\operatorname{Var}(p)=\dfrac{\sigma_u^2(\beta_s-\beta_d)}{\delta^2\sigma_L^2+\sigma_u^2+\sigma_v^2}$. $\blacksquare$

∎

La fórmula [(9.2)](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html#eco09-plim) dice tres cosas. El sesgo es **positivo** (la demanda sale más plana de lo que es) porque $\beta_s>\beta_d$. No depende del tamaño de la muestra: es inconsistencia, no mala suerte. Y se achica cuando $\delta^2\sigma_L^2$ crece, es decir, cuando algo exógeno mueve mucho la oferta y casi nada la demanda: los equilibrios recorren entonces la curva de demanda. Si no hay desplazador ($\delta=0$) el límite es el promedio $(\beta_d\sigma_v^2+\beta_s\sigma_u^2)/(\sigma_u^2+\sigma_v^2)$ de las dos pendientes, que es lo que se vio en el [cap. 1](https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html): una nube que no es ninguna de las curvas.

*Diagrama: **La nube de equilibrios del café.** Las 311 semanas del mercado mayorista (la primera se pierde al rezagar la lluvia). La recta de MCO tiene pendiente −0,347, que no es la demanda (−0,90, discontinua verde) ni la oferta (+0,60, discontinua roja): es un promedio de las dos, que se acuesta hacia la que menos se mueve.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html#09-diagrama-2))

Conviene separar dos cosas. Del **modelo simulado** (el de los laboratorios y la práctica) son $\sigma_u=0{,}06$ y $\sigma_v=0{,}05$, y la lluvia con varianza $\sigma_L^2=1\,154$ (gamma de media $41{,}6$ y forma $1{,}5$). **De los datos** de las 311 semanas son la varianza de la lluvia, $\sigma_L^2=1\,746$ (los datos reales tienen más variación: hay estación de lluvias), y la del desplazador de la oferta, que con la lluvia de la semana y la anterior ($\delta=-0{,}0035$ y $-0{,}0015$) es $\operatorname{Var}(\delta L_t+\delta_1L_{t-1})=0{,}0283$. Con los $\sigma_u$ y $\sigma_v$ del modelo, el límite de la fórmula es entonces $-0{,}743$ con los datos reales, y $-0{,}664$ en la simulación (desplazador de $0{,}0167$). Lo que da MCO: la demanda con la temperatura sale $-0{,}707$ con las 311 semanas (cerca del límite de los datos, a un error estándar de $0{,}028$ del $-0{,}743$) y, en 1 000 mercados simulados de 100 semanas, promedia $-0{,}654$. (Si al desplazador se le quita la parte que comparte con la temperatura en estos datos, $0{,}0205$, el límite sube a $-0{,}70$: la fórmula pide un desplazador independiente de la temperatura.) Para la oferta pasa lo simétrico: MCO sobre el precio, la lluvia y la lluvia anterior da $0{,}326$ en lugar de $0{,}60$ (ejercicio 3).

*Diagrama: **El sesgo no es azar.** Histograma de la pendiente de la demanda en 1 000 mercados simulados de 100 semanas (semilla 2026): MCO promedia $-0{,}654$ (sesgo de $+0{,}25$) y los **mínimos cuadrados en dos etapas** (MC2E, *two-stage least squares*, 2SLS) promedian $-0{,}899$, con algo más de dispersión (desviación $0{,}071$ contra $0{,}064$).* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html#09-diagrama-3))

> **Laboratorio interactivo: Desplaza la oferta con la lluvia y mira cómo los equilibrios trazan la demanda**
>
> Una nube de 200 semanas simuladas con los parámetros del curso. Mueves el peso con que la lluvia desplaza la oferta (de 0 a 6 veces el real) y el ruido de la demanda; ves la nube, la demanda verdadera, dos posiciones de la oferta, la recta de MCO y la de variables instrumentales. Antes de revelar, apuesta con qué curva se alinea la nube cuando la oferta se mueve mucho y la demanda casi nada. ¿Qué pasa con MCO cuando la lluvia no mueve nada (m = 0)? ¿Y las variables instrumentales?
>
> Mercado simulado de 200 semanas con los parámetros del café: demanda ln q = 7,43 − 0,90 ln p + u y oferta ln q = c − m (0,0035 lluvia + 0,0015 lluvia anterior) + 0,60 ln p + v, con σ_v = 0,05 y la temperatura fija. El peso m multiplica el efecto de la lluvia en la oferta (m = 1 es el valor del curso). La recta de variables instrumentales usa la lluvia y la lluvia anterior como instrumentos del precio. Si m = 0 la lluvia no mueve la oferta y no hay instrumento.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html#09-lab-1

## Forma estructural y forma reducida

Un **modelo de ecuaciones simultáneas** (*simultaneous equations model*) tiene $G$ ecuaciones y $G$ variables **endógenas** (*endogenous*), las que el sistema determina, reunidas en el vector $y_t$ ($G\times1$); y $K$ variables **exógenas** (*exogenous*), dadas desde afuera, en $x_t$ ($K\times1$, con la constante). En el café $G=2$, $y_t=(q_t,p_t)^\top$ y $x_t=(1,T_t,L_t)^\top$ en el modelo sencillo (después se agrega la lluvia de la semana anterior, $L_{t-1}$, y $K=4$).

**Definición 9.2** (forma estructural). La **forma estructural** (*structural form*) es

$$
B\,y_t+\Gamma\,x_t=u_t,\tag{9.3}
$$

con $B$ de $G\times G$ (invertible), $\Gamma$ de $G\times K$, y errores $u_t$ de media cero y covarianza $\Sigma$, no correlacionados con $x_t$. Cada fila es una ecuación de conducta.

Para el café, al pasar todo al lado izquierdo, $B=\begin{pmatrix}1&-\beta_d\\1&-\beta_s\end{pmatrix}$ y $\Gamma=\begin{pmatrix}-a_d&-\gamma&0\\-a_s&0&-\delta\end{pmatrix}$, donde los dos ceros de $\Gamma$ dicen que la lluvia no está en la demanda y la temperatura no está en la oferta. Esas **exclusiones** son la información que permitirá identificar.

La estructura no se puede estimar directamente por MCO, pero otra versión del sistema sí.

**Proposición 9.3** (la forma reducida). Si $B$ es invertible, el sistema [(9.3)](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html#eco09-estruct) equivale a

$$
y_t=\Pi\,x_t+v_t,\qquad \Pi=-B^{-1}\Gamma,\qquad v_t=B^{-1}u_t,\tag{9.4}
$$

con $\operatorname{Var}(v_t)=B^{-1}\Sigma B^{-\top}$ y $v_t$ no correlacionado con $x_t$.

**Demostración · [Proposición 9.3](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html#eco09-reducida).** Se despeja $y_t$ premultiplicando [(9.3)](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html#eco09-estruct) por $B^{-1}$: $y_t=-B^{-1}\Gamma x_t+B^{-1}u_t$. El error $v_t=B^{-1}u_t$ es combinación lineal de $u_t$, así que tiene media cero, no se correlaciona con $x_t$ y su varianza es $B^{-1}\Sigma(B^{-1})^\top$. $\blacksquare$

∎

La **forma reducida** (*reduced form*) escribe cada endógena solo en función de las exógenas, que no están correlacionadas con el error. Por eso MCO, ecuación por ecuación, la estima bien. Sus coeficientes no son los de las curvas: dicen **cuánto se mueve el equilibrio** cuando cambia una exógena. Con las 311 semanas y las tres exógenas (temperatura, lluvia y lluvia anterior), MCO da

|  | temperatura | lluvia | lluvia anterior |
|---|---|---|---|
| $\ln q$ | $-0{,}01043$ | $-0{,}00215$ | $-0{,}00095$ |
| $\ln p$ | $-0{,}01641$ | $+0{,}00234$ | $+0{,}00108$ |

Un grado más de temperatura baja el precio un $1{,}6\,\%$ y la cantidad un $1{,}0\,\%$ (el frío sube la demanda; el calor, la baja); cien milímetros más de lluvia suben el precio $23\,\%$ y bajan la cantidad $21{,}5\,\%$ (la oferta se contrae). R² es $0{,}861$ y $0{,}902$.

*Diagrama: **Desplazar una curva dibuja la otra.** Tres mercados simulados de 40 semanas. A la izquierda solo se mueve la demanda y los equilibrios caen sobre la oferta; en el centro solo se mueve la oferta y caen sobre la demanda; a la derecha se mueven las dos y los puntos forman una nube, con una recta de MCO que no es ninguna curva. Quien mueve una curva sin tocar la otra regala la pendiente de la otra.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html#09-diagrama-4))

*Diagrama: **Estructura y forma reducida como matrices.** Arriba, $B$ y $\Gamma$ del sistema sencillo del café con los parámetros del modelo verdadero ($\beta_d=-0{,}90$, $\beta_s=0{,}60$, $\gamma=-0{,}025$, $\delta=-0{,}0035$): los ceros de $\Gamma$ son las exclusiones. Abajo, $\Pi=-B^{-1}\Gamma$, con filas $q$ y $p$ y columnas constante, temperatura y lluvia. Cada columna de $\Pi$ es el vector en que se mueve el equilibrio.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html#09-diagrama-5))

Un recuento muestra el problema de fondo. $\Pi$ tiene $GK$ números y la estructura, $G(G+K)$ (más las covarianzas): la forma reducida **no alcanza** para recuperar la estructura sin información extra. Esa información son las exclusiones.

## El problema de la identificación

Dos economistas ven los mismos datos y escriben estructuras distintas con la misma forma reducida. ¿Cómo se sabe cuál es la verdadera? La respuesta es que, sin restricciones, **no se sabe**.

**Proposición 9.4** (estructuras observacionalmente equivalentes). Sea $F$ cualquier matriz $G\times G$ invertible. El sistema $FB\,y_t+F\Gamma\,x_t=Fu_t$ tiene la misma forma reducida que [(9.3)](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html#eco09-estruct): $-(FB)^{-1}F\Gamma=-B^{-1}\Gamma=\Pi$.

**Demostración · [Proposición 9.4](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html#eco09-equivalentes).** $(FB)^{-1}=B^{-1}F^{-1}$, así que $-(FB)^{-1}F\Gamma=-B^{-1}F^{-1}F\Gamma=-B^{-1}\Gamma$. El error $Fu_t$ tiene covarianza $F\Sigma F^\top$, otra matriz, pero los datos solo ven $y_t$ y $x_t$ y producen la misma $\Pi$ y la misma $\operatorname{Var}(v_t)$ con otra $\Sigma$ compatible. $\blacksquare$

∎

Una fila de $FB\,y+F\Gamma\,x$ es una **mezcla** de las ecuaciones originales. Si $F$ promedia la demanda y la oferta, la «ecuación» resultante, $q=\tfrac12(a_d+a_s)+\tfrac12(\beta_d+\beta_s)p+\tfrac12\gamma T+\tfrac12\delta L+\tfrac12(u+v)$, es tan compatible con los datos como la demanda. Se distingue de ella en algo: **incluye** la lluvia, y la demanda la excluye. Esa es la idea de la identificación.

**Definición 9.5** (ecuación identificada). Una ecuación del sistema, normalizada (su coeficiente en una endógena vale 1) y sujeta a las restricciones del modelo, está **identificada** (*identified*) si ninguna mezcla de las ecuaciones la satisface salvo ella misma, es decir, si su fila de $[B\ \Gamma]$ queda determinada por $\Pi$. Se llama **exactamente identificada** (*just identified*) si lo hace con las mínimas restricciones, **sobreidentificada** (*overidentified*) si sobran, y **subidentificada** (*underidentified*) si no se puede determinar.

Las restricciones usuales son las **exclusiones** (*exclusion restrictions*): coeficientes que valen cero. Se resumen en la tabla de qué variable entra en qué ecuación. Hay otras, como restricciones entre coeficientes de distintas ecuaciones o sobre la covarianza $\Sigma$ de los errores (la factorización de Cholesky del [cap. 11](https://aaramirez.github.io/mate-econometria/11-var-y-johansen.html) es una de ellas). Aquí se estudian las exclusiones, que son las del modelo del café.

*Diagrama: **La tabla de exclusiones del café.** La demanda incluye cantidad, precio, constante y temperatura, y excluye la lluvia y la lluvia anterior (2 exclusiones). La oferta incluye lluvia y lluvia anterior y excluye la temperatura (1 exclusión). Con $G=2$ se necesita al menos $G-1=1$ exclusión por ecuación: la oferta es exacta; la demanda, sobreidentificada en grado 1.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html#09-diagrama-6))

## Condiciones de orden y de rango (demostración de la de rango)

Para decidir si una ecuación está identificada hace falta una regla que se pueda aplicar. Se ordena la ecuación que se estudia como la primera. Sea $A=[B\ \ \Gamma]$ la matriz de $G\times(G+K)$ con todos los coeficientes (la constante incluida en las exógenas). De la ecuación 1 se cuentan: $G_1$ endógenas incluidas (con la dependiente), $K_1$ exógenas incluidas, y $m=(G-G_1)+(K-K_1)$ variables excluidas en total. Sea $A_1^*$ la matriz de $(G-1)\times m$ que tiene, en las filas de las **otras** ecuaciones y en las columnas de las variables **excluidas** de la primera, los coeficientes de $A$.

**Teorema 9.6** (condición de rango). La ecuación 1 está identificada si y solo si $\operatorname{rango}(A_1^*)=G-1$.

**Demostración · [Teorema 9.6](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html#eco09-rango).** Por la proposición [Proposición 9.4](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html#eco09-equivalentes), las estructuras compatibles con $\Pi$ son $\tilde A=FA$ con $F$ invertible. La primera fila de $\tilde A$ es $f^\top A$, donde $f^\top=(f_1,f_2,\dots,f_G)$ es la primera fila de $F$. Para que esa fila sea una ecuación **admisible** debe respetar las exclusiones de la ecuación 1, es decir, tener ceros en las $m$ columnas excluidas. Escribiendo $A_E$ para las $m$ columnas excluidas de todo $A$ ($G\times m$), eso es $f^\top A_E=0$.

La primera fila de $A_E$ es cero (la ecuación 1 las excluye), así que $f^\top A_E=\sum_{j\ge2}f_j\,(\text{fila } j \text{ de } A_E)=\tilde f^\top A_1^*$, con $\tilde f=(f_2,\dots,f_G)^\top$. La condición queda $\tilde f^\top A_1^*=0$.

($\Leftarrow$) Si $\operatorname{rango}(A_1^*)=G-1$, sus $G-1$ filas son linealmente independientes y $\tilde f^\top A_1^*=0$ solo tiene la solución $\tilde f=0$. Entonces la fila admisible es $f_1\cdot(\text{fila 1 de }A)$, y la normalización fija $f_1=1$: la ecuación es la original, única. Está identificada.

($\Rightarrow$) Si $\operatorname{rango}(A_1^*)<G-1$, las filas de $A_1^*$ son linealmente dependientes y existe $\tilde f\ne0$ con $\tilde f^\top A_1^*=0$. Con $f_1=1$, $f^\top A$ es una ecuación distinta de la 1 (mezcla de las otras con la 1), que respeta las mismas exclusiones y es compatible con $\Pi$. Si su coeficiente en la variable normalizada no valiera 1, se reescala. Hay entonces dos ecuaciones admisibles con los mismos datos: no está identificada. $\blacksquare$

∎

El rango es un cálculo con los coeficientes verdaderos, que no se conocen. En la práctica se verifica que los coeficientes de las variables excluidas, en las demás ecuaciones, no se anulen o se repitan: con valores «genéricos» el rango solo depende de **qué casillas de la tabla están vacías**, y eso sí se puede revisar. Una consecuencia inmediata es la condición más conocida.

**Corolario 9.7** (condición de orden). Si la ecuación 1 está identificada, entonces $m\ge G-1$: debe excluir al menos $G-1$ variables. Equivalentemente, $K-K_1\ge G_1-1$: las exógenas excluidas deben ser al menos tantas como las endógenas incluidas del lado derecho.

**Demostración · [Corolario 9.7](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html#eco09-orden).** $A_1^*$ tiene $G-1$ filas y $m$ columnas, y su rango es a lo sumo $\min(G-1,m)$. Para que sea $G-1$ (teorema [Teorema 9.6](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html#eco09-rango)) hace falta $m\ge G-1$. Como $m=(G-G_1)+(K-K_1)$, la desigualdad equivale a $K-K_1\ge G_1-1$. $\blacksquare$

∎

La condición de orden es **necesaria pero no suficiente**: cuenta variables excluidas, no mira si aportan información distinta. El rango sí.

*Diagrama: **Orden sin rango.** Un sistema de tres ecuaciones donde la 1 y la 3 excluyen las mismas variables ($y_3$ y $x_2$). La ecuación 1 cumple el orden (2 exclusiones, $G-1=2$), pero en $A_1^*$ la fila de la ecuación 3 es cero y el rango es 1: cualquier mezcla de las ecuaciones 1 y 3 respeta las mismas exclusiones, y los datos no las pueden separar.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html#09-diagrama-7))

En el café, para la **demanda**, $A_1^*=(-\delta_1,\ -\delta_2)$, los coeficientes de la lluvia y de la lluvia anterior en la oferta: $1\times2$ con rango 1 si alguno no es cero, que es $G-1$. Para la **oferta**, $A^*=(-\gamma)$, el coeficiente de la temperatura en la demanda: rango 1 si $\gamma\ne0$. Las dos están identificadas, la oferta con una exclusión (orden con igualdad) y la demanda con dos (una de más).

> **Laboratorio interactivo: Marca qué variables excluye cada ecuación y mira si la condición de rango se cumple**
>
> Una tabla de casillas con las variables de un sistema pequeño (con la opción de una tercera ecuación, de existencias de los tostadores). Marcas qué variable entra en qué ecuación y el laboratorio cuenta las exclusiones, calcula el rango de $A^*$ de cada ecuación y dice si queda subidentificada, exacta o sobreidentificada. Hay un ejemplo donde el orden se cumple y el rango no. ¿Qué pasa si la oferta incluye también la temperatura? ¿Y si la demanda y la oferta incluyen las mismas variables?
>
> Cada fila es una ecuación; marca las variables que incluye (la constante entra siempre). Condición de orden: variables excluidas ≥ G − 1. Condición de rango: la matriz A*, formada con los coeficientes de las variables excluidas en las *otras* ecuaciones, debe tener rango G − 1. Los coeficientes de las casillas marcadas son números fijos cualquiera (semilla 2026): con valores «genéricos» el rango depende solo de qué casillas están marcadas.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html#09-lab-2

## Mínimos cuadrados indirectos

Si la ecuación está **exactamente** identificada, la forma reducida alcanza para despejar sus coeficientes. El método es **mínimos cuadrados indirectos** (MCI, *indirect least squares*, ILS): (1) estimar la forma reducida por MCO; (2) resolver para los parámetros estructurales. Para la oferta del café, la temperatura no la toca (la oferta la excluye), así que mueve solo la demanda: en la forma reducida, un grado de temperatura mueve el equilibrio **a lo largo de la oferta**, y el cociente entre el cambio de la cantidad y el del precio es su pendiente:

$$
\hat\beta_s^{\,\text{MCI}}=\frac{\hat\pi_{q,T}}{\hat\pi_{p,T}}=\frac{-0{,}01043}{-0{,}01641}=0{,}636.
$$

El modelo verdadero tiene 0,60. Con el error de muestreo (un e.e. de $0{,}050$), la distancia es de menos de un error estándar.

*Diagrama: **MCI de la oferta.** A la izquierda, el plano de los cambios: un grado más de temperatura mueve el equilibrio $-0{,}0164$ en el precio y $-0{,}0104$ en la cantidad, a lo largo de la oferta (pendiente $0{,}636$); la demanda verdadera (−0,90) se dibuja como referencia. A la derecha, el cálculo con los dos coeficientes de la forma reducida.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html#09-diagrama-8))

El nombre «indirecto» sugiere un método aparte, pero es uno que ya se conoce.

**Proposición 9.8** (MCI es VI cuando la ecuación es exacta). Sea la ecuación $y_1=\beta\,y_2+x_1^\top\gamma+u$ con una endógena a la derecha, exactamente identificada por una exógena excluida $z$ (la que está en el sistema, pero no en esta ecuación). El estimador de MCI de $\beta$ es el de variables instrumentales con $z$ como instrumento de $y_2$.

**Demostración · [Proposición 9.8](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html#eco09-mci-vi).** Sean $\tilde y_1$, $\tilde y_2$ y $\tilde z$ los residuos de regresar cada una sobre las exógenas incluidas $x_1$ (Frisch-Waugh-Lovell, [cap. 2](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html)). Como la ecuación es exacta, las exógenas del sistema son $x_1$ y $z$ (hay una sola excluida) y la forma reducida de cada endógena es una regresión sobre $[x_1\ z]$. Por Frisch-Waugh-Lovell, el coeficiente de $z$ vale $\hat\pi_{1}=\tilde z^\top\tilde y_1/\tilde z^\top\tilde z$ en la de $y_1$ y $\hat\pi_{2}=\tilde z^\top\tilde y_2/\tilde z^\top\tilde z$ en la de $y_2$. El cociente es $\hat\pi_1/\hat\pi_2=\tilde z^\top\tilde y_1/\tilde z^\top\tilde y_2$. El estimador de VI con instrumento $z$ es $\hat\beta_{VI}=(\tilde z^\top\tilde y_2)^{-1}\tilde z^\top\tilde y_1$ (cap. 7) y se obtiene del mismo cociente. $\blacksquare$

∎

Así MCI hereda la consistencia de VI. Tiene sus defectos: es un cociente de dos estimadores, de modo que en muestras pequeñas es muy variable, y su error estándar hay que calcularlo con el **método delta** (*delta method*, una aproximación lineal que da la varianza de una función de estimadores, aquí del cociente de dos coeficientes). Lo más importante: **no funciona con ecuaciones sobreidentificadas**. La demanda del café excluye dos variables y da dos respuestas: si se usa solo la exclusión de la lluvia (y se deja libre la lluvia anterior, lo que vuelve exacta la ecuación), $-0{,}00215/0{,}00234=-0{,}919$; si se usa solo la de la lluvia anterior, $-0{,}00095/0{,}00108=-0{,}874$ (con los coeficientes sin redondear; con los cinco decimales mostrados el segundo cociente daría $-0{,}880$). Las dos son consistentes si el modelo es cierto y en la muestra difieren por azar; hace falta un método que las combine.

> **Laboratorio interactivo: Forma reducida: mueve los coeficientes estructurales y mira recalcularse los de la forma reducida; vuelve atrás con mínimos cuadrados indirectos**
>
> Con cuatro deslizadores (las pendientes de la demanda y de la oferta, el efecto de la temperatura y el de la lluvia) ves cómo cambia el equilibrio cuando suben 10 grados o llueven 100 mm más, y el cálculo de $\Pi$. Vuelves atrás con los cocientes de la forma reducida. ¿A lo largo de qué curva se mueve el equilibrio cuando cambia la temperatura? ¿Qué pasa con $\gamma=0$? ¿Y con los coeficientes estimados en 311 semanas simuladas?
>
> Sistema con las dos exclusiones del curso: demanda q = a_d + β_d p + γ temp + u y oferta q = a_s + β_s p + δ lluvia + v. La forma reducida es Π = −B⁻¹Γ: π(p, temp) = γ/(β_s − β_d), π(q, temp) = β_sπ(p, temp), π(p, lluvia) = −δ/(β_s − β_d) y π(q, lluvia) = β_dπ(p, lluvia). Los mínimos cuadrados indirectos vuelven atrás con cocientes: β_s = π(q, temp)/π(p, temp) y β_d = π(q, lluvia)/π(p, lluvia). Con γ = 0 o δ = 0 la ecuación deja de estar identificada.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html#09-lab-3

## Mínimos cuadrados en dos etapas en un sistema

El método general es el de **mínimos cuadrados en dos etapas** (MC2E, *two-stage least squares*, 2SLS) del [cap. 7](https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html), aplicado a cada ecuación con **todas las exógenas del sistema** como instrumentos. Para la demanda del café:

1. **Primera etapa.** Regresar el precio sobre las exógenas del sistema (temperatura, lluvia, lluvia anterior) y guardar el precio ajustado $\hat p_t$, que solo contiene lo que mueven las exógenas. En la tabla de arriba, la regresión de $\ln p$ tiene $R^2=0{,}902$ y las dos lluvias aportan una $F$ de 513 (sin ajuste por heterocedasticidad).
2. **Segunda etapa.** Regresar $q_t$ sobre $\hat p_t$ y la temperatura. La pendiente es la elasticidad de la demanda.

Da $-0{,}911$ (e.e. $0{,}0345$), contra $-0{,}707$ de MCO y el verdadero $-0{,}90$. Para la oferta (instrumento: la temperatura) da $+0{,}636$ (e.e. $0{,}050$), idéntico a MCI, como debe ser en una ecuación exacta. Las exclusiones son las que dan instrumentos: la oferta usa la temperatura porque la oferta la excluye y la demanda la incluye; la demanda usa la lluvia por lo mismo. La condición de orden es, en este lenguaje, tener al menos tantos instrumentos excluidos como endógenas del lado derecho.

*Diagrama: **Las dos etapas para la demanda del café.** Primera etapa: el logaritmo del precio sobre temperatura, lluvia y lluvia anterior ($R^2=0{,}902$). Segunda: la cantidad sobre el precio ajustado y la temperatura, con pendiente $-0{,}911$. Los errores estándar de la segunda etapa «a mano» son incorrectos, porque los residuos se calcularían con el precio ajustado; las bibliotecas los calculan con el precio verdadero.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html#09-diagrama-9))

Falta explicar la relación entre las dos respuestas de MCI (−0,919 y −0,874) y la de dos etapas (−0,911). Es un promedio ponderado.

**Proposición 9.9** (MC2E como promedio de los cocientes de MCI). Sea una ecuación con una endógena a la derecha, $y_1=\beta y_2+x_1^\top\gamma+u$, e instrumentos excluidos $z_1,\dots,z_r$. Sean $\hat\pi_{1k}$ y $\hat\pi_{2k}$ los coeficientes de $z_k$ en las formas reducidas de $y_1$ y de $y_2$, y $r_k=\hat\pi_{1k}/\hat\pi_{2k}$ el cociente de MCI de cada instrumento. Si los instrumentos (descontadas las exógenas incluidas) son ortogonales entre sí, con $s_k=\tilde z_k^\top\tilde z_k$,

$$
\hat\beta_{MC2E}=\sum_{k=1}^rw_k\,r_k,\qquad w_k=\frac{\hat\pi_{2k}^{\,2}\,s_k}{\sum_j\hat\pi_{2j}^{\,2}\,s_j}.\tag{9.5}
$$

**Demostración · [Proposición 9.9](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html#eco09-promedio).** Con tildes se indican los residuos de regresar sobre $x_1$. Por Frisch-Waugh-Lovell, la primera etapa produce $\tilde y_2^{\,\text{aj}}=\sum_k\hat\pi_{2k}\tilde z_k$ y $\hat\beta_{MC2E}=\dfrac{(\tilde y_2^{\text{aj}})^\top\tilde y_1}{(\tilde y_2^{\text{aj}})^\top\tilde y_2}$. Por ortogonalidad, $\tilde z_k^\top\tilde y_1=\hat\pi_{1k}s_k$ y $\tilde z_k^\top\tilde y_2=\hat\pi_{2k}s_k$. Entonces el numerador es $\sum_k\hat\pi_{2k}\hat\pi_{1k}s_k$ y el denominador $\sum_k\hat\pi_{2k}^2s_k$; como $\hat\pi_{1k}=r_k\hat\pi_{2k}$, el numerador es $\sum_kr_k\hat\pi_{2k}^2s_k$ y queda [(9.5)](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html#eco09-pesos). $\blacksquare$

∎

En el café, los dos instrumentos casi no están correlacionados (la lluvia de una semana y la anterior, $-0{,}016$) y las pesas son $0{,}82$ para la lluvia y $0{,}18$ para la anterior: $0{,}82\times(-0{,}919)+0{,}18\times(-0{,}874)=-0{,}911$, la respuesta de MC2E. Un instrumento fuerte pesa más; uno débil casi no cuenta. La sobreidentificación sirve para otra cosa: la **prueba de Sargan** (cap. 7) contrasta si los dos instrumentos dan la misma respuesta salvo por azar. Con la demanda del café da $0{,}258$ ($p=0{,}611$, un grado de libertad): no se rechaza.

## Estimación de sistema completo: tres etapas y máxima verosimilitud con información limitada

MC2E estima cada ecuación por separado y desperdicia dos cosas: que los errores de distintas ecuaciones pueden estar correlacionados, y que las restricciones de una ecuación informan sobre las otras. Los métodos de **información completa** (*full information*) usan todo el sistema a la vez.

**Tres etapas** (MC3E, *three-stage least squares*, 3SLS). Se apilan las ecuaciones $y_i=Z_i\delta_i+\varepsilon_i$, $i=1,\dots,G$, donde $Z_i$ reúne las variables del lado derecho (endógenas y exógenas) de la ecuación $i$, y $\operatorname{Var}(\varepsilon)=\Sigma\otimes I_n$. Los pasos son tres: (1) MC2E ecuación por ecuación, para obtener residuos; (2) con ellos estimar $\hat\Sigma$; (3) mínimos cuadrados generalizados sobre el sistema apilado con las variables ajustadas $\hat Z_i=P_XZ_i$ (la proyección sobre las exógenas $X$ de todo el sistema):

$$
\hat\delta_{3SLS}=\bigl(\hat Z^\top(\hat\Sigma^{-1}\otimes I)\hat Z\bigr)^{-1}\hat Z^\top(\hat\Sigma^{-1}\otimes I)\,y,\tag{9.6}
$$

con $\hat Z=\operatorname{diag}(\hat Z_1,\dots,\hat Z_G)$. Es el MCG (**mínimos cuadrados generalizados**, *generalized least squares*, GLS) factible del [cap. 4](https://aaramirez.github.io/mate-econometria/04-minimos-cuadrados-generalizados.html) con los instrumentos del [cap. 7](https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html). Se enuncia, sin demostrar, que es consistente y que es **más eficiente** que MC2E si las ecuaciones tienen errores correlacionados y alguna está sobreidentificada. Coincide con MC2E si $\Sigma$ es diagonal o si todas las ecuaciones son exactamente identificadas. En el café, la correlación de los residuos entre la demanda y la oferta es casi cero (los datos se simularon con errores independientes), y MC3E da lo mismo que MC2E: demanda $-0{,}911$, temperatura $-0{,}0255$; oferta $0{,}635$, lluvia $-0{,}00364$ y lluvia anterior $-0{,}00163$. Su costo: un error de especificación (por ejemplo, una exclusión falsa) en una ecuación **contagia** a las demás.

**Máxima verosimilitud con información limitada** (MVIL, *limited information maximum likelihood*, LIML). Estima una ecuación a la vez, pero con la verosimilitud conjunta de las endógenas que entran en ella. Pertenece a la **familia $\kappa$**: para un número $\kappa$, el estimador es

$$
\hat\delta_\kappa=\bigl(Z^\top(I-\kappa M_X)Z\bigr)^{-1}Z^\top(I-\kappa M_X)\,y,
$$

donde $M_X$ es la matriz aniquiladora de las exógenas del sistema.

**Proposición 9.10** (MCO y MC2E como casos de la familia κ). Con $\kappa=0$ se obtiene MCO y con $\kappa=1$, MC2E.

**Demostración · [Proposición 9.10](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html#eco09-kappa).** Con $\kappa=0$, $I-\kappa M_X=I$ y queda $(Z^\top Z)^{-1}Z^\top y$, MCO. Con $\kappa=1$, $I-M_X=P_X$, la proyección sobre las exógenas, y el estimador es $(Z^\top P_XZ)^{-1}Z^\top P_Xy=(\hat Z^\top Z)^{-1}\hat Z^\top y$ (porque $P_X$ es simétrica e idempotente), que es el de MC2E. $\blacksquare$

∎

MVIL elige $\kappa$ como el menor valor propio de un cociente de sumas de cuadrados (se enuncia): siempre $\hat\kappa\ge1$ y está cerca de 1 cuando la ecuación es adecuada. En la demanda, $\hat\kappa=1{,}0008$ y la pendiente es $-0{,}911$, igual que MC2E. Cuando los instrumentos son débiles, MC2E se sesga hacia MCO y MVIL no tanto; además es **invariante** a qué endógena se pone como dependiente. Por eso muchos programas lo ofrecen junto a MC2E.

*Diagrama: **Seis maneras de estimar la pendiente de la demanda.** Con las 311 semanas: MCO (−0,707, con su intervalo lejos del verdadero), las dos MCI (−0,919 y −0,874), MC2E, MC3E y MVIL, los tres en −0,911. La línea vertical es el valor del modelo verdadero (−0,90). Los intervalos son del 95 %, con errores estándar sin ajustar.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html#09-diagrama-10))

> **Laboratorio interactivo: Sesgo de simultaneidad: compara la pendiente de la demanda estimada por MCO y por dos etapas en mil mercados simulados**
>
> Mil mercados simulados con los parámetros del curso (50, 100 o 300 semanas cada uno; con 300 son 500 mercados, y los gráficos de abajo usan 100 por punto, para que todo tarde menos de un segundo). Ves el histograma de la pendiente de la demanda por MCO y por MC2E, con su media y la línea del valor verdadero. Antes de revelar, apuesta cuánto vale la media de MCO con 100 semanas. ¿Se achica el sesgo de MCO al pasar de 50 a 300 semanas? ¿Quién tiene mayor varianza? ¿Cómo cambia el sesgo si la lluvia mueve más la oferta?
>
> Cada una de las mil réplicas es un mercado de n semanas con el modelo del curso (temperatura N(20; 3,5), lluvia con media 41,6 mm y forma 1,5, σ_u = 0,06 y σ_v = 0,05; demanda −0,90 y oferta +0,60). MCO regresa ln q sobre ln p y la temperatura; MC2E usa la lluvia, la lluvia anterior y la temperatura como instrumentos. Para que todo tarde menos de un segundo, el histograma de arriba usa 1 000 mercados (500 si n = 300) y los dos gráficos de abajo, 100 mercados por punto. El sesgo de MCO no baja al crecer n: es de inconsistencia.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html#09-lab-4

### Práctica (en la terminal): Estima con `linearmodels.system.IV3SLS` un sistema de oferta y demanda simulado con parámetros conocidos

Vas a simular mil semanas de un mercado con los parámetros del curso (demanda −0,90, oferta +0,60), estimar cada ecuación por MCO y las dos juntas por tres etapas, y repetir con las 311 semanas reales del mercado de La Capital. Trabaja en la carpeta `econometria` del [cap. 1](https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html), con el entorno activado; si llegas directo, créala como dice el cap. 1.

```
# Windows
cd $HOME\econometria
.venv\Scripts\activate
curl.exe -O https://aaramirez.github.io/mate-econometria/datos/eco.py

# macOS y Linux
cd ~/econometria
source .venv/bin/activate
curl -O https://aaramirez.github.io/mate-econometria/datos/eco.py
```

1. Guarda este programa como `sistema.py`.

```
"""Cap. 9: un sistema de oferta y demanda con parámetros conocidos (MCO ecuación por ecuación frente a tres etapas) y el mercado semanal del curso.
Uso: python sistema.py   (en la carpeta econometria, con el entorno activado; escribe sistema.png)"""
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm
from linearmodels.iv import IV2SLS
from linearmodels.system import IV3SLS

from eco import semanal

warnings.filterwarnings("ignore")

# 1. Un mercado simulado: 1 000 semanas, con la demanda y la oferta del curso
rng = np.random.default_rng(2026)
n = 1000
temp = 20 + 3.5 * rng.normal(size=n)
lluvia = rng.gamma(1.5, 41.6 / 1.5, size=n + 1)          # la primera es la de la semana anterior
ll1, ll = lluvia[:-1], lluvia[1:]
u = rng.normal(0, 0.06, n)
v = rng.normal(0, 0.05, n)
ad, as_, bd, bs = 7.43, 4.47, -0.90, 0.60                 # demanda: ad + bd lp − 0,025 (temp − 20); oferta: as_ + bs lp − 0,0035 lluvia − 0,0015 lluvia anterior
dem = ad - 0.025 * (temp - 20) + u
ofe = as_ + 0.07 - 0.0035 * ll - 0.0015 * ll1 + v
lp = (dem - ofe) / (bs - bd)                              # el precio que iguala las dos ecuaciones
lq = ofe + bs * lp
sim = pd.DataFrame({"const": 1.0, "lq": lq, "lp": lp, "temperatura": temp, "lluvia": ll, "ll1": ll1})

# MCO ecuación por ecuación: ignora que lp se determina junto con lq
mco_d = sm.OLS(sim.lq, sim[["const", "lp", "temperatura"]]).fit()
mco_o = sm.OLS(sim.lq, sim[["const", "lp", "lluvia", "ll1"]]).fit()

# MC3E: las dos ecuaciones juntas, el precio como endógeno e instrumentos las exógenas excluidas
ecuaciones = {
    "demanda": {"dependent": sim.lq, "exog": sim[["const", "temperatura"]], "endog": sim[["lp"]], "instruments": sim[["lluvia", "ll1"]]},
    "oferta": {"dependent": sim.lq, "exog": sim[["const", "lluvia", "ll1"]], "endog": sim[["lp"]], "instruments": sim[["temperatura"]]},
}
tres = IV3SLS(ecuaciones).fit(cov_type="unadjusted")

print("Sistema simulado (n = 1000, semilla 2026)")
print(f"{'parámetro':<22}{'verdadero':>10}{'MCO':>9}{'MC3E':>9}")
filas = [("demanda: precio", bd, mco_d.params["lp"], tres.params["demanda_lp"]),
         ("demanda: temperatura", -0.025, mco_d.params["temperatura"], tres.params["demanda_temperatura"]),
         ("oferta: precio", bs, mco_o.params["lp"], tres.params["oferta_lp"]),
         ("oferta: lluvia", -0.0035, mco_o.params["lluvia"], tres.params["oferta_lluvia"]),
         ("oferta: lluvia anterior", -0.0015, mco_o.params["ll1"], tres.params["oferta_ll1"])]
for nombre, ver, a, b in filas:
    print(f"{nombre:<22}{ver:>10.4f}{a:>9.4f}{b:>9.4f}")
print(f"errores estándar del precio en la demanda: MCO {mco_d.bse['lp']:.4f}, MC3E {tres.std_errors['demanda_lp']:.4f}")
print(f"correlación de los residuos de las dos ecuaciones (MC3E): {tres.sigma.iloc[0, 1] / np.sqrt(tres.sigma.iloc[0, 0] * tres.sigma.iloc[1, 1]):.3f}")

# 2. El mercado semanal del curso (311 semanas, la primera se pierde al rezagar la lluvia)
s = semanal()
s["ll1"] = s.lluvia.shift(1)
s = s.dropna().copy()
s["const"] = 1.0
real = IV3SLS({
    "demanda": {"dependent": s.lq, "exog": s[["const", "temperatura"]], "endog": s[["lp"]], "instruments": s[["lluvia", "ll1"]]},
    "oferta": {"dependent": s.lq, "exog": s[["const", "lluvia", "ll1"]], "endog": s[["lp"]], "instruments": s[["temperatura"]]},
}).fit(cov_type="unadjusted")
ols_real = sm.OLS(s.lq, s[["const", "lp", "temperatura"]]).fit()
ols_of = sm.OLS(s.lq, s[["const", "lp", "lluvia", "ll1"]]).fit()
mci_of = sm.OLS(s.lq, s[["const", "temperatura", "lluvia", "ll1"]]).fit().params["temperatura"] / sm.OLS(s.lp, s[["const", "temperatura", "lluvia", "ll1"]]).fit().params["temperatura"]
dos = IV2SLS(s.lq, s[["const", "temperatura"]], s[["lp"]], s[["lluvia", "ll1"]]).fit(cov_type="unadjusted")
print("\nMercado semanal de La Capital (311 semanas)")
print(f"demanda, precio: MCO {ols_real.params['lp']:.3f} | MC2E {dos.params['lp']:.3f} (e.e. {dos.std_errors['lp']:.3f}) | MC3E {real.params['demanda_lp']:.3f}")
print(f"oferta, precio: MCO {ols_of.params['lp']:.3f} | MCI {mci_of:.3f} | MC3E {real.params['oferta_lp']:.3f}")
print(f"Sargan de la demanda: {dos.sargan.stat:.3f} (p = {dos.sargan.pval:.3f})")

fig, ejes = plt.subplots(1, 2, figsize=(10, 3.8))
for eje, titulo, (ver, a, b) in zip(ejes, ("demanda: pendiente del precio", "oferta: pendiente del precio"),
                                    ((bd, mco_d.params["lp"], tres.params["demanda_lp"]), (bs, mco_o.params["lp"], tres.params["oferta_lp"]))):
    eje.bar(["MCO", "MC3E"], [a, b], color=["tab:red", "tab:blue"], width=0.5)
    eje.axhline(ver, ls="--", c="green")
    eje.set_title(titulo + f" (verdadera {ver:+.2f})")
plt.tight_layout()
plt.savefig("sistema.png", dpi=120)
plt.show()
```

2. Córrelo:

```
# Windows
python sistema.py

# macOS y Linux
python3 sistema.py
```

3. En R, `AER::ivreg` estima cada ecuación por MC2E y `systemfit::systemfit(..., method = "3SLS", inst = ...)` el sistema.

**Qué observar:** que en el sistema simulado MCO da $-0{,}64$ para la demanda y $0{,}34$ para la oferta (lejos de $-0{,}90$ y $0{,}60$) y MC3E recupera $-0{,}898$ y $0{,}584$; que los errores estándar de MCO son más chicos ($0{,}018$ contra $0{,}023$) y engañan, porque MCO es precisa respecto de un número equivocado; que la correlación de los residuos del sistema es casi cero ($0{,}03$), así que MC3E y MC2E coinciden; y que con los datos reales salen $-0{,}707$ (MCO) y $-0{,}911$ (MC2E y MC3E) para la demanda, y $0{,}326$ (MCO), $0{,}636$ (MCI) y $0{,}635$ (MC3E) para la oferta, con un Sargan de $0{,}258$ ($p=0{,}611$).

> **En la práctica.** **Dónde vive la simultaneidad.** Los modelos de oferta y demanda se usan para estimar elasticidades de bienes (café, energía, planes de telecomunicaciones) con desplazadores de costos y del clima, y los modelos macroeconómicos de los bancos centrales fueron sistemas de ecuaciones simultáneas hasta que la crítica de Lucas (cap. 1) y los VAR ([cap. 11](https://aaramirez.github.io/mate-econometria/11-var-y-johansen.html)) cambiaron el estilo. En Python, `linearmodels.system.IV3SLS` y `linearmodels.iv` (`IV2SLS`, `IVLIML`); en R, `AER::ivreg` y `systemfit`; en Stata, `reg3` y `ivregress`.

## Ejercicios

**Ejercicio 9.1** ★☆☆. Un sistema tiene $G=3$ ecuaciones y $K=4$ exógenas. La ecuación 1 incluye 2 endógenas (con la dependiente) y 2 exógenas. ¿Cuántas variables excluye? ¿Cumple la condición de orden? ¿Está exacta o sobreidentificada?

**Pista.** Cuenta $m=(G-G_1)+(K-K_1)$ y compara con $G-1$.

**Solución.** Excluye $(3-2)+(4-2)=3$ variables, y $G-1=2$. Cumple el orden con una de sobra: si además cumple el rango, está sobreidentificada en grado 1.

**Ejercicio 9.2** ★☆☆. En el café, la demanda incluye la temperatura y la oferta incluye la lluvia. ¿Qué pasaría con la identificación de cada ecuación si se descubre que la temperatura también afecta la oferta (el calor seca los cafetales)?

**Pista.** Mira qué exclusión desaparece de la oferta y qué instrumento pierde la demanda.

**Solución.** La oferta pierde su exclusión de la temperatura: queda con cero exclusiones y subidentificada. La demanda sigue excluyendo la lluvia, pero la temperatura ya no es un buen instrumento para la oferta; la demanda, en cambio, sigue identificada con la lluvia. Solo una de las dos curvas se puede recuperar.

**Ejercicio 9.3** ★★☆. Demuestra que con una oferta $q=\beta_sp+\delta L+v$ y una demanda $q=\beta_dp+\gamma T+u$, con $u$, $v$, $L$ y $T$ independientes, la pendiente de MCO en la oferta (descontada la lluvia) converge a $\beta_s-\dfrac{\sigma_v^2(\beta_s-\beta_d)}{\gamma^2\sigma_T^2+\sigma_u^2+\sigma_v^2}$. Con $\gamma=-0{,}025$, $\sigma_u=0{,}06$ y $\sigma_v=0{,}05$ (los del modelo simulado) y $\sigma_T^2\approx17{,}7$ (la varianza de la temperatura en los datos reales de las 311 semanas; en la simulación del laboratorio es $3{,}5^2=12{,}25$), calcula el límite y compáralo con $0{,}326$.

**Pista.** Repite la demostración de [Proposición 9.1](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html#eco09-sesgo) con los papeles cambiados: ahora $\operatorname{Cov}(p,v)<0$ y $\operatorname{Var}(p)$ incluye $\gamma^2\sigma_T^2$.

**Solución.** De $p=(\gamma T+u-v-\delta L)/(\beta_s-\beta_d)$ (se iguala y se despeja con la lluvia ya descontada), $\operatorname{Cov}(p,v)=-\sigma_v^2/(\beta_s-\beta_d)$ y $\operatorname{Var}(p)=(\gamma^2\sigma_T^2+\sigma_u^2+\sigma_v^2)/(\beta_s-\beta_d)^2$. El límite es $\beta_s+\operatorname{Cov}(p,v)/\operatorname{Var}(p)$, como en el enunciado. Con los números: $\gamma^2\sigma_T^2=0{,}0110$, el denominador es $0{,}0171$ y el sesgo es $-0{,}0025\times1{,}5/0{,}0171=-0{,}219$, así que el límite es $0{,}381$. MCO dio $0{,}326$ con 311 semanas, a menos de dos errores estándar ($0{,}032$) del límite: el sesgo de la oferta tiene el signo contrario al de la demanda. (Con la temperatura de la simulación, $\sigma_T^2=12{,}25$, el límite sería $0{,}327$.)

**Ejercicio 9.4** ★★☆. Con $\beta_d=-0{,}90$, $\beta_s=0{,}60$, $\gamma=-0{,}025$ y $\delta=-0{,}0035$, calcula los cuatro coeficientes de $\Pi$ relativos a la temperatura y a la lluvia, y comprueba que los cocientes de la forma reducida devuelven $\beta_s$ y $\beta_d$.

**Pista.** $\pi_{p,T}=\gamma/(\beta_s-\beta_d)$ y $\pi_{q,T}=\beta_s\pi_{p,T}$; para la lluvia, $\pi_{p,L}=-\delta/(\beta_s-\beta_d)$ y $\pi_{q,L}=\beta_d\pi_{p,L}$.

**Solución.** Con $\beta_s-\beta_d=1{,}5$: $\pi_{p,T}=-0{,}01667$, $\pi_{q,T}=-0{,}01$, $\pi_{p,L}=0{,}002333$ y $\pi_{q,L}=-0{,}0021$. Los cocientes: $\pi_{q,T}/\pi_{p,T}=0{,}60=\beta_s$ y $\pi_{q,L}/\pi_{p,L}=-0{,}90=\beta_d$.

**Ejercicio 9.5** ★★☆. Construye un sistema de tres ecuaciones en que la ecuación 1 cumple la condición de orden y no la de rango, y encuentra explícitamente una mezcla de ecuaciones que respeta las mismas exclusiones.

**Pista.** Haz que la ecuación 3 excluya lo mismo que la 1, como en el diagrama 7. Una mezcla $\text{ec.}1+\lambda\cdot\text{ec.}3$ conserva los ceros.

**Solución.** Si las ecuaciones 1 y 3 tienen ceros en las mismas columnas (por ejemplo, $y_3$ y $x_2$), la combinación $\text{ec.}1+\lambda\,\text{ec.}3$ tiene ceros en esas columnas para todo $\lambda$ y los coeficientes de las demás variables cambian con $\lambda$. Hay una infinidad de ecuaciones admisibles y compatibles con $\Pi$: el rango de $A_1^*$ es 1, no 2.

**Ejercicio 9.6** ★★★. Demuestra que en una ecuación exactamente identificada con **dos** endógenas a la derecha y dos exógenas excluidas, MCI coincide con VI usando esas dos exógenas como instrumentos. (Extiende la demostración de [Proposición 9.8](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html#eco09-mci-vi) con matrices.)

**Pista.** Con $\tilde Y_2$ ($n\times2$) y $\tilde Z$ ($n\times2$) los residuos sobre las exógenas incluidas, $\hat\Pi_1=(\tilde Z^\top\tilde Z)^{-1}\tilde Z^\top\tilde y_1$ y $\hat\Pi_2=(\tilde Z^\top\tilde Z)^{-1}\tilde Z^\top\tilde Y_2$. Se busca $\beta$ tal que $\hat\Pi_1=\hat\Pi_2\beta$.

**Solución.** La estructura exige $\Pi_1=\Pi_2\beta$ (los coeficientes de las excluidas en la forma reducida de $y_1$ son los de $Y_2$ por $\beta$). Si $\hat\Pi_2$ es cuadrada e invertible, $\hat\beta_{MCI}=\hat\Pi_2^{-1}\hat\Pi_1=(\tilde Z^\top\tilde Y_2)^{-1}(\tilde Z^\top\tilde Z)(\tilde Z^\top\tilde Z)^{-1}\tilde Z^\top\tilde y_1=(\tilde Z^\top\tilde Y_2)^{-1}\tilde Z^\top\tilde y_1$, que es el estimador de VI con $\tilde Z$ como instrumentos.

**Ejercicio 9.7** ★★★. **Simulación.** Con `np.random.default_rng(2026)`, simula 1 000 mercados de 100 semanas como los del laboratorio 4 (temperatura $20+3{,}5\,N(0,1)$, lluvia gamma con media 41,6 y forma 1,5, $\sigma_u=0{,}06$, $\sigma_v=0{,}05$), estima la pendiente de la demanda por MCO y por MC2E, y compara el promedio de MCO con el límite $-0{,}664$ de la proposición. ¿Por qué no coinciden exactamente?

**Pista.** El límite supone $n\to\infty$ y usa $\operatorname{Var}(\delta^\top z)=0{,}0167$, la del desplazador de la oferta (lluvia de la semana y la anterior) **en la simulación**: con los datos reales, que tienen más variación en la lluvia, es $0{,}0283$ y el límite sería $-0{,}743$. Con $n=100$ hay sesgo de muestra finita además del de simultaneidad.

**Solución.** El promedio de MCO sale cerca de $-0{,}654$ y el de MC2E cerca de $-0{,}899$. El límite teórico, $-0{,}664$, se aplica a la muestra infinita; con 100 datos el promedio difiere unos milésimos por el sesgo de muestra finita y por el azar de las 1 000 réplicas.

## Con la IA

### Prompt para la IA: Revisa la identificación de mi sistema

```
Te paso un sistema de ecuaciones simultáneas: las endógenas y las exógenas, y qué variables incluye cada ecuación. Dime, ecuación por ecuación: cuántas variables excluye; si cumple la condición de orden; el rango de la matriz $A^*$ (la formada por los coeficientes de las variables excluidas en las otras ecuaciones) con coeficientes genéricos; si queda exacta, sobreidentificada o subidentificada; qué estimador usarías (MCI, MC2E, MC3E o MVIL) y por qué; y si alguna exclusión te parece difícil de defender económicamente. Después propón una prueba para chequear la validez de los instrumentos sobrantes.
```

## La idea clave

En un sistema donde las variables se determinan unas a otras, MCO sobre una ecuación es inconsistente: el precio depende de los errores de la demanda y de la oferta, y la pendiente estimada es un promedio de las dos curvas. La forma reducida, $\Pi=-B^{-1}\Gamma$, sí se estima bien, pero no dice qué curva es cuál. Una ecuación se recupera si excluye variables que las otras ecuaciones sí incluyen (condición de rango, con la de orden como requisito): exactamente identificada, MCI da la respuesta y es VI; sobreidentificada, MC2E promedia las respuestas posibles; y con todo el sistema, MC3E y MVIL confirman. En el café, la temperatura mueve solo la demanda, la lluvia solo la oferta, y así salen $0{,}636$ para la oferta y $-0{,}911$ para la demanda.

*Una ecuación de un sistema se identifica por las variables que excluye y que las otras sí incluyen.*

## Pruébate

### Pruébate

- **¿Por qué MCO no estima la demanda en un mercado?**
  Respuesta: Porque el precio se determina junto con la cantidad y depende del error de la demanda: $\operatorname{Cov}(p,u)\ne0$ y MCO converge a un promedio de las pendientes de las dos curvas.
- **¿Qué dice cada columna de $\Pi=-B^{-1}\Gamma$?**
  Respuesta: Cuánto se mueve el equilibrio (la cantidad y el precio) cuando cambia esa variable exógena.
- **¿Qué cuenta la condición de orden y por qué no basta?**
  Respuesta: Cuenta las variables excluidas (al menos $G-1$); no basta porque no mira si las exclusiones aportan información distinta.
- **¿Cuándo MCI es lo mismo que VI?**
  Respuesta: Cuando la ecuación está exactamente identificada: el cociente de los coeficientes de la forma reducida es el cociente de VI.
- **¿Por qué MCI no sirve en la demanda del café?**
  Respuesta: Porque está sobreidentificada: da dos respuestas (−0,919 y −0,874), y MC2E las combina con pesos $\hat\pi_{2k}^2s_k$.
- **¿Cuándo MC3E coincide con MC2E?**
  Respuesta: Cuando $\Sigma$ es diagonal o cuando todas las ecuaciones están exactamente identificadas.
- **¿Qué valor de $\kappa$ da MC2E en la familia $\kappa$?**
  Respuesta: $\kappa=1$ (y $\kappa=0$ da MCO); MVIL usa $\hat\kappa\ge1$.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué fue la Comisión Cowles y qué aportó Haavelmo al problema de la simultaneidad?
   Pista: busca «Haavelmo probability approach econometrics Cowles Commission».
2. ¿Qué es la identificación por heterocedasticidad de Rigobon?
   Pista: busca «Rigobon identification through heteroskedasticity».
3. ¿Qué es el estimador de Fuller y por qué se prefiere a MVIL con instrumentos débiles?
   Pista: busca «Fuller k-class estimator modified LIML weak instruments».
4. ¿Qué es la prueba de Anderson-Rubin y por qué sirve cuando el instrumento es débil?
   Pista: busca «Anderson-Rubin test weak instruments».
5. ¿En qué se diferencia un sistema de ecuaciones simultáneas de un VAR estructural?
   Pista: busca «structural VAR vs simultaneous equations Sims».
6. ¿Qué es la prueba de sobreidentificación de Hansen y cómo se generaliza la de Sargan?
   Pista: busca «Hansen J test overidentifying restrictions».

## Para saber más

### Para saber más

- [linearmodels: sistemas de ecuaciones](https://bashtage.github.io/linearmodels/system/index.html) · la documentación de los modelos de sistema de linearmodels (IV3SLS), en inglés
- [linearmodels: modelos de variables instrumentales](https://bashtage.github.io/linearmodels/iv/introduction.html) · IV2SLS, IVLIML e IVGMM, con ejemplos, en inglés
- [Simultaneous equations model](https://en.wikipedia.org/wiki/Simultaneous_equations_model) · el modelo, la identificación y los estimadores, en inglés
- [Identification (statistics)](https://en.wikipedia.org/wiki/Identifiability) · la idea de identificabilidad en estadística y econometría, en inglés
- [Econometría con R: regresión con variables instrumentales](https://www.econometrics-with-r.org/12-ivr.html) · Hanck y otros: ivreg y las pruebas de instrumentos, de libre acceso, en inglés
- [Three-stage least squares](https://en.wikipedia.org/wiki/Three-stage_least_squares) · el método de tres etapas, en inglés

---

# Regresión espuria, cointegración y corrección de errores

*Dos paseos al azar que no tienen nada que ver entre sí dan, regresados uno sobre otro, un R² de 0,56 y un t de 12: la regresión «descubre» una relación que no existe, y lo hace en el 81 % de los pares. Pero hay series que crecen sin rumbo y aun así están atadas: el consumo de café de los 120 trimestres del país ficticio, su precio y el ingreso de la gente suben y bajan sin volver a ninguna media, y la distancia entre el consumo y su relación de largo plazo (elasticidad de −0,393 al precio y 0,620 al ingreso) sí es estacionaria. Este capítulo separa las dos situaciones: demuestra la unicidad del vector de cointegración, describe el procedimiento de Engle-Granger, demuestra la mitad del teorema de representación de Granger y calcula el largo plazo y la velocidad de ajuste (0,396 por trimestre) del mecanismo de corrección de errores.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-econometria/10-cointegracion.html.

El material de Matemática está en proceso de curado: puede tener errores.

La demanda de café del [cap. 2](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html) se estimó como una regresión de niveles: el logaritmo del consumo sobre el del precio y el del ingreso. El [cap. 8](https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html) la volvió dinámica. Hay una pregunta que quedó pendiente: esas variables **crecen** con el tiempo y no vuelven a ninguna media, y con series así una regresión de niveles puede ser pura ilusión. Este capítulo da la respuesta y descubre que, en este caso, la relación es real, y de una forma especial. Se usan sin repetirlos los procesos integrados y la prueba de Dickey-Fuller de [Series de tiempo](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html), y el paseo al azar de [Procesos estocásticos](https://aaramirez.github.io/mate-procesos-estocasticos/02-paseo-al-azar.html).

> **Imagínalo así.** Un borracho camina sin rumbo por la plaza: dentro de una hora puede estar en cualquier parte, y no vuelve a «su sitio» porque no tiene sitio. Su perro lo sigue atado con una correa de tres metros y también deambula, sin rumbo propio. Quien mira la trayectoria de uno solo ve un paseo al azar. Pero la **distancia** entre los dos nunca pasa de tres metros y vuelve siempre a ser pequeña. Dos trayectorias sin media y una distancia con media: eso es la cointegración. Con un caminante cualquiera de la plaza, que no tiene nada que ver con ellos, la distancia se va sin freno. Y aunque dos trayectorias errantes sin relación parezcan acompañarse un rato, una regresión ingenua dirá que se parecen mucho: ese es el espejismo de la regresión espuria.

*Diagrama: **El procedimiento de Engle-Granger con la demanda de café.** Se comprueba que cada serie es I(1) (*integrated of order 1*, integrada de orden 1: no es estacionaria, pero su diferencia sí; una serie estacionaria es I(0)), se estima la relación de largo plazo por **mínimos cuadrados ordinarios** (MCO, *ordinary least squares*, OLS) con ficticias de trimestre, se guarda el residuo y se le aplica la prueba de Dickey-Fuller sin constante contra los valores críticos de MacKinnon, más exigentes que los usuales. Con −6,37 contra −3,81 se rechaza la no cointegración y se estima el mecanismo de corrección de errores; si no se rechazara, se modelarían las diferencias.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/10-cointegracion.html#10-diagrama-1))

## La regresión espuria de Granger y Newbold

Una **regresión espuria** (*spurious regression*) es una regresión entre series sin relación alguna que, sin embargo, parece significativa. Granger y Newbold la mostraron por simulación en 1974, y Phillips la explicó en 1986. El caso mínimo: dos paseos al azar generados por separado, $x_t=x_{t-1}+a_t$ y $y_t=y_{t-1}+b_t$, con $a_t$ y $b_t$ ruidos independientes. Con la semilla 2026 y 120 pasos, la regresión de $y$ sobre $x$ con constante da una pendiente, un $t$, un $R^2$ y un estadístico de Durbin-Watson (DW, *Durbin-Watson statistic*) que valen

$$
\hat y_t=\hat a+0{,}632\,x_t,\qquad t=12{,}2,\qquad R^2=0{,}559,\qquad DW=0{,}219.
$$

Una pendiente con un $t$ de 12 y un $R^2$ de 0,56, entre dos series que no se conocen. En diferencias (la variación de cada paseo) la pendiente es $0{,}066$ con $t=0{,}66$ y $R^2=0{,}004$: la ilusión desaparece.

*Diagrama: **Dos paseos independientes, una relación imaginaria.** A la izquierda, el par de la semilla 2026 (pendiente 0,632, $t=12{,}2$, $DW=0{,}219$). A la derecha, el histograma del estadístico $t$ de la pendiente en 1 000 pares independientes de 120 pasos: el 80,8 % cae fuera de $\pm1{,}96$ cuando debería ser el 5 %.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/10-cointegracion.html#10-diagrama-2))

No es mala suerte. En mil pares independientes de 120 pasos, la fracción con $|t|>1{,}96$ no es 5 %: es 80,8 %. Y no mejora con más datos, empeora.

| Datos $T$ | 25 | 50 | 120 | 250 | 500 |
|---|---|---|---|---|---|
| Pares con $t$ «significativo» (%) | 50,3 | 66,2 | 80,8 | 85,7 | 89,6 |

El $R^2$ medio de esos pares sale cerca de 0,24 sin importar $T$.

**Teorema 10.1** (regresión espuria (Phillips, 1986; enunciado)). Sean $x_t$ y $y_t$ dos paseos al azar independientes con innovaciones i.i.d. de varianza finita, y sea la regresión de $y_t$ sobre una constante y $x_t$ con $T$ datos. Entonces, cuando $T\to\infty$: (1) $\hat\beta$ **no** converge a cero, sino en distribución a una variable aleatoria no degenerada; (2) $t/\sqrt T$ converge en distribución a una variable aleatoria no degenerada, de modo que $|t|\to\infty$; (3) $R^2$ converge en distribución a una variable aleatoria no degenerada; (4) $DW\to0$ en probabilidad.

No se demuestra aquí: usa el teorema del funcional de convergencia hacia el movimiento browniano ([Procesos estocásticos](https://aaramirez.github.io/mate-procesos-estocasticos/11-movimiento-browniano.html)), que lleva las sumas de un paseo al azar a integrales brownianas. La idea sí cabe en dos líneas. Sin relación alguna, el error de la regresión, $u_t=y_t-\hat a-\hat\beta x_t$, **hereda la raíz unitaria** de $y_t$: es un paseo al azar, no un ruido. Entonces los supuestos del [cap. 2](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html) fallan de raíz (el error está autocorrelacionado al extremo, [cap. 6](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html)), el error estándar usual subestima por mucho y el $t$ crece como $\sqrt T$ en lugar de quedarse quieto. Con errores estándar de Newey-West (12 rezagos) el de la pendiente de la semilla 2026 sube de 0,052 a 0,117 y el $t$ baja a 5,4: mejor, pero todavía engaña.

*Diagrama: **El borracho y su perro.** Arriba, dos trayectorias de 120 pasos: la del borracho es un paseo al azar y la del perro (atado a él) también vaga sin rumbo. Abajo, la distancia entre las dos es un proceso estacionario, AR(1) con coeficiente 0,6, que vuelve siempre a cero. Cada trayectoria es I(1); la distancia es I(0).* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/10-cointegracion.html#10-diagrama-3))

> **Laboratorio interactivo: Genera dos paseos aleatorios independientes y mira cómo la regresión entre ellos da un R² alto y un t significativo**
>
> Dos paseos al azar de 20 a 500 pasos, independientes, y la regresión del segundo sobre el primero. Ves las series, la dispersión con la recta y, en mil pares, el histograma de $t$. Antes de revelar, apuesta en cuántos de cada 100 pares la pendiente sale «significativa» al 5 %. ¿Qué pasa con la fracción de rechazos cuando $T$ pasa de 20 a 500? ¿Y con la pendiente al diferenciar? Compara el $R^2$ con el Durbin-Watson de cada par: ¿se cumple la regla de Granger y Newbold ($R^2>DW$ avisa de espuria)?
>
> Cada paseo es X(t) = X(t−1) + Z(t), con Z ~ N(0, 1) y los dos generados por separado: no hay relación alguna. Se regresa el segundo sobre el primero con constante. El histograma repite el experimento con mil pares (semilla propia) y cuenta cuántos tienen |t| > 1,96. Si fueran estacionarios, serían el 5 %.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/10-cointegracion.html#10-lab-1

La regla práctica de Granger y Newbold dice que si el $R^2$ es mayor que el Durbin-Watson, hay que sospechar de espuria: aquí $0{,}559>0{,}219$. Hay tres salidas honestas. Diferenciar (pero se pierde la información del largo plazo). Incluir la dependiente rezagada ([cap. 8](https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html)). O comprobar si las series, aunque integradas, **comparten** su tendencia: ese es el caso de la sección siguiente.

## Cointegración para dos variables: una combinación lineal estacionaria

Las cuatro series de la tabla trimestral (consumo, precio, ingreso y costo del café verde, en logaritmos) son I(1): en niveles, las pruebas de Dickey-Fuller aumentadas (ADF, *augmented Dickey-Fuller*) no rechazan la raíz unitaria (lq $-1{,}80$, lp $-1{,}84$, ly $-2{,}17$ y lw $-1{,}60$, con constante y tendencia, todas con $p>0{,}5$, la estación descontada con la media de cada trimestre) y en diferencias sí la rechazan ($-10{,}09$, $-5{,}97$, $-6{,}28$ y $-7{,}11$). Con tantas series sin media, la pregunta es si alguna combinación suya sí la tiene.

**Definición 10.2** (cointegración). Dos series $x_t$ y $y_t$, ambas I(1), están **cointegradas** (*cointegrated*) si existe un número $\beta$ tal que $z_t=y_t-\beta x_t$ es estacionario (I(0)). El vector $(1,-\beta)$ es el **vector de cointegración** y $z_t$ la **desviación del equilibrio**.

Es la idea de la correa: cada serie lleva su propio paseo, pero el paseo es **común**, y una combinación lineal lo cancela. Una pregunta natural es si hay muchos $\beta$ que sirvan. Con dos variables, no.

**Proposición 10.3** (unicidad del vector de cointegración (dos variables)). Si $x_t\sim I(1)$ y $y_t-\beta x_t\sim I(0)$, entonces para cualquier $\beta'\ne\beta$ la combinación $y_t-\beta'x_t$ **no** es estacionaria. El vector de cointegración es único salvo un factor de escala.

**Demostración · [Proposición 10.3](https://aaramirez.github.io/mate-econometria/10-cointegracion.html#eco10-unico).** Suponga que $y_t-\beta x_t=z_t$ e $y_t-\beta'x_t=z_t'$ son las dos estacionarias. Restando, $(\beta'-\beta)\,x_t=z_t-z_t'$. El lado derecho es estacionario, pues es diferencia de dos estacionarias. El lado izquierdo es $(\beta'-\beta)\,x_t$, y $x_t$ es I(1), no estacionario: un múltiplo no nulo de una serie no estacionaria no es estacionario. Esto es una contradicción, a menos que $\beta'-\beta=0$. $\blacksquare$

∎

La unicidad es solo para dos variables. Con tres o más puede haber varias relaciones independientes (en el [cap. 11](https://aaramirez.github.io/mate-econometria/11-var-y-johansen.html), las tasas de interés del país tienen dos y la tabla del café, con la oferta, también). Mientras tanto, estimar $\beta$ por MCO tiene una propiedad que no tiene ningún otro estimador del curso.

**Teorema 10.4** (superconsistencia (enunciado)). Si $x_t\sim I(1)$ e $y_t-\beta x_t=z_t$ es estacionario, el estimador de MCO de $\beta$ en la regresión de $y_t$ sobre una constante y $x_t$ cumple $T(\hat\beta-\beta)=O_p(1)$: converge a $\beta$ a ritmo $T$, no al ritmo usual $\sqrt T$. Por eso se llama **superconsistente** (*superconsistent*). Su distribución límite no es normal.

La idea: $\hat\beta-\beta=\sum(x_t-\bar x)z_t\big/\sum(x_t-\bar x)^2$. En una serie integrada, $x_t$ es de tamaño $\sqrt T$, y el denominador suma $T$ cuadrados de ese tamaño, así que crece como $T^2$; el numerador suma $T$ productos de uno de tamaño $\sqrt T$ por uno de tamaño 1, y crece solo como $T$. El cociente, entonces, es de orden $1/T$. Con la simulación de la figura ($y=0{,}5\,x+u$, con $u$ un AR(1) de coeficiente 0,5), la desviación del estimador baja de 0,196 con $T=25$ a 0,016 con $T=400$.

*Diagrama: **Superconsistencia.** Desviación típica del estimador del coeficiente de cointegración (verdadero 0,5) en 1 000 simulaciones para $T$ de 25 a 400, en escala logarítmica. Cae a ritmo $1/T$ (verde), más rápido que el ritmo usual $1/\sqrt T$ (rojo).* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/10-cointegracion.html#10-diagrama-4))

La consecuencia práctica: la estimación del largo plazo no sufre las correcciones de los caps. 7 y 9. Aunque el precio y el error estén correlacionados por la simultaneidad ([cap. 9](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html)), el sesgo asintótico no afecta al coeficiente de largo plazo, que converge a ritmo $T$. En muestras finitas, sin embargo, el sesgo es real y se verá en el café: de ahí que el largo plazo de la sección siguiente, $-0{,}393$, quede más cerca de cero que el verdadero, $-0{,}45$. Como la distribución límite no es normal, **los errores estándar de MCO de esta regresión no sirven para contrastar** (la lección de la sección anterior).

> **Laboratorio interactivo: Dos series cointegradas: mueve la velocidad de ajuste y mira el residuo volver a cero**
>
> Un paseo al azar $x$ y una serie $y=0{,}8\,x+z$, donde la distancia $z$ se corrige a la velocidad $\lambda$ que elijas (0 es sin corrección: no hay cointegración). Ves las series, el residuo estimado y el estadístico de Dickey-Fuller del residuo contra los críticos de Engle-Granger y contra el de Dickey-Fuller usual. ¿Qué pasa con la distancia cuando $\lambda=0$? ¿Con $\lambda=0{,}05$ detecta la prueba la cointegración que sí existe? ¿Y con $\lambda=1$?
>
> El crítico de Dickey-Fuller que se dibuja es el usual, el de la tabla con constante (−2,89 con 120 datos). x(t) es un paseo al azar y la «distancia» sigue z(t) = (1 − λ) z(t−1) + e(t), con e ~ N(0, 1); y(t) = 0,8 x(t) + z(t). Con λ > 0 las dos series están cointegradas y la distancia vuelve a cero; con λ = 0 la distancia es otro paseo al azar y no lo están. El residuo se estima por MCO (y sobre x con constante) y la prueba ADF se aplica sin constante y sin rezagos, contra los críticos de MacKinnon de dos variables.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/10-cointegracion.html#10-lab-2

## El procedimiento de Engle-Granger

Engle y Granger (1987) propusieron un método de dos pasos, de los que el segundo es una prueba de raíz unitaria sobre un residuo.

1. **Estimar la relación de largo plazo por MCO**, en niveles: $y_t=a+\beta x_t+\text{(estación)}+z_t$. Si $x$ e $y$ cointegran, $\hat\beta$ es superconsistente.
2. **Probar si el residuo $\hat z_t$ es estacionario** con Dickey-Fuller aumentado, sin constante (el residuo tiene media cero por construcción). Si se rechaza la raíz unitaria, hay cointegración.
3. Si la hay, **estimar el mecanismo de corrección de errores** con el residuo rezagado ($\hat z_{t-1}$) (siguiente sección).

El paso 2 tiene una trampa conceptual. La estadística es la de Dickey-Fuller, pero **sus valores críticos no son los de Dickey-Fuller**: son más negativos. La razón es de fondo.

**Teorema 10.5** (los valores críticos de Engle-Granger (enunciado)). Sean $x_t$ y $y_t$ I(1) **sin** cointegración, y sea $\hat z_t$ el residuo de regresar una sobre la otra. La estadística $\tau$ de Dickey-Fuller de $\hat z_t$ no tiene la distribución de Dickey-Fuller: tiene una distribución propia, corrida hacia la izquierda, que depende del número $N$ de variables de la regresión y de si lleva constante o tendencia (MacKinnon, 1991, 2010 las tabuló por simulación de superficie de respuesta).

La idea: MCO elige $\hat\beta$ para que la suma de los residuos al cuadrado sea mínima, y con dos paseos al azar existe un $\beta$ que, por azar, hace al residuo «menos errante». La regresión lo encuentra y el residuo parece más estacionario de lo que es. Para compensar, la prueba pide un $\tau$ **más lejano de cero**.

*Diagrama: **Dos reglas distintas.** Histogramas del estadístico de Dickey-Fuller (sin rezagos) en 2 000 réplicas con 120 datos: de un paseo al azar solo (naranja) y del residuo de regresar un paseo sobre otro independiente (violeta), que está corrido a la izquierda. Críticos del 5 %: Dickey-Fuller $-2{,}89$; Engle-Granger con dos variables $-3{,}39$ y con tres $-3{,}81$. El $-6{,}37$ de la demanda de café queda muy a la izquierda de todos.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/10-cointegracion.html#10-diagrama-5))

Con 120 datos, los valores críticos de MacKinnon (1, 5 y 10 %) son $-3{,}99$, $-3{,}39$ y $-3{,}08$ para dos variables y $-4{,}42$, $-3{,}81$ y $-3{,}50$ para tres, contra $-3{,}49$, $-2{,}89$ y $-2{,}58$ de Dickey-Fuller con constante. Usar el de Dickey-Fuller rechazaría la no cointegración el 14,3 % de las veces cuando es verdadera, no el 5 %.

**La demanda de café.** Se regresa $lq$ sobre una constante, $lp$, $ly$ y tres ficticias de trimestre (T2, T3, T4):

$$
\widehat{lq}_t=-3{,}722-0{,}393\,lp_t+0{,}620\,ly_t-0{,}070\,T2_t-0{,}095\,T3_t-0{,}001\,T4_t,\qquad R^2=0{,}932.
$$

Las dos elasticidades son las del largo plazo: un 1 % más de precio baja el consumo cerca de 0,39 % y un 1 % más de ingreso lo sube cerca de 0,62 %. El Durbin-Watson de la regresión de niveles es 1,02, bajo pero mayor que el $R^2$ de 0,93 (la regla de Granger y Newbold no avisa), y el residuo tiene una autocorrelación de 0,49: es persistente, pero ¿estacionario? Al residuo $\hat z_t$ se le aplica Dickey-Fuller sin constante: con 0 rezagos da $-6{,}37$ (el criterio de información de Akaike, AIC, *Akaike information criterion*, también elige 0), y con 1, 2 y 4 rezagos $-5{,}55$, $-4{,}80$ y $-4{,}94$. Los valores críticos de MacKinnon con $N=3$ (consumo, precio e ingreso) y $n=120$ son $-4{,}42$, $-3{,}81$ y $-3{,}50$. El estadístico queda más a la izquierda que el del 1 %: **hay cointegración**. El consumo, el precio y el ingreso del café del país ficticio comparten su tendencia.

*Diagrama: **La relación de largo plazo de la demanda.** Arriba, el logaritmo del consumo trimestral (negro) y su valor ajustado por la relación de largo plazo (verde, discontinuo): suben y bajan juntos. Abajo, el residuo, que oscila alrededor de cero con desviación 0,020: es la distancia de la correa.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/10-cointegracion.html#10-diagrama-6))

> **Laboratorio interactivo: Engle-Granger paso a paso: regresión de largo plazo, residuo, prueba de raíz unitaria con valores críticos ajustados y veredicto**
>
> Con la tabla trimestral del curso avanzas en cuatro pasos: las pruebas de raíz unitaria de las series, la regresión de largo plazo, el residuo y la prueba con los valores críticos de MacKinnon. Cambia las variables, los rezagos y las ficticias de trimestre. Antes de pulsar el paso 4, anticipa el veredicto. ¿Qué pasa con las ficticias apagadas y los rezagos por AIC? ¿Y con una sola variable explicativa? ¿Dónde queda el estadístico respecto del crítico de Dickey-Fuller y del de Engle-Granger?
>
> El crítico de Dickey-Fuller que se dibuja es el usual, el de la tabla con constante (−2,89 con 120 datos). Los datos son los de la tabla trimestral del curso (120 trimestres, 1995–2024). Paso 1: ADF de cada serie en niveles. Paso 2: MCO de lq sobre las variables elegidas, con o sin ficticias de trimestre. Paso 3: el residuo. Paso 4: ADF del residuo, sin constante, con los valores críticos de MacKinnon para el número de variables de la regresión (más negativos que los de Dickey-Fuller). Prueba: sin las ficticias, con los rezagos por AIC, y con una sola de las variables explicativas.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/10-cointegracion.html#10-lab-3

**La trampa de las ficticias.** Hay una forma de equivocarse que Python vuelve fácil. La función `coint(lq, [lp, ly])` de `statsmodels` regresa **sin** ficticias estacionales y elige los rezagos por AIC. Con la tabla del café da $-1{,}88$ (p = 0,78): no detecta nada. La estación (se toma más café en los trimestres fríos, T1 y T4) queda en el residuo, que sin las ficticias tiene medias trimestrales de $+0{,}033$, $-0{,}022$, $-0{,}043$ y $+0{,}032$, y el AIC pide 12 rezagos para blanquearlo. Con ellos la prueba pierde la potencia que tenía: con 0 y con 1 rezagos el estadístico sin ficticias es $-8{,}10$ y $-10{,}49$, con 2 baja a $-3{,}09$, con 3 a $-1{,}49$, y de ahí no pasa de $-2{,}33$. La prueba es inestable porque el patrón de cuatro estaciones y la autorregresión del ADF se enredan. Además, las elasticidades salen sesgadas: $-0{,}165$ para el precio y $0{,}488$ para el ingreso, en lugar de $-0{,}393$ y $0{,}620$. La moraleja: **cuando hay estación, se incluyen las ficticias en la regresión de largo plazo** y se hace Engle-Granger a mano, como arriba.

*Diagrama: **Con y sin ficticias estacionales.** Residuos de la regresión de largo plazo de la demanda. Con ficticias el residuo oscila sin patrón y la prueba da $-6{,}37$. Sin ficticias conserva el patrón de las estaciones (puntos violeta, primer y cuarto trimestre, positivos; naranja, segundo y tercero, negativos), la elasticidad al precio sale $-0{,}165$ y `coint` da $-1{,}88$ (p = 0,78).* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/10-cointegracion.html#10-diagrama-7))

Con una sola variable explicativa y ficticias, el estadístico queda entre $-1{,}1$ y $-2{,}4$ según los rezagos, lejos del crítico de $-3{,}39$: falta una parte del largo plazo (el consumo depende de las dos) y el residuo conserva una tendencia. El laboratorio siguiente deja probar la prueba contra pares con y sin cointegración.

> **Laboratorio interactivo: Juego de predicción: mira pares de series, apuesta si están cointegradas y compruébalo con su residuo**
>
> Cada ronda trae un par de series de 120 datos de una de cuatro familias al azar (dos paseos independientes, dos paseos con la misma **deriva** (*drift*, el aumento medio por periodo que se suma al paseo), cointegradas con ajuste rápido y cointegradas con ajuste lento). Apuestas si están cointegradas y compruebas con el residuo y la prueba de Engle-Granger, que no siempre acierta. ¿Cuándo se equivoca la prueba, con ajuste lento o con paseos independientes? ¿Qué tan bien juzga el ojo?
>
> Cada par sale de una de cuatro familias, elegida al azar con la semilla: dos paseos al azar independientes; dos paseos independientes con la misma deriva (se parecen más); dos series cointegradas con ajuste rápido (λ = 0,5); y dos cointegradas con ajuste lento (λ = 0,15). Mira si las series «se acompañan» (la distancia no se va) y apuesta. Tras comprobar ves la familia verdadera, el residuo y la prueba de Engle-Granger, que no siempre acierta: con ajuste lento tiene poca potencia.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/10-cointegracion.html#10-lab-4

## El teorema de representación de Granger y el mecanismo de corrección de errores

La cointegración tiene una cara dinámica. Si $y$ y $x$ comparten su tendencia, alguna de las dos debe **corregir** cuando la distancia $z_{t-1}=y_{t-1}-\beta x_{t-1}$ se aleja de cero, porque si ninguna reaccionara la distancia sería un paseo al azar. Eso es el **mecanismo de corrección de errores** (MCE, *error correction mechanism*, ECM):

$$
\Delta y_t=\alpha_y\,z_{t-1}+\varepsilon_{y,t},\qquad\Delta x_t=\alpha_x\,z_{t-1}+\varepsilon_{x,t},\tag{10.1}
$$

con $\varepsilon_{y,t}$ y $\varepsilon_{x,t}$ procesos **estacionarios** de media cero, y $(\alpha_y,\alpha_x)\ne(0,0)$. En el caso más simple son **ruido blanco** (*white noise*: media cero, varianza constante y sin autocorrelación); en general tienen memoria corta, y esa memoria se recoge agregando las diferencias pasadas de las dos series (es el modelo de la sección siguiente). Los coeficientes $\alpha$ son las **velocidades de ajuste**: cuánto del desequilibrio de ayer corrige cada variable hoy.

**Teorema 10.6** (representación de Granger (dos variables)). Sean $x_t$ e $y_t$ dos series I(1). Entonces están cointegradas con vector $(1,-\beta)$ si y solo si tienen una representación de corrección de errores [(10.1)](https://aaramirez.github.io/mate-econometria/10-cointegracion.html#eco10-mce), con errores $\varepsilon_{y,t}$ y $\varepsilon_{x,t}$ estacionarios (y, si hace falta, con diferencias rezagadas), $(\alpha_y,\alpha_x)\ne(0,0)$ y $-2<\alpha_y-\beta\alpha_x<0$.

Dos aclaraciones. La forma de [(10.1)](https://aaramirez.github.io/mate-econometria/10-cointegracion.html#eco10-mce) sin diferencias rezagadas y con errores que son ruido blanco es un caso particular: la dirección «cointegración implica MCE» **no** es cierta en esa forma restringida, porque dos series cointegradas pueden tener una dinámica de corto plazo con memoria, que pide los rezagos o los errores estacionarios. Y las dos direcciones no son del mismo tamaño. La de cointegración a MCE se enuncia con la idea (en el sentido de que existe una representación así): si ni $\Delta y$ ni $\Delta x$ reaccionaran a $z_{t-1}$, las perturbaciones se acumularían sin freno y $z_t$ sería un paseo al azar, no estacionario, en contradicción con la cointegración. Alguien debe corregir. (La demostración completa es el teorema general de representación de Granger, que se verá en el [cap. 11](https://aaramirez.github.io/mate-econometria/11-var-y-johansen.html) con $\Pi=\alpha\beta^\top$.) La otra dirección sí se demuestra completa.

**Demostración · [Teorema 10.6](https://aaramirez.github.io/mate-econometria/10-cointegracion.html#eco10-granger).** **De MCE a cointegración.** Reste las dos ecuaciones de [(10.1)](https://aaramirez.github.io/mate-econometria/10-cointegracion.html#eco10-mce), la segunda multiplicada por $\beta$. Como $\Delta z_t=\Delta y_t-\beta\Delta x_t$,

$$
\Delta z_t=(\alpha_y-\beta\alpha_x)\,z_{t-1}+w_t,\qquad w_t=\varepsilon_{y,t}-\beta\varepsilon_{x,t},
$$

es decir, $z_t=\rho\,z_{t-1}+w_t$ con $\rho=1+(\alpha_y-\beta\alpha_x)$. El error $w_t$ es estacionario (combinación de dos estacionarios). Si $|\rho|<1$, esto es, si $-2<\alpha_y-\beta\alpha_x<0$, se despeja $z_t=\sum_{j\ge0}\rho^j\,w_{t-j}$, una suma con pesos que decrecen geométricamente de un proceso estacionario: $z_t$ es estacionario. Entonces $z_t$ es I(0). Como $x_t$ e $y_t$ son I(1) por hipótesis, $y_t-\beta x_t=z_t$ es I(0): están cointegradas. $\blacksquare$

∎

Dos observaciones sobre la demostración. La condición $-2<\alpha_y-\beta\alpha_x<0$ no es un detalle: si el ajuste neto es cero, $\rho=1$ y $z_t$ tiene raíz unitaria (es un paseo al azar si $w_t$ es ruido blanco: no hay corrección, ni cointegración ni MCE), y si es menor que $-2$, la corrección sobrepasa tanto que explota. Y basta con que **una** de las dos corrija: puede ser solo $y$ (con $\alpha_x=0$, que es el caso de $x$ **débilmente exógena** (*weakly exogenous*: no reacciona al desequilibrio, así que basta modelar $y$ dado $x$) y en el que el MCE de una sola ecuación es válido) o solo $x$, o las dos.

En una sola ecuación, el MCE se obtiene del ARDL(1,1) del [cap. 8](https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html). Sea $y_t=a+\phi\,y_{t-1}+\theta_0x_t+\theta_1x_{t-1}+e_t$. Restando $y_{t-1}$ en los dos lados y sumando y restando $\theta_0x_{t-1}$ se obtiene

$$
\Delta y_t=a+\theta_0\,\Delta x_t-(1-\phi)\Big(y_{t-1}-\beta\,x_{t-1}\Big)+e_t,\qquad\beta=\frac{\theta_0+\theta_1}{1-\phi}.\tag{10.2}
$$

Esta es la forma que se estima: la variación de $y$ depende de la variación de $x$ (el **corto plazo**, $\theta_0$) y de la distancia de ayer a la relación de largo plazo, con **velocidad de ajuste** $\lambda=1-\phi$. En el café con el ARDL del cap. 8: $\phi=0{,}6003$, $\theta_0=-0{,}0569$, $\theta_1=-0{,}1232$, así que $\beta=-0{,}1801/0{,}3997=-0{,}451$ y $\lambda=0{,}400$ (ejercicio 7).

**El MCE de la demanda de café.** Se regresa $\Delta lq_t$ sobre $\Delta lp_t$, $\Delta ly_t$, el residuo del paso 1 rezagado ($\hat z_{t-1}$) y las ficticias de trimestre. Con 119 trimestres, $R^2=0{,}90$ y $DW=1{,}996$:

$$
\widehat{\Delta lq}_t=0{,}003-0{,}045\,\Delta lp_t+0{,}275\,\Delta ly_t-\mathbf{0{,}396}\,\hat z_{t-1}+\text{(ficticias)}.
$$

(Errores estándar: $0{,}042$ para el precio, $0{,}127$ para el ingreso y $0{,}066$ para el ajuste, que es muy significativo.) La **velocidad de ajuste** es $\lambda=0{,}396$ por trimestre: cada trimestre se corrige el 39,6 % de la distancia al largo plazo, y queda $1-\lambda=0{,}604$. La **vida media** (*half-life*) del desequilibrio (cuánto tarda en reducirse a la mitad) es $\ln0{,}5/\ln0{,}604=1{,}37$ trimestres. La constante pequeña, el DW cercano a 2 y el $R^2$ alto muestran un modelo bien especificado. El coeficiente de impacto del precio, $-0{,}045$, es mucho menor que el largo plazo $-0{,}393$, y también que el verdadero ($-0{,}30$): es la simultaneidad del [cap. 9](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html), que sesga hacia cero la elasticidad de corto plazo, mientras que en el largo plazo el sesgo desaparece con $T$ por la superconsistencia.

*Diagrama: **El teorema de representación de Granger.** A la izquierda, la cointegración ($z=y-\beta x$ estacionaria); a la derecha, la corrección de errores ($\Delta y$ y $\Delta x$ reaccionan a $z_{t-1}$). La flecha de derecha a izquierda se demuestra completa; la otra se enuncia con la idea de por qué alguien tiene que corregir.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/10-cointegracion.html#10-diagrama-8))

*Diagrama: **El resorte.** El consumo (la masa) se aleja de su relación de largo plazo y el resorte lo tira de vuelta. Abajo, la fracción del desequilibrio que sigue sin corregir después de $k$ trimestres, $0{,}604^k$: 100, 60, 36, 22, 13 y 8 %. La mitad se corrige en 1,37 trimestres.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/10-cointegracion.html#10-diagrama-9))

## Relación de largo plazo y dinámica de corto plazo

El MCE separa en el mismo modelo dos escalas de tiempo, que el cap. 8 ya había nombrado: el **impacto** (lo que pasa en el trimestre en que algo cambia) y el **largo plazo** (adónde llega el sistema después). La demostración del multiplicador completa el cuadro.

**Proposición 10.7** (trayectoria del mecanismo de corrección de errores tras un cambio permanente). Sea $\Delta y_t=b_0\,\Delta x_t-\lambda\,(y_{t-1}-\beta x_{t-1})+e_t$ con $0<\lambda<1$, en equilibrio antes de $t=0$ ($y_{-1}=\beta x_{-1}=0$). Si $x$ sube una cantidad $d$ en $t=0$ y se queda allí ($\Delta x_0=d$, $\Delta x_t=0$ para $t\ge1$) y se desprecia el ruido, entonces

$$
y_t=\beta\,d+(b_0-\beta)\,(1-\lambda)^t\,d,\qquad t\ge0.\tag{10.3}
$$

El efecto de **impacto** es $y_0=b_0d$ y el de **largo plazo** es $\lim_t y_t=\beta d$, que no depende ni de $b_0$ ni de $\lambda$.

**Demostración · [Proposición 10.7](https://aaramirez.github.io/mate-econometria/10-cointegracion.html#eco10-largo).** Sea $w_t=y_t-\beta x_t$ la distancia. En $t=0$, $\Delta y_0=b_0d-\lambda w_{-1}=b_0d$, porque $w_{-1}=0$; entonces $y_0=b_0d$ y $w_0=y_0-\beta d=(b_0-\beta)d$. Para $t\ge1$, $\Delta x_t=0$ y $\Delta y_t=-\lambda w_{t-1}$, de modo que $w_t=w_{t-1}+\Delta y_t-\beta\Delta x_t=(1-\lambda)w_{t-1}$, y por inducción $w_t=(1-\lambda)^t(b_0-\beta)d$. Como $x_t=d$ para $t\ge0$, $y_t=\beta d+w_t$, que es [(10.3)](https://aaramirez.github.io/mate-econometria/10-cointegracion.html#eco10-trayectoria). Con $0<\lambda<1$, $(1-\lambda)^t\to0$ y $y_t\to\beta d$. $\blacksquare$

∎

Con elasticidades se aplica a $d=\ln1{,}10$, un aumento permanente del 10 % del precio. Con los valores estimados ($b_0=-0{,}045$, $\beta=-0{,}393$, $\lambda=0{,}396$), el consumo cae 0,4 % en el trimestre del aumento y se va acercando a $-3{,}7$ %: a un año ya recorrió el 87 % del camino. Con el modelo verdadero ($b_0=-0{,}30$, $\beta=-0{,}45$, $\lambda=0{,}40$), el impacto es $-2{,}8$ % y el largo plazo $-4{,}2$ %: el ajuste es la misma velocidad, pero el impacto es siete veces mayor. El ARDL del cap. 8 da $-0{,}5$ % y $-4{,}2$ %. Los dos números, el de impacto y el de largo plazo, son **distintos de un mismo modelo**.

*Diagrama: **Tras un aumento permanente del precio.** Trayectoria del consumo durante 16 trimestres con el MCE estimado, el ARDL del cap. 8 y el modelo verdadero. Los tres convergen a su elasticidad de largo plazo; la velocidad es la del coeficiente de ajuste.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/10-cointegracion.html#10-diagrama-10))

> **Laboratorio interactivo: Largo y corto plazo: mueve la elasticidad de impacto y la de largo plazo y mira la trayectoria de la demanda tras un cambio permanente del precio**
>
> Tres deslizadores (impacto, largo plazo y velocidad de ajuste) y tres botones con los valores del MCE estimado, del modelo verdadero y del ARDL del cap. 8. Ves la trayectoria del consumo tras un aumento permanente del 10 % del precio, el desequilibrio que queda y el efecto de impacto, a un año y de largo plazo. ¿Qué pasa con la trayectoria si impacto y largo plazo coinciden? ¿Y si el impacto supera al largo plazo? ¿En cuántos trimestres se corrige la mitad con $\lambda=0{,}396$?
>
> El mecanismo de corrección de errores: Δq(t) = b₀ Δp(t) − λ z(t−1), con z(t) = q(t) − β p(t) (la distancia a la relación de largo plazo). El precio sube de golpe en t = 0 un 10 % (Δp = ln 1,10) y se queda allí. Trayectoria exacta: q(t) = β d + (b₀ − β)(1 − λ)^t d, con d = ln 1,10. El largo plazo es β, no depende de b₀ ni de λ. Valores iniciales: los del cap. 10 (impacto −0,045; largo plazo −0,393; λ = 0,396). Los porcentajes son 100 (e^x − 1).
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/10-cointegracion.html#10-lab-5

En la práctica se estima por dos caminos. El de **dos pasos** de Engle-Granger (estática en niveles y, después, MCE con el residuo) es el que se hizo aquí. El de **un paso** estima [(10.2)](https://aaramirez.github.io/mate-econometria/10-cointegracion.html#eco10-ecm) directamente (por ejemplo con el ARDL del cap. 8), y tiene mejores propiedades cuando la regresora no es exógena en sentido débil. En este curso la demanda sale con $-0{,}393$ por el primero y $-0{,}451$ por el segundo, contra el $-0{,}45$ del modelo verdadero: en 120 datos el estimador estático tiene sesgo de muestra finita, y el dinámico lo corrige. Cuando hay más de dos series y más de una relación (la oferta del café es la segunda), el procedimiento de dos pasos ya no basta: es el tema del [cap. 11](https://aaramirez.github.io/mate-econometria/11-var-y-johansen.html).

### Práctica (en la terminal): Aplica la prueba de cointegración a dos tasas de interés relacionadas, y haz Engle-Granger a mano con la demanda de café

Vas a ver la regresión espuria en acción con dos paseos independientes, hacer el procedimiento de Engle-Granger a mano sobre la tabla trimestral (con las ficticias de trimestre), ver caer a `coint` en la trampa sin ellas, estimar el mecanismo de corrección de errores y aplicar `statsmodels.tsa.stattools.coint` a las tasas de interés del país ficticio. Trabaja en la carpeta `econometria` del [cap. 1](https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html), con el entorno activado; si llegas directo, créala como dice el cap. 1.

```
# Windows
cd $HOME\econometria
.venv\Scripts\activate
curl.exe -O https://aaramirez.github.io/mate-econometria/datos/eco.py

# macOS y Linux
cd ~/econometria
source .venv/bin/activate
curl -O https://aaramirez.github.io/mate-econometria/datos/eco.py
```

1. Guarda este programa como `cointegracion.py`.

```
"""Cap. 10: regresión espuria, Engle-Granger de la demanda de café (con y sin ficticias estacionales) y cointegración de tasas de interés.
Uso: python cointegracion.py   (en la carpeta econometria, con el entorno activado; escribe cointegracion.png)"""
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.tsa.adfvalues import mackinnoncrit, mackinnonp
from statsmodels.tsa.stattools import adfuller, coint

from eco import tasas, trimestral

warnings.filterwarnings("ignore")

# 1. Regresión espuria: dos paseos al azar independientes (semilla 2026)
rng = np.random.default_rng(2026)
x = np.cumsum(rng.normal(size=120))
y = np.cumsum(rng.normal(size=120))
m = sm.OLS(y, sm.add_constant(x)).fit()
print(f"Dos paseos independientes: pendiente {m.params[1]:.3f}, t = {m.tvalues[1]:.1f}, R² = {m.rsquared:.3f}, Durbin-Watson = {sm.stats.durbin_watson(m.resid):.3f}")
md = sm.OLS(np.diff(y), sm.add_constant(np.diff(x))).fit()
print(f"  en diferencias: pendiente {md.params[1]:.3f}, t = {md.tvalues[1]:.2f}, R² = {md.rsquared:.3f}")

# 2. Engle-Granger a mano: la demanda de café trimestral, con ficticias de trimestre
d = trimestral()
T = pd.get_dummies(d.trim, prefix="T", drop_first=True).astype(float)
X = sm.add_constant(pd.concat([d[["lp", "ly"]], T], axis=1))
largo = sm.OLS(d.lq, X).fit()
print("\nLargo plazo con ficticias:", largo.params[["lp", "ly"]].round(3).to_dict())
e = largo.resid
adf = adfuller(e, regression="n", maxlag=0, autolag=None)
crit = mackinnoncrit(N=3, regression="c", nobs=len(e))      # tres variables: lq, lp, ly
print(f"  ADF del residuo (sin constante, 0 rezagos): {adf[0]:.3f}")
print(f"  críticos de MacKinnon, 3 variables, 1/5/10 %: {np.round(crit, 3).tolist()}")
print(f"  valor p: {mackinnonp(adf[0], regression='c', N=3):.2g}")

# 3. La trampa: coint() sin ficticias
sin = coint(d.lq, d[["lp", "ly"]])
print(f"\ncoint() sin ficticias: estadístico {sin[0]:.3f}, p = {sin[1]:.3f}  (no detecta nada)")
b0 = sm.OLS(d.lq, sm.add_constant(d[["lp", "ly"]])).fit()
print("  elasticidades sin ficticias:", b0.params[["lp", "ly"]].round(3).to_dict(), "(con ficticias: -0,393 y 0,620)")
print("  media del residuo por trimestre:", b0.resid.groupby(d.trim.values).mean().round(3).to_dict())

# 4. Mecanismo de corrección de errores de un paso
dd = pd.DataFrame({"dlq": d.lq.diff(), "dlp": d.lp.diff(), "dly": d.ly.diff(), "ec1": e.shift(1)})
dd = pd.concat([dd, T], axis=1).dropna()
mce = sm.OLS(dd.dlq, sm.add_constant(dd[["dlp", "dly", "ec1", "T_2", "T_3", "T_4"]])).fit()
lam = -mce.params["ec1"]
print(f"\nMCE: corto plazo precio {mce.params['dlp']:.3f}, ingreso {mce.params['dly']:.3f}; velocidad de ajuste {lam:.3f} (e.e. {mce.bse['ec1']:.3f}); vida media {np.log(0.5) / np.log(1 - lam):.2f} trimestres")

# 5. Tasas de interés: ¿cointegran la de 1 año y la de 3 meses?
t = tasas()
for a, b in (("tasa_1a", "tasa_3m"), ("tasa_10a", "tasa_3m")):
    r = coint(t[a], t[b])
    print(f"\ncoint({a}, {b}): estadístico {r[0]:.3f}, p = {r[1]:.4f}, críticos 1/5/10 %: {np.round(r[2], 2).tolist()}")
for c in t:
    print(f"  ADF de {c}: niveles p = {adfuller(t[c], regression='c', autolag='AIC')[1]:.3f}; diferencias p = {adfuller(t[c].diff().dropna(), regression='c', autolag='AIC')[1]:.2g}")
res = sm.OLS(t.tasa_1a, sm.add_constant(t.tasa_3m)).fit()
print(f"  relación: tasa_1a = {res.params['const']:.3f} + {res.params['tasa_3m']:.3f} tasa_3m, R² = {res.rsquared:.3f}, Durbin-Watson = {sm.stats.durbin_watson(res.resid):.3f}")

fig, ejes = plt.subplots(1, 3, figsize=(13, 3.8))
ejes[0].scatter(x, y, s=8)
ejes[0].set_title(f"dos paseos independientes, t = {m.tvalues[1]:.1f}")
ejes[1].plot(e.values, label="con ficticias")
ejes[1].plot(b0.resid.values, label="sin ficticias", alpha=0.6)
ejes[1].axhline(0, c="k", lw=0.6)
ejes[1].legend()
ejes[1].set_title("residuo de la demanda de café")
ejes[2].plot(res.resid.values)
ejes[2].axhline(0, c="k", lw=0.6)
ejes[2].set_title("residuo de la tasa a 1 año sobre la de 3 meses")
ejes[2].set_xlabel("mes (0 = enero de 2000)")
plt.tight_layout()
plt.savefig("cointegracion.png", dpi=120)
plt.show()
```

2. Córrelo:

```
# Windows
python cointegracion.py

# macOS y Linux
python3 cointegracion.py
```

3. En R, `tseries::po.test` y `urca::ur.df` sobre el residuo hacen el equivalente; la trampa de las ficticias es la misma.

**Qué observar:** que los dos paseos independientes dan $t=12{,}2$, $R^2=0{,}559$ y $DW=0{,}219$, y que en diferencias la pendiente vale $0{,}066$ ($t=0{,}66$); que la demanda de café, con ficticias, tiene un ADF de $-6{,}37$ contra un crítico del 5 % de $-3{,}81$ (hay cointegración, $p=10^{-6}$), y que sin ficticias `coint` da $-1{,}88$ ($p=0{,}784$) y las elasticidades salen $-0{,}165$ y $0{,}488$; que el residuo sin ficticias conserva medias por trimestre de $+0{,}033$, $-0{,}022$, $-0{,}043$ y $+0{,}032$; que el MCE da una velocidad de $0{,}396$ y una vida media de $1{,}37$ trimestres; y que para las tasas `coint(tasa_1a, tasa_3m)` da $-4{,}70$ ($p=0{,}0006$) contra un crítico del 5 % de $-3{,}36$, con la tasa a un año aproximadamente $0{,}25+1{,}05\times$ tasa a tres meses y un Durbin-Watson de $0{,}37$ (el residuo es persistente pero estacionario). Las tres tasas son I(1) (en niveles $p>0{,}85$) y `coint(tasa_10a, tasa_3m)` da $-4{,}37$ ($p=0{,}002$).

> **En la práctica.** **Dónde vive la cointegración.** Los bancos centrales miran la relación entre las tasas de interés de distintos plazos (la hipótesis de las expectativas dice que su diferencial es estacionario: con las tasas del país ficticio, la de un año menos la de tres meses tiene media 0,59 y desviación 0,21, con ADF de $-4{,}41$). En finanzas, el *trading* de pares busca dos activos cointegrados y apuesta a que la distancia vuelva a cero ([Finanzas cuantitativas](https://aaramirez.github.io/finanzas-cuantitativas/temario.html)). En las empresas de telecomunicaciones y de energía, la demanda de largo plazo y su velocidad de ajuste sirven para fijar precios y proyectar ingresos. En Python, `statsmodels.tsa.stattools.coint` y `statsmodels.tsa.adfvalues`; en R, `urca::ur.df` y `tseries::po.test`; en Stata, `egranger` y `vec`.

## Ejercicios

**Ejercicio 10.1** ★☆☆. Una regresión de dos series de precios da $R^2=0{,}91$ y $DW=0{,}30$. ¿Qué sospecha la regla de Granger y Newbold? ¿Qué harías antes de creer el resultado?

**Pista.** Compara $R^2$ con $DW$ y recuerda que el error espurio hereda la raíz unitaria.

**Solución.** $R^2>DW$ ($0{,}91>0{,}30$): sospecha de regresión espuria. Antes de creerla, se prueba si las dos series son I(1) (Dickey-Fuller) y se aplica Engle-Granger al residuo con los valores críticos de MacKinnon; si no cointegran, se estima en diferencias. El residuo con $DW$ tan bajo está casi seguro autocorrelacionado y los errores estándar usuales no valen.

**Ejercicio 10.2** ★☆☆. La velocidad de ajuste del MCE de la demanda de café es $\lambda=0{,}396$. ¿Qué fracción del desequilibrio queda después de 4 trimestres? ¿Y cuál es la vida media?

**Pista.** Queda $(1-\lambda)^k$ después de $k$ trimestres; la vida media resuelve $(1-\lambda)^h=0{,}5$.

**Solución.** Después de 4 trimestres queda $0{,}604^4=0{,}133$, el 13 %. La vida media es $h=\ln0{,}5/\ln0{,}604=1{,}37$ trimestres.

**Ejercicio 10.3** ★☆☆. Al residuo de una regresión de dos variables I(1), con 120 datos, se le aplica Dickey-Fuller sin constante y da $-3{,}20$. ¿Se rechaza la no cointegración al 5 %? ¿Y con el valor crítico de Dickey-Fuller usual?

**Pista.** El crítico de Engle-Granger con $N=2$ y $n=120$ es $-3{,}39$ (5 %); el de Dickey-Fuller con constante, $-2{,}89$.

**Solución.** Con el crítico de Engle-Granger, $-3{,}20>-3{,}39$: **no** se rechaza (no se concluye cointegración). Con el de Dickey-Fuller, $-3{,}20<-2{,}89$ parecería rechazarse, y esa sería la conclusión equivocada: el residuo sale de una regresión que ya lo hizo parecer más estacionario.

**Ejercicio 10.4** ★★☆. En un MCE, $\beta=2$, $\alpha_y=-0{,}3$ y $\alpha_x=0{,}1$. ¿Cuál es el coeficiente autorregresivo de la distancia $z_t=y_t-2x_t$? ¿Hay cointegración? ¿Cuál es la vida media?

**Pista.** Usa $\rho=1+(\alpha_y-\beta\alpha_x)$ de la demostración del teorema.

**Solución.** $\alpha_y-\beta\alpha_x=-0{,}3-0{,}2=-0{,}5$, que está entre $-2$ y $0$; luego $\rho=0{,}5$ y $z_t$ es estacionario: hay cointegración. La vida media es $\ln0{,}5/\ln0{,}5=1$ periodo.

**Ejercicio 10.5** ★★☆. Con la tabla `trimestral`, corre `coint(d.lq, d[['lp','ly']], maxlag=0, autolag=None)` sin ficticias y compara con el `-1,88` de la versión por defecto. ¿Qué te dice sobre la trampa?

**Pista.** Con 0 rezagos el estadístico es el del residuo de la regresión simple; con 12 (AIC), el de la tabla del capítulo.

**Solución.** Con 0 rezagos da $-8{,}10$ (rechaza) y con 12 da $-1{,}88$. El estadístico depende mucho de los rezagos porque el residuo sin ficticias tiene un patrón de cuatro estaciones: con 1 rezago es $-10{,}49$, con 2 es $-3{,}09$ y de 3 en adelante queda entre $-1{,}40$ y $-2{,}33$. La prueba por defecto, con AIC, termina en 12 rezagos. La solución no es elegir el rezago que dé el resultado, sino quitar la estación con ficticias antes (con ellas, $-6{,}37$ con 0 y $-5{,}55$ con 1).

**Ejercicio 10.6** ★★☆. Con `tasas()`, la regresión de la tasa a un año sobre la de tres meses da $0{,}246+1{,}048\,x$ y `coint` da $-4{,}70$. Interpreta el coeficiente $1{,}048$ y el diferencial $1a-3m$ (media 0,59, ADF $-4{,}41$).

**Pista.** Un coeficiente cercano a 1 indica que las dos tasas se mueven casi uno a uno.

**Solución.** El vector de cointegración es casi $(1,-1)$: el diferencial (tasa a un año menos tasa a tres meses) es estacionario, con media 0,59 puntos (la prima por plazo) y ADF de $-4{,}41$, menor que el crítico del 5 % de Dickey-Fuller con constante, $-2{,}87$ (aquí el vector $(1,-1)$ está dado, no estimado, y valen los de Dickey-Fuller). Es la hipótesis de las expectativas: las tasas largas siguen a las cortas y su diferencia no deriva.

**Ejercicio 10.7** ★★★. **El multiplicador de largo plazo.** Del ARDL(1,1,1) del cap. 8 de la demanda de café, $\phi=0{,}6003$, $\theta_0=-0{,}0569$ y $\theta_1=-0{,}1232$ (el precio), deduce la forma de MCE [(10.2)](https://aaramirez.github.io/mate-econometria/10-cointegracion.html#eco10-ecm) y calcula $\beta$ y $\lambda$. ¿Qué dice el signo del coeficiente de $y_{t-1}$ en la regresión de $\Delta y_t$?

**Pista.** Resta $y_{t-1}$ a ambos lados y suma y resta $\theta_0x_{t-1}$.

**Solución.** $y_t-y_{t-1}=a+(\phi-1)y_{t-1}+\theta_0x_t+\theta_1x_{t-1}+e_t=a+\theta_0\Delta x_t+(\theta_0+\theta_1)x_{t-1}-(1-\phi)y_{t-1}+e_t$. Sacando $-(1-\phi)$ de factor: $-(1-\phi)\big(y_{t-1}-\tfrac{\theta_0+\theta_1}{1-\phi}x_{t-1}\big)$. Con las cifras, $\beta=-0{,}1801/0{,}3997=-0{,}451$ y $\lambda=1-\phi=0{,}3997$. El coeficiente de $y_{t-1}$ es $-\lambda<0$: es la fuerza que tira de vuelta, y debe ser negativo (entre $-1$ y $0$) para que haya corrección.

**Ejercicio 10.8** ★★★. **Simulación de la regresión espuria.** Con `np.random.default_rng(2026)`, genera primero un par de paseos de 120 pasos (el de la figura 2) y después 1 000 pares más, cada uno con dos `cumsum(rng.normal(size=120))` (primero $x$, después $y$), y regresa $y$ sobre $x$ con constante. ¿Qué fracción tiene $|t|>1{,}96$? Repite con $T=25$ y $T=500$.

**Pista.** Calcula la pendiente y su $t$ con `statsmodels` o a mano ($b=\sum\tilde x\tilde y/\sum\tilde x^2$).

**Solución.** Con 120 pasos sale cerca del 81 % (80,8 % con esta secuencia). Con $T=25$ es cerca del 50 % y con $T=500$ cerca del 90 %: la fracción **crece** con $T$ porque el estadístico $t$ diverge. El $R^2$ medio de esos pares es cerca de 0,24, y el $DW$ medio es muy bajo, de modo que la regla de Granger y Newbold avisa en casi todos.

## Con la IA

### Prompt para la IA: Revisa mi análisis de cointegración

```
Te paso dos o más series de tiempo y lo que hice: las pruebas de raíz unitaria de cada serie, la regresión de largo plazo (con qué variables y si lleva ficticias estacionales) y la prueba del residuo. Dime: si el orden de integración está bien justificado; si los valores críticos que usé son los de MacKinnon con el número correcto de variables (no los de Dickey-Fuller); si la estacionalidad puede estar distorsionando la prueba como pasa con `coint` sin ficticias; si interpretaría el coeficiente de ajuste del MCE (signo, magnitud, vida media) como lo hice; y si el procedimiento de dos pasos es suficiente o necesito Johansen (más de dos series). Después propón dos diagnósticos del MCE (autocorrelación y estabilidad).
```

## La idea clave

Una regresión entre series con tendencia estocástica puede mostrar un $R^2$ y un $t$ enormes sin que haya relación alguna: en dos paseos al azar independientes de 120 pasos, el 81 % de los pares «es significativo», y el $t$ crece con $T$. La salida honesta es comprobar si las series, aunque integradas, **cointegran**: existe una combinación lineal $y-\beta x$ estacionaria, única con dos variables. El método de Engle-Granger la estima por MCO (superconsistente), prueba la raíz unitaria del residuo con valores críticos más exigentes que los de Dickey-Fuller y, si hay cointegración, estima el mecanismo de corrección de errores, cuyo coeficiente de ajuste da la velocidad con que la distancia vuelve a cero. En el café, el largo plazo es $-0{,}393$ al precio y $0{,}620$ al ingreso (ADF $-6{,}37$) y la velocidad es $0{,}396$ por trimestre.

*Series no estacionarias pueden tener una relación estable: lo estacionario es la distancia entre ellas.*

## Pruébate

### Pruébate

- **¿Qué señales delatan una regresión espuria?**
  Respuesta: Un $R^2$ alto con un Durbin-Watson muy bajo ($R^2>DW$), un $t$ enorme entre series I(1) sin relación, y residuos que son casi un paseo al azar; en diferencias la relación desaparece.
- **¿Qué es la cointegración de dos series I(1)?**
  Respuesta: Que existe una combinación lineal $y-\beta x$ estacionaria: cada una tiene su paseo, pero el paseo es común y se cancela.
- **¿Por qué es único el vector de cointegración con dos variables?**
  Respuesta: Si hubiera dos, su diferencia sería un múltiplo no nulo de $x$, que es I(1), igualada a una estacionaria: contradicción.
- **¿Por qué se llama superconsistente a MCO en la regresión de cointegración?**
  Respuesta: Porque $\hat\beta$ converge a ritmo $T$ y no $\sqrt T$, al ser el denominador de orden $T^2$ y el numerador de orden $T$.
- **¿Por qué los críticos de Engle-Granger son más negativos que los de Dickey-Fuller?**
  Respuesta: Porque la regresión previa escoge los coeficientes que hacen al residuo lo más estacionario posible, y el estadístico queda sesgado a la izquierda bajo la nula.
- **¿Qué pasa si se corre `coint` sin ficticias teniendo estacionalidad?**
  Respuesta: La estación queda en el residuo, el AIC elige muchos rezagos y la prueba pierde potencia (−1,88 en lugar de −6,37 con ficticias en el café).
- **¿Qué mide el coeficiente de $\hat z_{t-1}$ en el MCE?**
  Respuesta: La velocidad de ajuste $\lambda$: la fracción del desequilibrio que se corrige cada periodo; la vida media es $\ln0{,}5/\ln(1-\lambda)$.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es la prueba de cointegración de Phillips-Ouliaris y en qué difiere de la de Engle-Granger?
   Pista: busca «Phillips Ouliaris cointegration test residual-based».
2. ¿Qué es la prueba ARDL de límites (*bounds test*) de Pesaran, Shin y Smith y cuándo evita saber si las series son I(0) o I(1)?
   Pista: busca «Pesaran Shin Smith bounds test cointegration».
3. ¿Por qué la cointegración con una ruptura estructural se estima distinto (prueba de Gregory-Hansen)?
   Pista: busca «Gregory Hansen cointegration structural break».
4. ¿Cómo se estima el vector de cointegración con MCO completamente modificados o con mínimos cuadrados dinámicos para tener inferencia válida?
   Pista: busca «fully modified OLS Phillips Hansen dynamic OLS Stock Watson cointegration».
5. ¿Qué es la hipótesis de las expectativas de la estructura temporal de las tasas y qué predice sobre la cointegración?
   Pista: busca «expectations hypothesis term structure cointegration spread».
6. ¿Qué es una relación de equilibrio «espuria» cuando las series son estacionarias alrededor de una tendencia y cómo se distingue de la regresión espuria de raíz unitaria?
   Pista: busca «trend stationary spurious regression deterministic trend».

## Para saber más

### Para saber más

- [statsmodels: coint](https://www.statsmodels.org/stable/generated/statsmodels.tsa.stattools.coint.html) · la prueba de cointegración de Engle-Granger, con valores críticos de MacKinnon, en inglés
- [statsmodels: adfuller](https://www.statsmodels.org/stable/generated/statsmodels.tsa.stattools.adfuller.html) · la prueba de Dickey-Fuller aumentada con su selección de rezagos, en inglés
- [Cointegration](https://en.wikipedia.org/wiki/Cointegration) · definición, pruebas y aplicaciones, en inglés
- [Spurious relationship](https://en.wikipedia.org/wiki/Spurious_relationship) · correlación sin causalidad y la regresión espuria, en inglés
- [Error correction model](https://en.wikipedia.org/wiki/Error_correction_model) · el mecanismo de corrección de errores y su representación, en inglés
- [Series de tiempo: la prueba de Dickey-Fuller](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html) · la prueba de raíz unitaria que este capítulo usa sin repetir

---

# Vectores autorregresivos, VECM y el método de Johansen

*El cap. 10 encontró una relación de equilibrio con Engle-Granger, pero el mercado del café tiene dos: la demanda y la oferta. Este capítulo trata las cuatro series (consumo, precio, ingreso y costo) a la vez. Un VAR(1) en diferencias, estimado ecuación por ecuación con 118 trimestres, dice que el costo precede al precio (F = 17,93, p = 3·10⁻⁵) y que un alza de 1 desviación típica del costo sube el precio 1,53 % al instante y 2,37 % acumulado, un traspaso de 0,70. Al pasar del VAR al VECM, el rango de la matriz Π cuenta las relaciones de equilibrio y el método de **Johansen** lo estima: la traza da 82,52; 33,98 y 3,74 contra los críticos 47,85; 29,80 y 15,49, así que **el rango es 2**. Con las tres tasas de interés del país también sale rango 2 (traza 48,87 y 22,86 contra 29,80 y 15,49), y los dos vectores son los diferenciales de plazos.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-econometria/11-var-y-johansen.html.

El material de Matemática está en proceso de curado: puede tener errores.

El [cap. 10](https://aaramirez.github.io/mate-econometria/10-cointegracion.html) mostró que el consumo, el precio y el ingreso del café comparten una relación de equilibrio, y que el consumo se ajusta a ella con velocidad $-0{,}396$. Pero el procedimiento de Engle-Granger tiene un límite: busca **una** relación, y el mercado tiene **dos** (la demanda y la oferta, del [cap. 9](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html)). Este capítulo generaliza a $n$ variables con el **vector autorregresivo** (*vector autoregression*, VAR) y con su versión con corrección de errores, el VECM (*vector error correction model*). En todo el capítulo, $n$ es el número de variables y $T$ el de observaciones. Se usan la estacionariedad y las raíces unitarias de [Series de tiempo](https://aaramirez.github.io/mate-series-de-tiempo/09-identificacion.html), la dinámica del [cap. 8](https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html) y la correlación canónica de [Análisis multivariante](https://aaramirez.github.io/mate-multivariante/11-correlacion-canonica-y-escalamiento.html).

> **Imagínalo así.** Cuatro músicos tocan juntos sin partitura: cada uno escucha lo que los demás tocaron en el compás anterior y ajusta su nota. Un **VAR** es el modelo de esa orquesta, en el que cada variable depende del pasado de todas. Y si dos de ellos están atados por una cuerda (el bajo y la batería llevan el mismo pulso), por mucho que cada uno derive, la distancia entre ellos vuelve: esa cuerda es una relación de cointegración, y el **rango** cuenta cuántas cuerdas hay.

## El modelo VAR: estimación ecuación por ecuación

Un VAR de orden $p$ para un vector $X_t$ de $n$ variables es

$$
X_t=c+A_1X_{t-1}+\cdots+A_pX_{t-p}+\varepsilon_t,\tag{11.1}
$$

con $A_i$ matrices de $n\times n$ y $\varepsilon_t$ un **ruido blanco** (*white noise*, RB) vectorial: de media cero, sin correlación en el tiempo, pero con covarianza $\Sigma$ entre sus componentes en el mismo $t$. Cada variable depende de sus propios rezagos y de los de todas las demás, y no se impone ninguna teoría: se deja que los datos hablen (la idea de Christopher Sims, 1980, contra los modelos de ecuaciones simultáneas del [cap. 9](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html) con sus exclusiones «increíbles»).

*Diagrama: **Qué modelo estimar.** Del VAR en niveles al VECM, según dos preguntas: ¿hay raíces unitarias? y ¿cointegran? El rango $r$ de $\Pi$ decide entre VAR en diferencias ($r=0$), VECM ($0<r<n$) y VAR en niveles ($r=n$). Con el café: las cuatro series son I(1) (*integrated of order 1*, integradas de orden 1: no estacionarias, pero con la diferencia estacionaria) y Johansen da $r=2$.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/11-var-y-johansen.html#11-diagrama-1))

Los parámetros crecen rápido: $n(np+1)$ coeficientes más $n(n+1)/2$ covarianzas (con $n=4$ y $p=2$, $36+10=46$): el VAR pide muchos datos y pocas variables. Lo bueno es la estimación por **mínimos cuadrados ordinarios** (*ordinary least squares*, MCO).

**Proposición 11.1** (MCO ecuación por ecuación es eficiente). En el VAR [(11.1)](https://aaramirez.github.io/mate-econometria/11-var-y-johansen.html#eq:eco11-var) todas las ecuaciones tienen los mismos regresores. Entonces el estimador de mínimos cuadrados generalizados del sistema completo (que usaría $\Sigma$) coincide con aplicar MCO a cada ecuación por separado.

**Demostración · [Proposición 11.1](https://aaramirez.github.io/mate-econometria/11-var-y-johansen.html#eco11-mco-var).** Apila las $T$ observaciones de cada ecuación: $Y$ es la matriz $T\times n$ de datos, $Z$ la de regresores comunes ($T\times k$) y $B$ los coeficientes ($k\times n$), con $Y=ZB+E$. En forma vectorizada, $\operatorname{vec}Y=(I_n\otimes Z)\operatorname{vec}B+\operatorname{vec}E$ y $\operatorname{Var}(\operatorname{vec}E)=\Sigma\otimes I_T$. El estimador de MCG (el de Aitken del [cap. 4](https://aaramirez.github.io/mate-econometria/04-minimos-cuadrados-generalizados.html)) es

$$
\tilde\beta=\bigl[(I\otimes Z)^\top(\Sigma\otimes I)^{-1}(I\otimes Z)\bigr]^{-1}(I\otimes Z)^\top(\Sigma\otimes I)^{-1}\operatorname{vec}Y .
$$

Como $(\Sigma\otimes I)^{-1}=\Sigma^{-1}\otimes I$ y $(A\otimes B)(C\otimes D)=AC\otimes BD$, el corchete vale $\Sigma^{-1}\otimes Z^\top Z$ y el segundo factor, $\Sigma^{-1}\otimes Z^\top$. Entonces

$$
\tilde\beta=\bigl(\Sigma\otimes(Z^\top Z)^{-1}\bigr)\bigl(\Sigma^{-1}\otimes Z^\top\bigr)\operatorname{vec}Y=\bigl(I_n\otimes(Z^\top Z)^{-1}Z^\top\bigr)\operatorname{vec}Y,
$$

que es el MCO de cada columna de $Y$ sobre $Z$: $\Sigma$ se cancela. $\blacksquare$

∎

Es el caso especial de las ecuaciones aparentemente no relacionadas (*seemingly unrelated regressions*): la correlación entre los errores no ayuda cuando los regresores son los mismos. Un VAR se estima con una regresión por variable, y $\hat\Sigma=\hat E^\top\hat E/(T-k)$ con los residuos.

**Con el café.** Se toman los cambios de los logaritmos del costo, el ingreso, el precio y el consumo ($\Delta w,\Delta y,\Delta p,\Delta q$) con constante y ficticias de trimestre, $T=118$ observaciones utilizables. El **criterio de información de Akaike** (*Akaike information criterion*, AIC) elige un rezago. Con una misma muestra para todos los órdenes (114 trimestres, la que deja el máximo de 4 rezagos; es lo que calcula `select_order(4)` en la práctica) vale $-31{,}18$ con $p=0$, $-31{,}44$ con 1, $-31{,}42$ con 2, $-31{,}26$ con 3 y $-31{,}15$ con 4. El de Schwarz (*Bayesian information criterion*, BIC), que penaliza más los parámetros, elegiría 0 rezagos ($-30{,}80$ contra $-30{,}68$ con 1); se conserva $p=1$ porque sin rezagos no hay VAR que analizar. Los coeficientes mayores de $\hat A_1$ están en la ecuación del precio: $0{,}408$ sobre el costo del trimestre anterior (error estándar $0{,}096$), $0{,}516$ sobre el consumo anterior y $-0{,}406$ sobre el propio precio; el costo depende de su pasado ($0{,}391$) y del ingreso ($0{,}461$). Los valores propios de $\hat A_1$ tienen módulo $0{,}39$; $0{,}37$; $0{,}37$ y $0{,}04$: el sistema es estable.

*Diagrama: **El VAR(1) del café, en dos mapas.** A la izquierda, $\hat A_1$ (una fila por ecuación, una columna por variable rezagada); a la derecha, la correlación de los errores de las cuatro ecuaciones: $0{,}51$ entre costo y precio y $-0{,}28$ entre costo y consumo. Esa correlación es la que obliga a ordenar las variables más adelante.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/11-var-y-johansen.html#11-diagrama-2))

La correlación entre los errores dice que, el mismo trimestre, un golpe al costo y uno al precio llegan juntos: es la razón de la factorización de Cholesky de más abajo. Para entender la estructura hacen falta tres herramientas: Granger, impulso-respuesta y descomposición de la varianza.

## Causalidad en el sentido de Granger

Granger (1969) dio una definición operativa de precedencia, sin hablar de causas filosóficas.

**Definición 11.2** (causalidad en el sentido de Granger). La variable $x$ **no causa en el sentido de Granger** (*Granger-cause*) a $y$ si, dado el pasado de $y$ (y de las demás variables del sistema), el pasado de $x$ no mejora la predicción lineal de $y_t$, medida con el error cuadrático medio. Si lo mejora, se dice que $x$ precede a $y$.

En un VAR esto se traduce en restricciones sobre los coeficientes. En la ecuación de $y$, $x$ no causa a $y$ si y solo si los $p$ coeficientes de los rezagos de $x$ en esa ecuación valen cero. Se contrasta con una $F$ de $p$ restricciones (cap. [3](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html)): se estima la ecuación con y sin los rezagos de $x$ y se compara la suma de cuadrados de los residuos (*sum of squared residuals*, SCR). `statsmodels` (`test_causality`) calcula el valor $p$ con los grados de libertad del sistema entero, $F(1;\,440)$ ($4\cdot110$), y los $p$ de la tabla son esos; la $F$ es la misma. Con los de una sola ecuación, $F(1;\,110)$, el primero daría $4{,}8\cdot10^{-5}$ en lugar de $2{,}8\cdot10^{-5}$ (la conclusión no cambia).

**Con el café** hay doce preguntas (cuatro variables, de a pares). Solo dos rechazan al 5 %:

| causa → efecto | F | p |
|---|---|---|
| costo → precio | 17,93 | 3·10⁻⁵ |
| consumo → precio | 7,48 | 0,006 |
| ingreso → consumo | 0,39 | 0,53 |
| precio → costo | 0,10 | 0,76 |

El costo precede al precio, y no al revés (el precio no precede al costo: un mercado chico no mueve el café verde internacional). A mano, con las sumas de cuadrados de la ecuación del precio sin el costo rezagado ($0{,}1139$) y con él ($0{,}0980$), $F=17{,}93$, el cuadrado del $t$ del coeficiente ($0{,}408/0{,}096=4{,}23$).

*Diagrama: **Granger en el VAR del café.** A la izquierda, el grafo con las dos flechas que rechazan (costo → precio y consumo → precio). A la derecha, la $F$ de los doce pares, con la causa en la columna y el efecto en la fila: lo sombreado es $p<0{,}05$.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/11-var-y-johansen.html#11-diagrama-3))

Tres advertencias. **Precedencia no es causa**: una tercera variable omitida puede mover a las dos. **Depende del sistema**: cambia si se agregan o quitan variables. Y **el VAR en diferencias omite la corrección de errores**: la $F$ del ingreso sobre el consumo da $0{,}39$ ($p=0{,}53$), pero el [cap. 10](https://aaramirez.github.io/mate-econometria/10-cointegracion.html) mostró que el consumo se ajusta al desequilibrio con el ingreso con velocidad $0{,}40$. En un sistema cointegrado, Granger se contrasta con el VECM, y también por los términos de corrección.

> **Laboratorio interactivo: Activa y desactiva los rezagos cruzados de un VAR simulado y mira la prueba F detectar la dirección**
>
> Dos series con el proceso $x_t=0{,}4x_{t-1}+b\,y_{t-1}+\varepsilon_t$, $y_t=0{,}4y_{t-1}+a\,x_{t-1}+\eta_t$. Mueves $a$ y $b$ (con 0 desaparece el rezago cruzado), la longitud $n$ y el número de rezagos de la prueba. Ves las dos $F$ contra el valor crítico del 5 %, y un botón repite 300 muestras para medir la frecuencia de rechazo (potencia y tamaño). Un botón final corre la prueba con los datos reales del café, tras apostar qué precede al precio. ¿Con $a=0$ y $b=0$ cuántas veces rechaza por azar? ¿Cuánto $n$ hace falta para detectar un efecto de $0{,}1$?
>
> El proceso es xₜ = 0,4 xₜ₋₁ + b yₜ₋₁ + εₜ y yₜ = 0,4 yₜ₋₁ + a xₜ₋₁ + ηₜ, con errores independientes. La prueba estima el VAR con constante y p rezagos y contrasta, con una F de p restricciones, que los rezagos de una variable no ayudan a predecir la otra. Con a ≠ 0 y b = 0, x precede a y y no al revés.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/11-var-y-johansen.html#11-lab-1

## Funciones de impulso-respuesta y descomposición de la varianza

La pregunta típica de un economista es dinámica: si el costo del café verde sube un 1 % de golpe, ¿qué pasa con el precio, el consumo y el ingreso en los próximos trimestres? La **función de impulso-respuesta** (*impulse response function*, IRF) la contesta. Se parte de la forma de promedios móviles del VAR (con las constantes quitadas).

**Proposición 11.3** (la respuesta de un VAR(1) son las potencias de A). En $X_t=AX_{t-1}+\varepsilon_t$ con todos los valores propios de $A$ de módulo menor que 1, $X_t=\sum_{j\ge0}A^j\varepsilon_{t-j}$. Por tanto, un choque $\delta$ en $\varepsilon_t$ (con los demás en cero) cambia $X_{t+j}$ en $\Psi_j\delta$, con $\Psi_j=A^j$. Para un VAR($p$), $\Psi_0=I$ y $\Psi_j=\sum_{i=1}^{\min(j,p)}A_i\Psi_{j-i}$.

**Demostración · [Proposición 11.3](https://aaramirez.github.io/mate-econometria/11-var-y-johansen.html#eco11-psi).** Sustituir repetidamente: $X_t=\varepsilon_t+AX_{t-1}=\varepsilon_t+A\varepsilon_{t-1}+A^2X_{t-2}=\cdots=\sum_{j=0}^{J-1}A^j\varepsilon_{t-j}+A^JX_{t-J}$. Si los valores propios de $A$ están dentro del círculo unidad, $A^J\to0$ (diagonaliza o usa la forma de Jordan: cada columna decae como $|\lambda|^J$ por una potencia de $J$), así que el resto se anula y queda la serie infinita. La respuesta de $X_{t+j}$ a $\varepsilon_t$ es la derivada $\partial X_{t+j}/\partial\varepsilon_t^\top=A^j$. Para $p$ rezagos, derivando la ecuación se obtiene $\Psi_j=A_1\Psi_{j-1}+\cdots+A_p\Psi_{j-p}$ con $\Psi_s=0$ si $s<0$, que es la fórmula del enunciado. $\blacksquare$

∎

Hay un problema: los errores están correlacionados ($\hat\rho=0{,}51$ entre costo y precio) y «un choque del costo con todo lo demás quieto» no existe en los datos. Se **ortogonaliza**: se busca una $P$ con $\Sigma=PP^\top$ y se escribe $\varepsilon_t=Pu_t$ con $\operatorname{Var}(u_t)=I$. La **factorización de Cholesky** (*Cholesky factorization*) da la única $P$ triangular inferior con diagonal positiva. Con ella, las respuestas ortogonales son $\Theta_j=\Psi_jP$.

**Proposición 11.4** (Cholesky con dos variables: el orden importa). Sea $\Sigma=\begin{pmatrix}\sigma_{11}&\sigma_{12}\\\sigma_{12}&\sigma_{22}\end{pmatrix}$ definida positiva. Con las variables en el orden $(x_1,x_2)$, $P=\begin{pmatrix}\sqrt{\sigma_{11}}&0\\\sigma_{12}/\sqrt{\sigma_{11}}&\sqrt{\sigma_{22}-\sigma_{12}^2/\sigma_{11}}\end{pmatrix}$. El choque $u_1$ mueve a las dos variables en el mismo instante y el choque $u_2$ solo mueve a $x_2$. Si se invierte el orden, la parte común $\sigma_{12}$ se atribuye a $x_2$, y las respuestas de impacto cambian salvo que $\sigma_{12}=0$.

**Demostración · [Proposición 11.4](https://aaramirez.github.io/mate-econometria/11-var-y-johansen.html#eco11-cholesky).** Con $P=\begin{pmatrix}a&0\\b&c\end{pmatrix}$, $PP^\top=\begin{pmatrix}a^2&ab\\ab&b^2+c^2\end{pmatrix}$. Igualar a $\Sigma$ da $a=\sqrt{\sigma_{11}}$, $b=\sigma_{12}/a$ y $c^2=\sigma_{22}-b^2=\sigma_{22}-\sigma_{12}^2/\sigma_{11}$, positivo porque $\Sigma$ es definida positiva ($\sigma_{11}\sigma_{22}>\sigma_{12}^2$). Las respuestas de impacto son las columnas de $P$: $(a,b)^\top$ para $u_1$ y $(0,c)^\top$ para $u_2$. Con el orden invertido, la matriz es la del mismo cálculo con $\sigma_{11}$ y $\sigma_{22}$ cambiados: el choque $u_2'$ ahora es el que mueve a las dos variables, con efecto $\sqrt{\sigma_{22}}$ en $x_2$ y $\sigma_{12}/\sqrt{\sigma_{22}}$ en $x_1$. Los efectos de impacto de la primera variable coinciden en los dos órdenes solo si $b=0$, es decir, si $\sigma_{12}=0$. $\blacksquare$

∎

**Con el café.** Dos variables, costo y precio, con $\hat\sigma_{11}=0{,}001144$, $\hat\sigma_{22}=0{,}000937$ y correlación $0{,}50$. Con el orden costo-precio, un choque del costo mueve el costo $3{,}38\,\%$ y el precio $1{,}53\,\%$ en el mismo trimestre; el choque propio del precio solo mueve el precio ($2{,}65\,\%$). Con precio primero, el choque del precio mueve el precio $3{,}06\,\%$ y el costo $1{,}69\,\%$. En el café, el orden natural es **costo, ingreso, precio, consumo**: el costo internacional no reacciona dentro del trimestre a un mercado chico y el consumo, lo último que se ajusta, va al final. Es una hipótesis económica, no un dato.

*Diagrama: **El orden de Cholesky, con dos variables.** El mismo VAR con la misma $\Sigma$ (correlación $0{,}50$) y dos órdenes: la parte común de los errores se atribuye a quien va primero.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/11-var-y-johansen.html#11-diagrama-5))

Con el orden elegido, el VAR del café da estas respuestas a un choque de una desviación típica (puntos porcentuales): el precio sube $1{,}53$ al instante, $0{,}52$ al trimestre siguiente y $0{,}18$ después, con un efecto acumulado de $2{,}37$: el **traspaso** del costo al precio es $2{,}37/3{,}38=0{,}70$. El consumo cae $0{,}44$ y $0{,}28$, con un acumulado de $-0{,}85$. Un choque del precio sube el consumo $0{,}37$ al instante y lo baja $0{,}27$ después (acumulado $0{,}18$), y un choque del ingreso lo sube $0{,}25$ ($0{,}18$ acumulado). Lo acumulado es la respuesta del **nivel** (porque el VAR está en diferencias).

*Diagrama: **Impulso-respuesta del VAR del café.** Cuatro respuestas a un choque de una desviación típica: el precio ante el costo (traspaso $0{,}70$), y el consumo ante el costo, el precio y el ingreso. Barras: la respuesta de cada trimestre; línea de rayas: el efecto acumulado.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/11-var-y-johansen.html#11-diagrama-4))

> **Laboratorio interactivo: Aplica un choque a una variable de un VAR y mira la respuesta de las demás en el tiempo**
>
> Estimas aquí mismo el VAR del café con la tabla trimestral. Eliges la variable que recibe el choque (costo, ingreso, precio o consumo), su tamaño en desviaciones típicas y el horizonte, y ves las cuatro respuestas, ya sea por trimestre o acumuladas. Antes, apuesta cuánto del alza del costo llega al precio en un año. ¿Cuánto se traspasa? ¿Qué variable reacciona más a un choque del precio? ¿Qué pasa con el consumo cuando el choque viene del ingreso?
>
> El VAR(1) se estima aquí mismo con la tabla trimestral: cambios de los logaritmos del costo, el ingreso, el precio y el consumo, con constante y ficticias de trimestre (118 observaciones). Las respuestas son ortogonales por Cholesky en el orden costo, ingreso, precio, consumo: el costo no reacciona al instante a nada; el consumo reacciona a todo. Se leen en puntos porcentuales.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/11-var-y-johansen.html#11-lab-2

La **descomposición de la varianza** (*forecast error variance decomposition*, FEVD) responde a otra pregunta: de la incertidumbre al predecir una variable a $h$ trimestres, ¿qué parte viene de cada choque? El error de predicción a $h$ pasos es $e_{t+h}=\sum_{j=0}^{h-1}\Psi_j\varepsilon_{t+h-j}$ (la misma suma que en el [cap. 11 de Series de tiempo](https://aaramirez.github.io/mate-series-de-tiempo/11-diagnostico-y-prediccion.html), en versión vectorial). Con $\varepsilon=Pu$, su varianza es $\sum_{j<h}\Psi_j\Sigma\Psi_j^\top=\sum_{j<h}\Theta_j\Theta_j^\top$, y la entrada $(i,i)$ se suma sobre los choques:

$$
V_i(h)=\sum_{l=1}^{n}\sum_{j=0}^{h-1}\theta_{j,il}^2,\qquad
\omega_{il}(h)=\frac{\sum_{j<h}\theta_{j,il}^2}{V_i(h)}.\tag{11.2}
$$

Cada $\omega_{il}(h)$ es la parte de la varianza de la variable $i$ que explica el choque $l$, y suman 1 (los $u_l$ son ortogonales y de varianza 1: no hay términos cruzados).

**Con el café.** El precio, a un trimestre: $26\,\%$ del choque del costo, $4\,\%$ del ingreso y $70\,\%$ de su propio choque; a cuatro trimestres, $24\,\%$, $4\,\%$, $65\,\%$ y $7\,\%$ del consumo, y a doce casi igual. El consumo es más propio: $79\,\%$ a doce trimestres. Con el orden inverso (consumo, precio, ingreso, costo), el costo pasa a explicar $11\,\%$ del precio a cuatro trimestres y el propio precio $85\,\%$.

*Diagrama: **Descomposición de la varianza del café.** Del precio y del consumo, a 1, 4 y 12 trimestres, con el orden costo, ingreso, precio, consumo; la última barra es el precio a cuatro trimestres con el orden inverso: el reparto cambia con el orden.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/11-var-y-johansen.html#11-diagrama-6))

> **Laboratorio interactivo: Cambia el orden de las variables en la factorización de Cholesky y mira cambiar el reparto de la varianza**
>
> Con el VAR del café (cuatro variables, las 24 órdenes posibles) o con dos variables (costo y precio) y una correlación $\rho$ de los errores que eliges, ves la parte de la varianza que se atribuye a cada choque a cada horizonte, y el reparto con el orden elegido junto al del orden inverso. Antes de cambiar el orden, apuesta si la parte del costo en la varianza del precio es igual con costo o con precio primero. ¿Para qué $\rho$ el orden deja de importar? ¿Qué variable es la menos sensible al orden en el VAR del café?
>
> La descomposición reparte la varianza del error de predicción a h pasos entre los choques ortogonalizados por Cholesky: depende del orden cuando los errores están correlacionados. Con ρ = 0 el orden no importa; con ρ alto, el primero se lleva la parte compartida. Caso real: VAR(1) del café en diferencias, estimado en vivo.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/11-var-y-johansen.html#11-lab-3

## Del VAR en niveles al modelo de corrección de errores vectorial

Ahora, las series en niveles. Si el sistema es I(1) y hay equilibrio, diferenciar todo pierde la corrección de errores (se vio con el ingreso sobre el consumo). Hay que reescribir el VAR en niveles de forma que contenga niveles y diferencias a la vez.

**Teorema 11.5** (del VAR al VECM). El VAR($p$) en niveles $X_t=c+A_1X_{t-1}+\cdots+A_pX_{t-p}+\varepsilon_t$ se escribe, sin cambiar nada, como el **modelo de corrección de errores vectorial** (VECM)

$$
\Delta X_t=c+\Pi X_{t-1}+\sum_{i=1}^{p-1}\Gamma_i\Delta X_{t-i}+\varepsilon_t,\tag{11.3}
$$

con $\Pi=-(I-A_1-\cdots-A_p)$ y $\Gamma_i=-\sum_{j=i+1}^{p}A_j$.

**Demostración · [Teorema 11.5](https://aaramirez.github.io/mate-econometria/11-var-y-johansen.html#eco11-vecm).** Resta $X_{t-1}$ de los dos lados: $\Delta X_t=c+(A_1+\cdots+A_p-I)X_{t-1}+\sum_{j=2}^{p}A_j(X_{t-j}-X_{t-1})+\varepsilon_t$, porque $\sum_{j=1}^pA_jX_{t-j}=\sum_jA_jX_{t-1}+\sum_{j=2}^pA_j(X_{t-j}-X_{t-1})$. Cada diferencia de niveles es una suma de diferencias: $X_{t-j}-X_{t-1}=-(\Delta X_{t-1}+\cdots+\Delta X_{t-j+1})$. Entonces $\sum_{j=2}^{p}A_j(X_{t-j}-X_{t-1})=-\sum_{j=2}^pA_j\sum_{i=1}^{j-1}\Delta X_{t-i}$, y al cambiar el orden de las sumas, el coeficiente de $\Delta X_{t-i}$ es $-\sum_{j=i+1}^pA_j=\Gamma_i$. El coeficiente de $X_{t-1}$ es $A_1+\cdots+A_p-I=\Pi$. $\blacksquare$

∎

Es la versión vectorial del modelo del cap. 10. Para $p=1$, $\Pi=A_1-I$. La matriz $\Pi$ resume todo el largo plazo, y sus propiedades dividen el mundo en tres casos:

- **Rango 0** ($\Pi=0$): no hay término de corrección; el sistema es un VAR en diferencias.
- **Rango completo** ($\operatorname{rango}\Pi=n$): las series ya eran estacionarias (se prueba más abajo) y se estima el VAR en niveles.
- **Rango intermedio** ($0<r<n$): hay $r$ combinaciones estacionarias. Es el caso de la cointegración.

> **Laboratorio interactivo: Elige los vectores de ajuste y de cointegración y mira armarse la matriz de largo plazo Π = αβ′ y su rango**
>
> Tres series simuladas con el modelo $\Delta x_t=\Pi x_{t-1}+\varepsilon_t$. Eliges cuántas relaciones hay ($r=0,1,2,3$), la velocidad de ajuste de cada variable ($\alpha$), los coeficientes de $\beta_1=(1,-b,0)$ y $\beta_2=(0,1,-c)$ y un ajuste cruzado. Ves las matrices $\alpha$, $\beta'$ y su producto $\Pi$, sus valores singulares y su rango, y debajo las series y los términos de equilibrio $\beta' x$. Antes de subir $r$ a 3, apuesta qué pasa con las series. ¿Qué cuenta el rango de $\Pi$? ¿Cuántas tendencias comunes quedan con $r=2$?
>
> El modelo es Δxₜ = Π xₜ₋₁ + εₜ con Π = α β′, simulado en vivo con semilla. Los vectores de cointegración son las columnas de β: β₁ = (1, −b, 0), β₂ = (0, 1, −c) y β₃ = (0, 0, 1). La columna k de α dice cómo reacciona cada variable al desequilibrio de la relación k. El rango de Π se cuenta con sus valores singulares.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/11-var-y-johansen.html#11-lab-4

## El rango de cointegración

Si el rango de $\Pi$ es $r$, la matriz se factoriza en dos de rango $r$: $\Pi=\alpha\beta^\top$, con $\alpha$ y $\beta$ de $n\times r$ y rango columna completo (es la **factorización de rango**: las columnas de $\alpha$ son una base del espacio columna de $\Pi$). Las filas de $\beta^\top$ son los **vectores de cointegración** (*cointegrating vectors*): cada uno define una relación de equilibrio $\beta_k^\top X_t$. Las columnas de $\alpha$ son las **velocidades de ajuste** (*adjustment coefficients*): cuánto corrige cada variable un desequilibrio de cada relación.

**Teorema 11.6** (rango de Π y relaciones estacionarias). Sea $X_t$ un vector I(1) (cada $\Delta X_t$ es estacionario) que sigue el VECM [(11.3)](https://aaramirez.github.io/mate-econometria/11-var-y-johansen.html#eq:eco11-vecm). Si $\operatorname{rango}\Pi=r$, entonces $\Pi=\alpha\beta^\top$ y las $r$ combinaciones $\beta^\top X_t$ son estacionarias. Además, $r<n$: un sistema I(1) no puede tener $\Pi$ invertible.

**Demostración · [Teorema 11.6](https://aaramirez.github.io/mate-econometria/11-var-y-johansen.html#eco11-rango).** La factorización existe por la definición de rango. Despeja el término de largo plazo de [(11.3)](https://aaramirez.github.io/mate-econometria/11-var-y-johansen.html#eq:eco11-vecm): $\alpha\beta^\top X_{t-1}=\Delta X_t-c-\sum\Gamma_i\Delta X_{t-i}-\varepsilon_t$. El lado derecho es estacionario (suma de procesos estacionarios y una constante). Como $\alpha$ tiene rango columna completo, $\alpha^\top\alpha$ es invertible y $\beta^\top X_{t-1}=(\alpha^\top\alpha)^{-1}\alpha^\top\bigl(\Delta X_t-c-\sum\Gamma_i\Delta X_{t-i}-\varepsilon_t\bigr)$, que es estacionario. Si $r=n$, $\Pi$ es invertible y $X_{t-1}=\Pi^{-1}(\Delta X_t-c-\cdots-\varepsilon_t)$ sería estacionario, contra la hipótesis de que es I(1). $\blacksquare$

∎

Se enuncia el recíproco (viene del teorema de representación de Granger del [cap. 10](https://aaramirez.github.io/mate-econometria/10-cointegracion.html)): el número de relaciones independientes es exactamente $r$, y quedan $n-r$ **tendencias comunes** (*common trends*). En el café, cuatro paseos se explican con dos tendencias.

La factorización no es única: para cualquier matriz invertible $C$ de $r\times r$, $\alpha C\,(\beta C^{-\top})^\top=\alpha\beta^\top$. Los datos fijan $\Pi$ y el **espacio** generado por las columnas de $\beta$, pero no los vectores uno por uno. Hay que **normalizar** (poner un 1 en cada vector sobre una variable distinta, por ejemplo consumo y precio) y, si se quiere interpretar cada relación, **identificar** con restricciones económicas. Es el mismo problema de identificación del [cap. 9](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html). Con $r=2$ hace falta imponer al menos una restricción por relación.

**Con el café.** El VECM de rango 2 con ficticias, normalizado en consumo y precio, tiene vectores $\beta^\top=\begin{pmatrix}1&0&-0{,}329&0{,}185\\0&1&-0{,}697&-0{,}358\end{pmatrix}$ sobre (consumo, precio, ingreso, costo) y velocidades $\alpha$ de $-0{,}498$ y $-0{,}028$ (consumo), $0{,}296$ y $-0{,}871$ (precio), $-0{,}007$ y $0{,}012$ (ingreso, que casi no se ajusta a nada: es **débilmente exógeno**, *weakly exogenous*, pues no corrige ningún desequilibrio) y $-0{,}436$ y $-0{,}279$ (costo). El producto $\Pi=\alpha\beta^\top$ tiene valores singulares $1{,}154$; $0{,}762$; $0$ y $0$: rango 2. Cada vector es una **mezcla** de la demanda y la oferta, porque los dos equilibrios se cumplen a la vez. Para separarlas se impone una exclusión por relación: **la demanda no lleva el costo** y **la oferta no lleva el ingreso**. Dentro del plano que generan los dos vectores, la combinación con el costo en cero es $q=-0{,}516\,p+0{,}689\,y$ (demanda), y la combinación con el ingreso en cero, $q=0{,}472\,p-0{,}354\,w$ (oferta). La demanda queda cerca del modelo verdadero ($-0{,}45$ y $0{,}70$): da $-0{,}52$ y $0{,}69$ (la estática del [cap. 2](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html) daba $-0{,}39$ y $0{,}62$). La oferta se recupera peor: sale con $0{,}47$ y $-0{,}35$, contra los verdaderos $0{,}80$ y $-0{,}50$. La causa no es el error autocorrelacionado con que se generó (un error estacionario no sesga el vector), sino que la oferta verdadera lleva una **tendencia determinista** ($-0{,}0010$ por trimestre) que Johansen con solo constante omite; el MCO de largo plazo, sin ella, da $0{,}46$ y $-0{,}35$. Con una restricción por relación el sistema queda **exactamente identificado**: se imponen, no se contrastan.

*Diagrama: **Π = αβ′ con el café.** $\Pi$ de $4\times4$ es el producto de $\alpha$ de $4\times2$ y $\beta^\top$ de $2\times4$: el ancho común, 2, es el rango. Abajo, las dos relaciones identificadas con las exclusiones (la demanda sin el costo, la oferta sin el ingreso): la demanda queda cerca de los valores verdaderos, y la oferta sale más baja porque la oferta verdadera lleva una tendencia determinista que la especificación con solo constante omite.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/11-var-y-johansen.html#11-diagrama-7))

*Diagrama: **Cuatro paseos y dos equilibrios.** Arriba, los logaritmos de las cuatro series, restados de su primer valor: cada una pasea. Abajo, los dos términos de equilibrio $\beta^\top x$ sin su media: oscilan con la estación y vuelven siempre a cero (desviaciones típicas $0{,}031$ y $0{,}043$).* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/11-var-y-johansen.html#11-diagrama-8))

## El método de Johansen: pruebas de la traza y del máximo valor propio

Falta estimar el rango $r$ y los vectores. **Johansen** (1988, 1991) lo hace con máxima verosimilitud y de un solo golpe, sin elegir una variable dependiente como Engle-Granger. La idea es que $\Pi X_{t-1}$ explica a $\Delta X_t$, así que se miden las **correlaciones canónicas** (*canonical correlations*) entre los dos conjuntos de variables, $\Delta X_t$ y $X_{t-1}$, una vez quitada la influencia de los rezagos de las diferencias (la técnica de [Análisis multivariante](https://aaramirez.github.io/mate-multivariante/11-correlacion-canonica-y-escalamiento.html)):

1. Se regresan $\Delta X_t$ y $X_{t-1}$ sobre una constante y los $p-1$ rezagos $\Delta X_{t-1},\dots,\Delta X_{t-p+1}$ y se guardan los residuos $R_{0t}$ y $R_{1t}$.
2. Se calculan las matrices de momentos $S_{ij}=T^{-1}\sum_tR_{it}R_{jt}^\top$ para $i,j\in\{0,1\}$.
3. Se resuelve el problema de valores propios $\left|\lambda S_{11}-S_{10}S_{00}^{-1}S_{01}\right|=0$. Sus raíces ordenadas $1>\hat\lambda_1\ge\cdots\ge\hat\lambda_n\ge0$ son los cuadrados de las correlaciones canónicas entre $R_0$ y $R_1$.
4. Los vectores propios son las estimaciones de $\beta$ (normalizados con $\beta^\top S_{11}\beta=I$) y $\hat\alpha=S_{01}\hat\beta$.

**Proposición 11.7** (traza y máximo valor propio, enunciadas). Con $r$ relaciones, el máximo de la verosimilitud concentrada, bajo normalidad, es proporcional a $|S_{00}|\prod_{i=1}^{r}(1-\hat\lambda_i)$. El cociente de verosimilitudes para $H_0$: «rango $\le r$» contra «rango $>r$» da el **estadístico de la traza** (*trace statistic*) y el del **máximo valor propio** (*maximum eigenvalue statistic*):

$$
\lambda_{\text{traza}}(r)=-T\sum_{i=r+1}^{n}\log(1-\hat\lambda_i),\qquad
\lambda_{\max}(r)=-T\log(1-\hat\lambda_{r+1}).\tag{11.4}
$$

Bajo la nula, su distribución límite no es una $\chi^2$: es un funcional de movimientos brownianos (un Dickey-Fuller multivariante), que depende de $n-r$ y de los términos determinísticos, y sus valores críticos se obtienen por simulación (Osterwald-Lenum; MacKinnon, Haug y Michelis).

Los $\hat\lambda_i$ restantes chicos significan que otra relación no hace falta: $-T\log(1-\hat\lambda_i)\approx T\hat\lambda_i$ es chico.

**El procedimiento secuencial.** Se prueba $H_0$: rango $\le0$; si se rechaza (traza mayor que el crítico), se prueba rango $\le1$; y así hasta el primer $r$ que no se rechaza. Ese es el rango elegido. La prueba del máximo valor propio es la misma, pero compara el $r$ contra el $r+1$ y usa un solo valor propio por paso.

**Con el café** (cuatro series, constante, 2 rezagos en diferencias, $T=117$, sin ficticias), los valores propios son $0{,}3395$; $0{,}2278$; $0{,}0308$ y $0{,}0007$. La traza vale $82{,}52$; $33{,}98$; $3{,}74$ y $0{,}08$ contra los críticos del 5 % $47{,}85$; $29{,}80$; $15{,}49$ y $3{,}84$: se rechaza rango $0$ y rango $\le1$, y no se rechaza rango $\le2$. **Rango 2.** El máximo valor propio vale $48{,}54$; $30{,}24$; $3{,}66$ y $0{,}08$ contra $27{,}59$; $21{,}13$; $14{,}26$ y $3{,}84$: la misma conclusión. También sale rango 2 con 0 o 1 rezago.

*Diagrama: **Johansen con el café.** A la izquierda, el procedimiento secuencial de la traza con sus tres pasos y el rango elegido; a la derecha, las cuatro trazas contra su valor crítico del 5 % y los valores propios.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/11-var-y-johansen.html#11-diagrama-9))

> **Laboratorio interactivo: Mira cómo cambian los valores propios de Johansen con una o dos relaciones de cointegración**
>
> Tres series simuladas con $r=0$, 1 o 2 relaciones y velocidad de ajuste $s$, o los datos reales (las tres tasas, el café). El laboratorio calcula Johansen en vivo (regresiones auxiliares, $S_{ij}$, valores propios por Jacobi y traza) y dibuja las series, las trazas contra el crítico del 5 % y los $\hat\lambda$. Un botón repite 200 muestras y cuenta qué rango elige la prueba, y una fuente de «$r$ oculto» deja apostar el número de relaciones antes de revelarlo. ¿Qué valores propios se disparan con $r=2$? ¿Qué le pasa a la prueba cuando $s$ es pequeño o $n$ es corto?
>
> El laboratorio calcula Johansen en vivo: regresa los cambios y los niveles rezagados sobre una constante (y los cambios rezagados, en los datos reales), arma las covarianzas S₀₀, S₀₁ y S₁₁, resuelve el problema de valores propios y calcula la traza −T·Σ log(1 − λ). En lo simulado, tres series con Δx₁ = −s(x₁ − x₂) + ε₁, Δx₂ = −s(x₂ − x₃) + ε₂ y Δx₃ = ε₃ según el rango r. Con datos reales: tasas con 2 rezagos y café con 2 rezagos.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/11-var-y-johansen.html#11-lab-5

**Con las tres tasas de interés.** La de 3 meses, la de 1 año y la de 10 años (mensuales, 2000-2024) se mueven juntas: es la hipótesis de las expectativas (cada plazo largo es un promedio de las tasas cortas esperadas). Con constante y 2 rezagos, la traza da $48{,}87$; $22{,}86$ y $0{,}06$ contra $29{,}80$; $15{,}49$ y $3{,}84$: **rango 2**. Los vectores, normalizados en las dos tasas cortas, son $(1;\,0;\,-0{,}973)$ y $(0;\,1;\,-1{,}024)$: los dos diferenciales con la tasa de 10 años, casi con coeficiente 1. Con tres series y dos relaciones queda una sola tendencia común, la de la tasa corta, de la que las otras dos cuelgan.

*Diagrama: **Las tres tasas de interés.** Arriba, las tres tasas (la de 10 años siempre por encima); abajo, los dos diferenciales que Johansen halla como relaciones de cointegración, ambos estacionarios. Traza $48{,}87$; $22{,}86$ y $0{,}06$: rango 2.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/11-var-y-johansen.html#11-diagrama-10))

**Cautelas.** La prueba depende de las elecciones previas: los rezagos, los términos determinísticos (aquí, constante sin tendencia) y las ficticias estacionales, que `coint_johansen` no admite; por eso el café se contrasta sin ellas (la estación queda en los residuos, como en el [cap. 10](https://aaramirez.github.io/mate-econometria/10-cointegracion.html)). Con series cortas y ajuste lento, la prueba subestima el rango (el laboratorio lo muestra). Y da el **espacio** de cointegración: identificar demanda y oferta requiere la teoría del [cap. 9](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html).

> **En la práctica.** **Dónde vive el VAR.** Los bancos centrales usan VAR y VECM para estudiar cómo una tasa de política se transmite a los precios y la producción; las empresas de consumo masivo miden el traspaso de costos a precios con modelos de corrección de errores, como el $0{,}70$ de este capítulo; y en el *trading* de pares, Johansen busca combinaciones estacionarias de varios activos. En Python, `statsmodels` trae `VAR`, `VECM` y `coint_johansen`; en R, `vars` y `urca`; EViews, Stata y gretl (libre) traen el mismo procedimiento.

### Práctica (en la terminal): Johansen con R: cuántos vectores de cointegración aceptan las tres tasas de interés (y la misma práctica en Python)

Vas a aplicar `urca::ca.jo` a las tres tasas del país con constante y 2 rezagos en diferencias, leer la prueba de la traza y la del máximo valor propio, y mirar los dos vectores de cointegración y su combinación. Trabaja en la carpeta `econometria` del [cap. 1](https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html), con el entorno activado; si llegas directo, crea la carpeta y el entorno como dice el cap. 1 y descarga `eco.py`.

```
# Windows
cd $HOME\econometria
.venv\Scripts\activate
curl.exe -O https://aaramirez.github.io/mate-econometria/datos/eco.py

# macOS y Linux
cd ~/econometria
source .venv/bin/activate
curl -O https://aaramirez.github.io/mate-econometria/datos/eco.py
```

1. Guarda este programa como `johansen_tasas.R`. Se corre con R instalado (`Rscript johansen_tasas.R`) o, sin instalar nada, en la consola de webR (`https://webr.r-wasm.org/latest/`, gratis y sin registro), donde se instala el paquete con `webr::install("urca")`.

```
# Cap. 11: Johansen con urca::ca.jo sobre las tres tasas de interés del país (3 meses, 1 año y 10 años)
library(urca)
tasas <- read.csv("https://aaramirez.github.io/mate-econometria/datos/tasas.csv")
x <- tasas[, c("tasa_3m", "tasa_1a", "tasa_10a")]
cat("meses:", nrow(x), " última fila:", unlist(tasas[nrow(tasas), ]), "\n")

# K es el número de rezagos del VAR en niveles: K = 3 equivale a 2 rezagos en diferencias
j <- ca.jo(x, type = "trace", ecdet = "none", K = 3, spec = "transitory")
cat("\n== traza ==\n")
print(round(cbind(estadistico = j@teststat, j@cval), 2))
cat("valores propios:", round(j@lambda, 4), "\n")

jm <- ca.jo(x, type = "eigen", ecdet = "none", K = 3, spec = "transitory")
cat("\n== máximo valor propio ==\n")
print(round(cbind(estadistico = jm@teststat, jm@cval), 2))

# los dos vectores de cointegración, normalizados en la tasa de 3 meses y en la de 1 año
r2 <- cajorls(j, r = 2)
beta <- r2$beta
cat("\n== beta (columnas: relación 1 y relación 2) ==\n")
print(round(beta, 3))
cat("\n== alfa: cuánto reacciona cada tasa a cada desequilibrio ==\n")
print(round(coef(r2$rlm)[1:2, ], 3))

# los diferenciales son estacionarios: se grafican los términos de equilibrio
ec <- as.matrix(x) %*% beta
png("johansen_tasas.png", width = 900, height = 450)
par(mfrow = c(1, 2))
plot(ts(ec[, 1], start = 2000, frequency = 12), ylab = "", main = "relación 1: tasa de 3 meses - 0,973 x tasa de 10 años")
plot(ts(ec[, 2], start = 2000, frequency = 12), ylab = "", main = "relación 2: tasa de 1 año - 1,024 x tasa de 10 años")
dev.off()
cat("\nrango elegido por la traza: ", sum(j@teststat > j@cval[, "5pct"]), "\n")
```

2. Córrelo:

```
Rscript johansen_tasas.R
```

3. La misma práctica en Python, con `statsmodels`, que además estima el VAR del café y sus impulso-respuesta. Guarda este programa como `vars_johansen.py`.

```
"""Cap. 11: el VAR del café y Johansen con statsmodels (la misma práctica de R, en Python).
Uso: python vars_johansen.py   (en la carpeta econometria, con el entorno activado; escribe vars_johansen.png)"""
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from statsmodels.tsa.api import VAR
from statsmodels.tsa.vector_ar.vecm import coint_johansen

from eco import tasas, trimestral

warnings.filterwarnings("ignore")

d = trimestral()
# VAR en diferencias, en el orden costo, ingreso, precio, consumo, con ficticias de trimestre
dd = d[["lw", "ly", "lp", "lq"]].diff().dropna()
ficticias = pd.get_dummies(d.trim.iloc[1:], prefix="T", drop_first=True).astype(float).values
sel = VAR(dd, exog=ficticias).select_order(4)
print("rezagos elegidos por AIC:", sel.selected_orders["aic"])
res = VAR(dd, exog=ficticias).fit(1)
print("A1 (filas: ecuación; columnas: lw, ly, lp, lq rezagadas):")
print(np.round(res.coefs[0], 3))

for causa, efecto in [("lw", "lp"), ("lq", "lp"), ("lp", "lw"), ("ly", "lq")]:
    g = res.test_causality(efecto, [causa], kind="f")
    print(f"Granger {causa} -> {efecto}: F = {g.test_statistic:.2f}, p = {g.pvalue:.2g}")

irf = res.irf(12)
print("respuesta de lp a un choque de 1 d.t. de lw, trimestres 0 a 3 (ortogonal, orden lw, ly, lp, lq):")
print(np.round(irf.orth_irfs[:4, 2, 0], 4))
print("traspaso acumulado a 12 trimestres:", round(irf.orth_cum_effects[12, 2, 0] / irf.orth_irfs[0, 0, 0], 2))
fev = res.fevd(4)
print("varianza de lp a 4 trimestres, por choque (lw, ly, lp, lq):", np.round(fev.decomp[2, 3], 3))

# Johansen sobre las tres tasas (constante, 2 rezagos en diferencias)
r = tasas()[["tasa_3m", "tasa_1a", "tasa_10a"]]
j = coint_johansen(r.values, det_order=0, k_ar_diff=2)
print("\nTasas: traza", np.round(j.lr1, 2), "crítico 5 %", np.round(j.cvt[:, 1], 2))
print("       máx. valor propio", np.round(j.lr2, 2), "crítico 5 %", np.round(j.cvm[:, 1], 2))
print("       rango:", int(np.sum(j.lr1 > j.cvt[:, 1])))
# Johansen sobre las cuatro series del café, sin ficticias
j4 = coint_johansen(d[["lq", "lp", "ly", "lw"]].values, det_order=0, k_ar_diff=2)
print("Café: traza", np.round(j4.lr1, 2).tolist(), "crítico 5 %", np.round(j4.cvt[:, 1], 2).tolist(), "rango:", int(np.sum(j4.lr1 > j4.cvt[:, 1])))

fig, ejes = plt.subplots(1, 2, figsize=(12, 4))
for k, nombre in enumerate(["costo", "ingreso", "precio", "consumo"]):
    ejes[0].plot(range(13), 100 * irf.orth_irfs[:, k, 0], marker="o", label=nombre)
ejes[0].axhline(0, c="gray", lw=0.8)
ejes[0].set_title("respuesta a un choque del costo (%)")
ejes[0].set_xlabel("trimestres")
ejes[0].legend()
ejes[1].plot(2000 + np.arange(len(r)) / 12, r.values, label=list(r.columns))
ejes[1].legend()
ejes[1].set_title("las tres tasas (%)")
plt.tight_layout()
plt.savefig("vars_johansen.png", dpi=120)
plt.show()
```

4. Córrelo:

```
# Windows
python vars_johansen.py

# macOS y Linux
python3 vars_johansen.py
```

**Qué observar:** que en R la traza vale $0{,}06$; $22{,}86$ y $48{,}87$ (`urca` las lista de la última hipótesis a la primera) contra los críticos del 5 % $8{,}18$; $17{,}95$ y $31{,}52$, que el máximo valor propio vale $0{,}06$; $22{,}80$ y $26{,}01$ y que los dos rechazan «rango 0» y «rango $\le1$» sin rechazar «rango $\le2$»: **dos vectores de cointegración**. Que los valores propios son $0{,}0838$; $0{,}0739$ y $0{,}0002$ y que $\beta$, normalizado, da $(1;\,0;\,-0{,}973)$ y $(0;\,1;\,-1{,}024)$: cada vector es un diferencial entre una tasa corta y la de 10 años, con coeficiente cercano a 1. Los críticos de `urca` ($8{,}18$; $17{,}95$ y $31{,}52$ con `ecdet = "none"`) difieren de los de `statsmodels` ($3{,}84$; $15{,}49$ y $29{,}80$) en la especificación determinista (`ecdet = "none"` con `spec = "transitory"`, frente a `det_order = 0`) y en la tabla (Osterwald-Lenum, frente a MacKinnon, Haug y Michelis): los estadísticos coinciden, los críticos no, y la conclusión sí. En Python, que `AIC` elige 1 rezago (`select_order(4)` da $-31{,}44$; $-31{,}42$; $-31{,}26$ y $-31{,}15$ de 1 a 4 rezagos, y el `BIC` elige 0), que $\hat A_1$ tiene $0{,}408$ y $0{,}516$ en la fila del precio, que Granger costo $\to$ precio da $F=17{,}93$ ($p=2{,}8\cdot10^{-5}$) y consumo $\to$ precio $7{,}48$, que el traspaso acumulado del costo al precio es $0{,}70$ (con $1{,}53$ al instante), que el precio reparte su varianza a cuatro trimestres en $0{,}245$; $0{,}036$; $0{,}645$ y $0{,}074$ y que para el café, sin ficticias, la traza da $82{,}52$; $33{,}98$; $3{,}74$ y $0{,}08$ y rango 2. Si `plt.show()` no abre ventana, mira `vars_johansen.png`.

## Ejercicios

**Ejercicio 11.1** ★☆☆. Cuenta los parámetros de un VAR($p$) de $n$ variables con constante. ¿Cuántos tiene el del café ($n=4$) con $p=1$ y con $p=3$, sin las ficticias, y cuántas observaciones por parámetro quedan con $T=118$? ¿Por qué se prefiere pocos rezagos?

**Pista.** Cada ecuación tiene $1+np$ coeficientes; la covarianza $\Sigma$ simétrica tiene $n(n+1)/2$.

**Solución.** Coeficientes: $n(1+np)$, más $n(n+1)/2$ covarianzas. Con $n=4$: $p=1$ da $4\cdot5+10=30$ y $p=3$ da $4\cdot13+10=62$. Las observaciones por ecuación son $118$ para $5$ y $13$ regresores: $23{,}6$ y $9{,}1$ por parámetro. Con más rezagos, cada coeficiente se estima con menos datos.

**Ejercicio 11.2** ★☆☆. Para $X_t=AX_{t-1}+\varepsilon_t$ con $A=\begin{pmatrix}0{,}5&0{,}2\\0&0{,}4\end{pmatrix}$ y $\Sigma=\begin{pmatrix}1&0{,}5\\0{,}5&1\end{pmatrix}$, ¿qué variable precede en el sentido de Granger a cuál? Calcula $\Psi_1$ y $\Psi_2$ y las respuestas de impacto con Cholesky en el orden $(x,y)$.

**Pista.** La fila de cada ecuación dice quién entra; $\Psi_j=A^j$ y $P=\begin{pmatrix}1&0\\0{,}5&\sqrt{0{,}75}\end{pmatrix}$.

**Solución.** En la fila de $x$ entra $y_{t-1}$ ($0{,}2$), y en la de $y$ no entra $x_{t-1}$ ($0$): $y$ precede a $x$ y no al revés. $\Psi_1=A$ y $\Psi_2=A^2=\begin{pmatrix}0{,}25&0{,}18\\0&0{,}16\end{pmatrix}$. De impacto, las columnas de $P$: $u_x$ mueve $x$ en $1$ e $y$ en $0{,}5$, y $u_y$ mueve solo $y$ en $0{,}866$.

**Ejercicio 11.3** ★★☆. Un VAR(2) tiene $A_1=\begin{pmatrix}0{,}5&0{,}3\\0{,}1&0{,}6\end{pmatrix}$ y $A_2=\begin{pmatrix}0{,}2&0\\0{,}2&0{,}1\end{pmatrix}$. Escríbelo como VECM: calcula $\Pi$ y $\Gamma_1$, el rango de $\Pi$ y una factorización $\alpha\beta^\top$. ¿Qué dice del sistema?

**Pista.** $\Pi=A_1+A_2-I$ y $\Gamma_1=-A_2$. Si las filas de $\Pi$ son proporcionales, el rango es 1.

**Solución.** $A_1+A_2=\begin{pmatrix}0{,}7&0{,}3\\0{,}3&0{,}7\end{pmatrix}$, luego $\Pi=\begin{pmatrix}-0{,}3&0{,}3\\0{,}3&-0{,}3\end{pmatrix}$ y $\Gamma_1=\begin{pmatrix}-0{,}2&0\\-0{,}2&-0{,}1\end{pmatrix}$. El determinante de $\Pi$ es $0{,}09-0{,}09=0$ y $\Pi\ne0$: rango 1, con $\alpha=(-0{,}3;\,0{,}3)^\top$ y $\beta=(1;\,-1)^\top$. Las dos variables cointegran con vector $(1,-1)$ (su diferencia es estacionaria), $x$ se ajusta con velocidad $-0{,}3$ e $y$ con $+0{,}3$, y la suma $x+y$ es la tendencia común.

**Ejercicio 11.4** ★★☆. Un VAR(1) bivariado con $A=\begin{pmatrix}0{,}5&0{,}5\\0{,}5&0{,}5\end{pmatrix}$. Calcula sus valores propios y $\Pi=A-I$. Demuestra que $x_t-y_t$ es estacionario y que $x_t+y_t$ es un paseo al azar.

**Pista.** Los valores propios de una matriz $2\times2$ con filas iguales son $0$ y la suma de la diagonal. Multiplica el VAR por los vectores $(1,-1)$ y $(1,1)$ por la izquierda.

**Solución.** Los valores propios son $1$ y $0$: una raíz unitaria. $\Pi=\begin{pmatrix}-0{,}5&0{,}5\\0{,}5&-0{,}5\end{pmatrix}$, de rango 1. Restando las dos ecuaciones, $x_t-y_t=0\cdot(x_{t-1}-y_{t-1})+(\varepsilon_{1t}-\varepsilon_{2t})$: es un ruido blanco, estacionario. Sumándolas, $x_t+y_t=(x_{t-1}+y_{t-1})+(\varepsilon_{1t}+\varepsilon_{2t})$: un paseo al azar. Es la cointegración más simple.

**Ejercicio 11.5** ★★☆. Con los valores propios del café, $0{,}3395$; $0{,}2278$; $0{,}0308$ y $0{,}0007$, y $T=117$, calcula las trazas y el máximo valor propio de $H_0$: rango $\le1$ y decide con los críticos del 5 % ($29{,}80$ y $21{,}13$).

**Pista.** $\lambda_{\text{traza}}(1)=-T\sum_{i=2}^{4}\log(1-\hat\lambda_i)$ y $\lambda_{\max}(1)=-T\log(1-\hat\lambda_2)$.

**Solución.** La traza: $-117\,[\log0{,}7722+\log0{,}9692+\log0{,}9993]=117\,(0{,}2587+0{,}0313+0{,}0007)=33{,}99$ (el programa da $33{,}98$ sin redondear). El máximo: $-117\log0{,}7722=30{,}25$ ($30{,}24$ sin redondear). Los dos superan sus críticos ($29{,}80$ y $21{,}13$): se rechaza rango $\le1$. Con rango $\le2$ la traza es $3{,}74<15{,}49$: no se rechaza.

**Ejercicio 11.6** ★★★. Demuestra que si $\Sigma$ es diagonal, las respuestas ortogonales por Cholesky no dependen del orden de las variables (salvo la permutación de las columnas), y que $\omega_{il}(h)$ tampoco. Da un ejemplo de tres variables.

**Pista.** Con $\Sigma$ diagonal, $P=\operatorname{diag}(\sqrt{\sigma_{ii}})$ en cualquier orden. ¿Qué le hace permutar variables a $\Psi_j$?

**Solución.** Si $\Sigma=\operatorname{diag}(\sigma_{ii})$, la factorización triangular con diagonal positiva es $P=\operatorname{diag}(\sqrt{\sigma_{ii}})$ en cualquier orden, y permutar las variables permuta filas y columnas de $A$, de $\Psi_j$ y de $P$ de la misma manera, así que $\Theta_j=\Psi_jP$ queda igual salvo la permutación. Por [(11.2)](https://aaramirez.github.io/mate-econometria/11-var-y-johansen.html#eq:eco11-fevd), $\omega_{il}$ depende solo de las entradas $\theta_{j,il}$, que no cambian. En los datos, con $\rho=0{,}51$ entre costo y precio, el reparto sí depende del orden.

**Ejercicio 11.7** ★★★. Con los vectores del café $\beta_1=(1,0,-0{,}329,0{,}185)$ y $\beta_2=(0,1,-0{,}697,-0{,}358)$ sobre (consumo, precio, ingreso, costo), encuentra la combinación $\beta_1+c\,\beta_2$ que excluye el costo (la demanda) y la que excluye el ingreso (la oferta). ¿Por qué con una exclusión por relación no queda nada por contrastar?

**Pista.** Para la demanda, el coeficiente del costo es $0{,}185-0{,}358\,c=0$. Para la oferta, combina de modo que el coeficiente del ingreso sea cero.

**Solución.** Demanda: $c=0{,}185/0{,}358\approx0{,}516$ (con los coeficientes sin redondear), que da $(1;\,0{,}516;\,-0{,}689;\,0)$, es decir $q=-0{,}516\,p+0{,}689\,y$. Oferta: la combinación $\beta_1+c\,\beta_2$ con $-0{,}329-0{,}697\,c=0$ da $c=-0{,}472$: $(1;\,-0{,}472;\,0;\,0{,}354)$, $q=0{,}472\,p-0{,}354\,w$. Cada relación necesita $r-1=1$ restricción y se impuso exactamente una: no sobra ninguna que contrastar (una prueba de sobreidentificación pediría una exclusión más).

## Con la IA

### Prompt para la IA: Revisa mi VAR y mi prueba de Johansen

```
Te paso: las variables y su orden de integración, el número de rezagos del VAR y cómo los elegí, los términos determinísticos, los estadísticos de la traza y del máximo valor propio con sus críticos, los vectores de cointegración y el orden que usé para Cholesky. Dime, en orden: si el rango elegido es coherente con las dos pruebas; si el resultado es robusto al número de rezagos; qué restricciones haría falta imponer para identificar cada relación; si mi orden de Cholesky se justifica con la economía y cómo cambiaría la descomposición de la varianza con otro orden. Si falta un dato para concluir, dime cuál.
```

## La idea clave

Un VAR hace depender cada variable del pasado de todas y se estima con MCO ecuación por ecuación, que es eficiente porque los regresores son los mismos; se lee con la causalidad de Granger (precedencia, no causa), con el impulso-respuesta $\Psi_j=A^j$ ortogonalizado por Cholesky y con la descomposición de la varianza, que dependen del orden salvo que los errores no estén correlacionados. En niveles, el VAR se reescribe como VECM, $\Delta X_t=\Pi X_{t-1}+\sum\Gamma_i\Delta X_{t-i}+\varepsilon_t$ con $\Pi=-(I-A_1-\cdots-A_p)$, y el **rango** de $\Pi=\alpha\beta^\top$ cuenta las relaciones de equilibrio: $\beta^\top X_t$ es estacionario y quedan $n-r$ tendencias comunes. Johansen lo estima por correlación canónica y lo contrasta con la traza y el máximo valor propio, con valores críticos no estándar. En el café el rango es 2 (demanda y oferta), con un traspaso del costo al precio de $0{,}70$, y en las tasas el rango es 2 (los diferenciales de plazos).

*El rango de la matriz de largo plazo cuenta las relaciones de equilibrio entre las series.*

## Pruébate

### Pruébate

- **¿Por qué MCO ecuación por ecuación es eficiente en un VAR?**
  Respuesta: Porque todas las ecuaciones tienen los mismos regresores: el estimador de MCG del sistema se reduce a MCO en cada una y la covarianza $\Sigma$ se cancela.
- **¿Qué dice que $x$ no causa en el sentido de Granger a $y$?**
  Respuesta: Que los rezagos de $x$ no mejoran la predicción de $y$; en el VAR, que sus coeficientes en la ecuación de $y$ son cero (se contrasta con una $F$).
- **¿Qué son las respuestas de un VAR(1) a un choque?**
  Respuesta: $\Psi_j=A^j$ (con $\Psi_0=I$); con Cholesky, $\Theta_j=\Psi_jP$.
- **¿Por qué importa el orden en Cholesky?**
  Respuesta: Porque la parte común de los errores correlacionados se atribuye a la variable que va primero; con $\sigma_{12}=0$ el orden no importa.
- **¿Qué cuenta el rango de $\Pi$ en un VECM?**
  Respuesta: El número de relaciones de cointegración ($\Pi=\alpha\beta^\top$ con $r$ columnas); quedan $n-r$ tendencias comunes.
- **¿Cuándo se detiene la prueba secuencial de la traza?**
  Respuesta: En el primer $r$ cuya traza no supera el valor crítico: ese es el rango elegido.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es un VAR estructural y cómo se distingue del VAR reducido y de la ortogonalización por Cholesky?
   Pista: busca «structural VAR identification short-run restrictions».
2. ¿Qué son las restricciones de largo plazo de Blanchard y Quah para identificar choques?
   Pista: busca «Blanchard Quah long-run restrictions VAR».
3. ¿Cómo se prueba la causalidad de Granger con series integradas sin pasar por el VECM (método de Toda y Yamamoto)?
   Pista: busca «Toda Yamamoto Granger causality integrated».
4. ¿Cómo se construyen las bandas de confianza de una función de impulso-respuesta por *bootstrap*?
   Pista: busca «impulse response confidence bands bootstrap Runkle Kilian».
5. ¿Qué cinco casos de términos determinísticos distingue Johansen (constante o tendencia dentro y fuera de la relación)?
   Pista: busca «Johansen cointegration deterministic terms case 1 to 5».

## Para saber más

### Para saber más

- [Vector autoregression](https://en.wikipedia.org/wiki/Vector_autoregression) · el modelo, la estimación y las impulso-respuesta, en inglés
- [Granger causality](https://en.wikipedia.org/wiki/Granger_causality) · la definición y sus límites, en inglés
- [Johansen test](https://en.wikipedia.org/wiki/Johansen_test) · las pruebas de la traza y del máximo valor propio, en inglés
- [Vector autoregressions en statsmodels](https://www.statsmodels.org/stable/vector_ar.html) · VAR, test_causality, irf y fevd, la parte de Python de la práctica
- [coint_johansen en statsmodels](https://www.statsmodels.org/stable/generated/statsmodels.tsa.vector_ar.vecm.coint_johansen.html) · la función de la práctica, con det_order y k_ar_diff
- [El paquete urca](https://cran.r-project.org/web/packages/urca/index.html) · ca.jo y cajorls, la parte de R de la práctica
- [Econometrics with R](https://www.econometrics-with-r.org/) · libro de libre acceso con ejemplos de series de tiempo y VAR en R

---

# Datos de panel: efectos fijos y aleatorios

*El país tiene 24 provincias observadas durante 15 años (2010 a 2024), 360 observaciones, y en ocho de ellas hay un programa de promoción del café desde 2018. Cada provincia tiene su propia tradición cafetera, que no se mide y que va de la mano del ingreso (correlación 0,815): el modelo agrupado, que la ignora, da un efecto del programa de 0,486 kg por persona y un coeficiente del ingreso de 0,00098. Los efectos fijos, que usan solo lo que cambia dentro de cada provincia, dan 0,4025 y 0,00061: el programa se simuló con +0,40 y el ingreso con 0,0006. La prueba de Hausman (22,43 con 3 grados de libertad) confirma que los efectos aleatorios sesgan. Y los errores estándar agrupados por provincia duplican el del programa en el modelo agrupado, de 0,048 a 0,095.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-econometria/12-datos-de-panel.html.

El material de Matemática está en proceso de curado: puede tener errores.

Hasta aquí cada observación era un hogar o un trimestre. Un **panel** (*panel data*, *longitudinal data*) sigue a las mismas unidades a lo largo del tiempo: 24 provincias durante 15 años. Se pierde la independencia entre observaciones (los quince años de una provincia se parecen) y se gana algo valioso: comparar cada unidad **consigo misma**, lo que permite controlar todo lo que de ella no cambia, se haya medido o no. Se usan el modelo lineal y Frisch-Waugh-Lovell del [cap. 2](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html), los mínimos cuadrados generalizados del [cap. 4](https://aaramirez.github.io/mate-econometria/04-minimos-cuadrados-generalizados.html), la prueba de Hausman del [cap. 7](https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html) y los errores robustos de los [caps. 5](https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html) y [6](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html). Notación: $i=1,\dots,n$ es la unidad, $t=1,\dots,T$ el periodo y $N=nT$.

> **Imagínalo así.** Para saber si un tipo de zapato hace correr más rápido, se puede comparar a corredores distintos (pero unos son más veloces de nacimiento) o seguir al mismo corredor antes y después del cambio de zapato. Un panel es lo segundo: cada unidad es su propio control, y lo que no cambia en ella (su «velocidad de nacimiento») se borra de la comparación.

## Estructura de un panel y el modelo agrupado

Un panel es una matriz de unidades por periodos: cada fila es una provincia, cada columna un año, y cada celda es una observación $(y_{it},x_{it})$. Es **balanceado** (*balanced*) si todas las unidades se observan en todos los periodos, como aquí; si faltan celdas, es no balanceado (*unbalanced*).

*Diagrama: **El panel de las provincias.** Veinticuatro filas por quince columnas: 360 observaciones. Las celdas coloreadas son las que tienen el programa de promoción (ocho provincias desde 2018). Hay dos clases de variación: la de dentro de una provincia a lo largo de los años (*within*) y la de entre provincias en un mismo año (*between*).* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/12-datos-de-panel.html#12-diagrama-1))

El modelo más simple trata todas las observaciones como iguales: el **modelo agrupado** (*pooled model*),

$$
y_{it}=\beta_0+x_{it}^\top\beta+u_{it},\tag{12.1}
$$

estimado por **mínimos cuadrados ordinarios** (*ordinary least squares*, MCO). Con las provincias, $y_{it}$ es el consumo de café en kg por persona al año y $x_{it}$ reúne el ingreso, el precio y una ficticia del programa, más ficticias de año. El resultado es: ingreso $0{,}000980$ (e.e. $0{,}000018$), precio $-0{,}183$ ($0{,}031$) y programa $0{,}486$ ($0{,}048$). Parece preciso. Pero el modelo exige que $u_{it}$ no esté correlacionado con $x_{it}$ y que las observaciones sean independientes, y ninguna de las dos cosas es verdad aquí. Las secciones siguientes lo muestran.

## El efecto individual no observado

Cada provincia tiene algo propio que no se mide y que no cambia en 15 años: su tradición cafetera, su clima, su cultura de café. Se escribe como un número $\alpha_i$ por unidad y se separa del error: el **modelo de efecto no observado** (*unobserved effects model*) es

$$
y_{it}=x_{it}^\top\beta+\alpha_i+\varepsilon_{it},\qquad E[\varepsilon_{it}\mid x_{i1},\dots,x_{iT},\alpha_i]=0.\tag{12.2}
$$

Al modelo agrupado le toca el error compuesto $u_{it}=\alpha_i+\varepsilon_{it}$, que se repite igual en los $T$ años de la unidad. Si $\alpha_i$ no se relaciona con $x_{it}$, MCO sigue siendo consistente (con errores estándar mal calculados, sección 7). Si se relaciona, falla como cualquier variable omitida del [cap. 3](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html): MCO converge a $\beta+\operatorname{Cov}(x,\alpha)/\operatorname{Var}(x)$ en el caso de una variable. En las provincias, el efecto individual estimado se correlaciona $0{,}815$ con el ingreso medio: las provincias ricas son las de más tradición cafetera, y el modelo agrupado le atribuye al ingreso lo que es de la tradición. De ahí que su coeficiente ($0{,}00098$) sea el $60\,\%$ más alto que el de efectos fijos ($0{,}00061$).

*Diagrama: **Efecto individual e ingreso.** Cada punto es una provincia: ingreso medio contra efecto individual estimado (centrado). Correlación $0{,}815$: las que más ingreso tienen son las que más café consumen por tradición. Omitir el efecto es cargarlo al ingreso.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/12-datos-de-panel.html#12-diagrama-2))

> **Laboratorio interactivo: Cinco unidades con interceptos distintos: el modelo agrupado da la pendiente equivocada y los efectos fijos la corrigen**
>
> Cinco unidades con ocho periodos cada una y $y_{it}=1{,}00\,x_{it}+\alpha_i+\varepsilon_{it}$. Mueves la correlación entre el efecto de la unidad y su $x$ (negativa: las unidades de más intercepto tienen menos $x$), la dispersión de los interceptos y el ruido. Ves la recta agrupada (una para todos) y las rectas de efectos fijos (una por unidad, todas paralelas), con las pendientes estimadas. Antes de mirar, apuesta si la agrupada saldrá mayor, menor o igual a 1. ¿Con qué correlación el agrupado acierta? ¿Puede cambiar de signo?
>
> Datos simulados: yᵢₜ = 1,00·xᵢₜ + αᵢ + εᵢₜ, con cinco unidades y ocho periodos. Con correlación negativa, las unidades con mayor intercepto tienen menor x y la recta agrupada se aplana, incluso puede cambiar de signo. Los efectos fijos usan solo la variación dentro de cada unidad, así que recuperan 1,00 con cualquier correlación.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/12-datos-de-panel.html#12-lab-1

## Efectos fijos: la transformación intra-grupos y las primeras diferencias

Si $\alpha_i$ puede estar correlacionado con $x_{it}$, hay que eliminarlo. Hay tres caminos equivalentes.

**Primero, la transformación intra-grupos** (*within*): a cada variable se le resta la media de su unidad, $\bar y_i=T^{-1}\sum_ty_{it}$, y de igual modo $\bar x_i$ y $\bar\varepsilon_i$.

**Proposición 12.1** (la transformación intra-grupos elimina el efecto). En [(12.2)](https://aaramirez.github.io/mate-econometria/12-datos-de-panel.html#eq:eco12-efecto), con $\ddot y_{it}=y_{it}-\bar y_i$ y de igual modo $\ddot x_{it}$ y $\ddot\varepsilon_{it}$, se cumple $\ddot y_{it}=\ddot x_{it}^\top\beta+\ddot\varepsilon_{it}$. El estimador de MCO sobre los datos transformados es el **estimador de efectos fijos** (intra-grupos):

$$
\hat\beta_{EF}=\Bigl(\sum_{i,t}\ddot x_{it}\ddot x_{it}^\top\Bigr)^{-1}\sum_{i,t}\ddot x_{it}\ddot y_{it}.\tag{12.3}
$$

Es consistente aunque $\alpha_i$ esté correlacionado con $x_{it}$.

**Demostración · [Proposición 12.1](https://aaramirez.github.io/mate-econometria/12-datos-de-panel.html#eco12-within).** Promediando [(12.2)](https://aaramirez.github.io/mate-econometria/12-datos-de-panel.html#eq:eco12-efecto) sobre $t$: $\bar y_i=\bar x_i^\top\beta+\alpha_i+\bar\varepsilon_i$, porque $\alpha_i$ no depende de $t$ y su media es él mismo. Restando esa ecuación de la original, $y_{it}-\bar y_i=(x_{it}-\bar x_i)^\top\beta+(\alpha_i-\alpha_i)+(\varepsilon_{it}-\bar\varepsilon_i)$: el efecto se cancela. El regresor transformado $\ddot x_{it}$ depende de $x_{i1},\dots,x_{iT}$, y como $E[\varepsilon_{it}\mid x_{i\cdot},\alpha_i]=0$ para todo $t$, también $E[\ddot\varepsilon_{it}\mid x_{i\cdot}]=0$: los datos transformados cumplen la exogeneidad estricta y MCO es consistente. $\blacksquare$

∎

La contrapartida es que toda variable que **no cambia en el tiempo** dentro de la unidad ($\ddot x=0$) desaparece: su coeficiente no se estima. Aquí la región no podría entrar; en `wagepan`, la educación o la raza tampoco. Y los grados de libertad: se estiman $n$ medias, así que $\hat\sigma^2=\sum\hat{\ddot\varepsilon}^2/(N-n-k)$, no $N-k$.

*Diagrama: **Restar la media de la provincia.** Tres provincias en niveles (izquierda): cada una en su altura, que es su efecto. Menos la media propia (derecha): las tres quedan centradas en cero y solo queda lo que cambia en el tiempo.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/12-datos-de-panel.html#12-diagrama-3))

**Segundo, las ficticias por unidad.** Se puede dejar $\alpha_i$ en el modelo como un parámetro por unidad: agregar $n$ ficticias $d_{ij}=1$ si $i=j$. Es el estimador de **mínimos cuadrados con variables ficticias** (*least squares dummy variables*, LSDV).

**Teorema 12.2** (efectos fijos es MCO con ficticias por unidad). El coeficiente de $x$ en la regresión de $y$ sobre $x$ y las $n$ ficticias de unidad es exactamente $\hat\beta_{EF}$ de [(12.3)](https://aaramirez.github.io/mate-econometria/12-datos-de-panel.html#eq:eco12-ef). Los coeficientes de las ficticias son $\hat\alpha_i=\bar y_i-\bar x_i^\top\hat\beta_{EF}$.

**Demostración · [Teorema 12.2](https://aaramirez.github.io/mate-econometria/12-datos-de-panel.html#eco12-lsdv).** Por el teorema de Frisch-Waugh-Lovell del [cap. 2](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html), el coeficiente de $x$ en la regresión con las ficticias $D$ es el de la regresión de los residuos de $y$ sobre $D$ contra los residuos de $x$ sobre $D$. La proyección sobre $D$ asigna a cada observación la media de su unidad (porque $D$ genera las funciones constantes por unidad y el ajuste de mínimos cuadrados sobre una constante es la media), así que el residuo de $y$ es $y_{it}-\bar y_i=\ddot y_{it}$ y el de $x$ es $\ddot x_{it}$. Por tanto, el coeficiente es el de MCO sobre los datos transformados, que es [(12.3)](https://aaramirez.github.io/mate-econometria/12-datos-de-panel.html#eq:eco12-ef). Las condiciones normales de las ficticias dan $\sum_t(y_{it}-x_{it}^\top\hat\beta-\hat\alpha_i)=0$, es decir, $\hat\alpha_i=\bar y_i-\bar x_i^\top\hat\beta$. $\blacksquare$

∎

Con las provincias, las 24 ficticias dan el mismo $0{,}4025$ del programa y $0{,}000611$ del ingreso (la regresión con ficticias y la transformación coinciden en seis decimales). La ficticia por unidad es la ruta que se enseña; la transformación es la que se usa, porque evita invertir una matriz de $n+k$ columnas.

**Tercero, las primeras diferencias** (*first differences*): se resta el periodo anterior, $\Delta y_{it}=y_{it}-y_{i,t-1}$. Como $\alpha_i-\alpha_i=0$, $\Delta y_{it}=\Delta x_{it}^\top\beta+\Delta\varepsilon_{it}$ y se aplica MCO.

**Proposición 12.3** (con T = 2 las primeras diferencias son los efectos fijos). Si $T=2$, los estimadores de primeras diferencias y de efectos fijos coinciden.

**Demostración · [Proposición 12.3](https://aaramirez.github.io/mate-econometria/12-datos-de-panel.html#eco12-fd).** Con $T=2$, $\bar y_i=(y_{i1}+y_{i2})/2$ y por tanto $\ddot y_{i2}=y_{i2}-\bar y_i=\tfrac12\Delta y_{i2}$ y $\ddot y_{i1}=-\tfrac12\Delta y_{i2}$. Lo mismo para $x$. Entonces $\sum_t\ddot x_{it}\ddot x_{it}^\top=2\cdot\tfrac14\Delta x_{i2}\Delta x_{i2}^\top=\tfrac12\Delta x_{i2}\Delta x_{i2}^\top$ y $\sum_t\ddot x_{it}\ddot y_{it}=\tfrac12\Delta x_{i2}\Delta y_{i2}$. En [(12.3)](https://aaramirez.github.io/mate-econometria/12-datos-de-panel.html#eq:eco12-ef), el factor $\tfrac12$ aparece arriba y abajo y se cancela: queda MCO sobre las diferencias. $\blacksquare$

∎

Con las provincias solo en 2017 y 2018 los dos coinciden a seis decimales: $0{,}463$ para el programa. Con $T>2$ se separan: $0{,}4025$ (efectos fijos) y $0{,}401$ (primeras diferencias), pero el error estándar de primeras diferencias es el doble ($0{,}075$ contra $0{,}036$): diferenciar tira información cuando los errores no están autocorrelacionados, y la conserva cuando son un paseo al azar. Con los cuatro estimadores:

*Diagrama: **Cuatro estimadores, dos coeficientes.** Con el ingreso, el agrupado da $0{,}00098$, los de efectos fijos y de primeras diferencias $0{,}00061$, y los aleatorios quedan en medio ($0{,}00077$). Con el programa, el agrupado sobreestima ($0{,}486$) y los demás rondan el verdadero $0{,}40$. La barra es $\pm2$ errores estándar.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/12-datos-de-panel.html#12-diagrama-4))

> **Laboratorio interactivo: Aplica la transformación intra-grupos y las primeras diferencias y mira desaparecer los interceptos de cada unidad**
>
> Las mismas cinco unidades. Con un deslizador eliges qué fracción $\lambda$ de la media de la unidad se resta ($\lambda=1$ es la transformación intra-grupos) o pasas a las primeras diferencias. La gráfica mueve las nubes hasta alinearlas y las barras muestran el intercepto de cada unidad antes y después. Antes de restar la media completa, apuesta qué pendiente dará MCO. ¿Qué intercepto queda con $\lambda=1$? ¿Y con $\lambda=0{,}5$?
>
> Cada punto es una observación de una de cinco unidades con efecto distinto: yᵢₜ = 1,00·xᵢₜ + αᵢ + εᵢₜ. Al restar λ veces la media de la unidad, los interceptos se multiplican por 1 − λ; con λ = 1 (dentro) desaparecen. Las primeras diferencias también los borran, con una observación menos por unidad.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/12-datos-de-panel.html#12-lab-2

## Efectos aleatorios como mínimos cuadrados generalizados

Si se cree que $\alpha_i$ **no** está correlacionado con $x_{it}$ (las provincias se eligieron al azar de una población de provincias), conviene tratarlo como un error más, de varianza $\sigma_\alpha^2$, y usar la información de la variación entre unidades que los efectos fijos tiran. Es el **modelo de efectos aleatorios** (*random effects*): $\alpha_i\sim(0,\sigma_\alpha^2)$ independiente de $x$ y de $\varepsilon_{it}\sim(0,\sigma_u^2)$ (aquí $\sigma_u^2$ es la varianza idiosincrática). El error compuesto $v_{it}=\alpha_i+\varepsilon_{it}$ tiene estructura de **equicorrelación** dentro de la unidad. La corrección que resulta no resta la media completa de la unidad, como los efectos fijos, sino una fracción $\theta$ de ella: la **cuasi-media** (*quasi-demeaning*, resta parcial de la media de la unidad).

**Proposición 12.4** (efectos aleatorios son mínimos cuadrados generalizados con la cuasi-media). Apilando los $T$ periodos de la unidad $i$, $\operatorname{Var}(v_i)=\Omega=\sigma_u^2I_T+\sigma_\alpha^2\mathbf 1\mathbf 1^\top$, con inversa raíz

$$
\Omega^{-1/2}=\frac1{\sigma_u}\Bigl(I_T-\theta\,\tfrac1T\mathbf 1\mathbf 1^\top\Bigr),\qquad
\theta=1-\sqrt{\frac{\sigma_u^2}{\sigma_u^2+T\sigma_\alpha^2}}.\tag{12.4}
$$

El estimador de **mínimos cuadrados generalizados** (*generalized least squares*, MCG) es MCO sobre los datos **cuasi-centrados**: $y_{it}-\theta\bar y_i$ contra $x_{it}-\theta\bar x_i$ (con la constante transformada también).

**Demostración · [Proposición 12.4](https://aaramirez.github.io/mate-econometria/12-datos-de-panel.html#eco12-re).** Sea $J=\tfrac1T\mathbf 1\mathbf 1^\top$, la proyección sobre las constantes: $J^2=J$, y $I-J$ es la proyección sobre su complemento, con $J(I-J)=0$. Como $\mathbf 1\mathbf 1^\top=TJ$, $\Omega=\sigma_u^2I+T\sigma_\alpha^2J=\sigma_u^2(I-J)+(\sigma_u^2+T\sigma_\alpha^2)J$. Esa es la descomposición espectral: autovalor $\sigma_u^2$ en $\operatorname{col}(I-J)$ y $\lambda_1=\sigma_u^2+T\sigma_\alpha^2$ en $\operatorname{col}(J)$. Por eso $\Omega^{-1/2}=\sigma_u^{-1}(I-J)+\lambda_1^{-1/2}J=\sigma_u^{-1}\bigl[I-J+\sqrt{\sigma_u^2/\lambda_1}\,J\bigr]=\sigma_u^{-1}\bigl[I-\theta J\bigr]$ con $\theta=1-\sqrt{\sigma_u^2/\lambda_1}$. El MCG con matriz $\Omega$ es MCO tras multiplicar por $\Omega^{-1/2}$ ([cap. 4](https://aaramirez.github.io/mate-econometria/04-minimos-cuadrados-generalizados.html)), y $\sigma_u^{-1}$ es un factor común que no cambia los coeficientes. Aplicar $I-\theta J$ a un vector resta $\theta$ veces su media: $y_{it}-\theta\bar y_i$. $\blacksquare$

∎

Es una interpolación. Con $\theta=0$ (sin efecto, $\sigma_\alpha^2=0$), MCG es el agrupado. Con $\theta=1$ ($T\sigma_\alpha^2\to\infty$, el efecto domina) es el estimador intra-grupos. En medio, aprovecha las dos variaciones, la de dentro y la de entre, con pesos óptimos. En la práctica $\sigma_u^2$ y $\sigma_\alpha^2$ se estiman (en dos pasos: MCG factible): $\hat\sigma_u^2$ con los residuos intra-grupos y $\hat\sigma_\alpha^2$ con los de la regresión sobre las medias de cada unidad (estimador de Swamy-Arora). Con las provincias, $\hat\sigma_u^2=0{,}0246$, $\hat\sigma_\alpha^2=0{,}0616$ y $T=15$: $\hat\theta=1-\sqrt{0{,}0246/(0{,}0246+15\cdot0{,}0616)}=0{,}839$. El estimador es casi el de efectos fijos, pero no igual: $0{,}425$ y $0{,}000774$ contra $0{,}4025$ y $0{,}000611$.

*Diagrama: **La cuasi-media θ.** Crece con el número de periodos $T$ y con la varianza del efecto. Con las provincias ($T=15$) vale $0{,}839$: se resta el $84\,\%$ de la media de cada provincia. A la derecha, la escala entre el modelo agrupado y los efectos fijos.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/12-datos-de-panel.html#12-diagrama-5))

La misma idea, con el nombre de **encogimiento** (*shrinkage*), es el **mejor predictor lineal insesgado** (*best linear unbiased predictor*, BLUP) y la **máxima verosimilitud restringida** (*restricted maximum likelihood*, REML) de los modelos mixtos; se desarrollan en [Modelos lineales, cap. 12](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html), y los modelos jerárquicos bayesianos son la misma estructura con una distribución a priori sobre $\alpha_i$ ([Estadística bayesiana, cap. 11](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html)).

## La prueba de Hausman para elegir entre ambos

¿Efectos fijos o aleatorios? Si $\alpha_i$ no se correlaciona con $x$, los dos son consistentes y los aleatorios son más eficientes. Si se correlaciona, solo los fijos son consistentes. La **prueba de Hausman** (*Hausman test*), la misma del [cap. 7](https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html), compara los dos estimadores.

**Proposición 12.5** (prueba de Hausman en panel (se enuncia)). Sea $d=\hat\beta_{EF}-\hat\beta_{EA}$ el vector de diferencias de los coeficientes que varían en el tiempo. Bajo $H_0$: «$\alpha_i$ no está correlacionado con $x_{it}$», ambos son consistentes y $\operatorname{Var}(d)=\operatorname{Var}(\hat\beta_{EF})-\operatorname{Var}(\hat\beta_{EA})$, porque los aleatorios son eficientes. Entonces

$$
H=d^\top\bigl[\widehat{\operatorname{Var}}(\hat\beta_{EF})-\widehat{\operatorname{Var}}(\hat\beta_{EA})\bigr]^{-1}d\ \xrightarrow{d}\ \chi^2_k,\tag{12.5}
$$

con $k$ el número de coeficientes comparados.

La razón de que la varianza de la diferencia sea la diferencia de varianzas es el mismo argumento de eficiencia del [cap. 7](https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html): $\operatorname{Cov}(\hat\beta_{EF},\hat\beta_{EA})=\operatorname{Var}(\hat\beta_{EA})$ si $\hat\beta_{EA}$ alcanza la cota. No se repite la demostración. Con las provincias se comparan los tres coeficientes: ingreso, precio y programa ($d=-0{,}000163;\ 0{,}014;\ -0{,}022$, fijos menos aleatorios). El resultado es $H=22{,}43$ con 3 grados de libertad, contra $7{,}81$ del 5 %, con $p=5\cdot10^{-5}$: se rechaza y se eligen los **efectos fijos**, coherente con la correlación de $0{,}815$ entre el efecto y el ingreso.

*Diagrama: **Hausman de las provincias.** El estadístico $22{,}43$ cae muy a la derecha del valor crítico $7{,}81$ de la $\chi^2_3$. A la derecha, las tres diferencias de coeficientes entre efectos fijos y aleatorios.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/12-datos-de-panel.html#12-diagrama-6))

*Diagrama: **Qué estimador usar.** El árbol del panel: sin efecto individual, el agrupado; con efecto, Hausman decide entre fijos (si se rechaza) y aleatorios (si no); los errores estándar se agrupan por unidad en todos los casos. Las provincias terminan en efectos fijos.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/12-datos-de-panel.html#12-diagrama-7))

> **Laboratorio interactivo: Hausman en panel: correlaciona el efecto individual con el regresor y mira separarse los efectos fijos y los aleatorios**
>
> Simula 200 paneles de $n$ unidades y $T$ periodos con $y_{it}=0{,}5\,x_{it}+\alpha_i+\varepsilon_{it}$ y una correlación que eliges entre $\alpha_i$ y el promedio de $x$ de la unidad. Dibuja los histogramas de las pendientes de efectos fijos y de efectos aleatorios y mide el porcentaje de veces que Hausman rechaza. Antes de subir la correlación, apuesta qué le pasa a los aleatorios. Otro botón corre el panel real de las provincias. ¿Con correlación cero rechaza el 5 %? ¿Cuánto más precisos son los aleatorios cuando valen?
>
> Simulación: yᵢₜ = 0,50·xᵢₜ + αᵢ + εᵢₜ, con 200 paneles por configuración (semilla 2026). Si el efecto αᵢ no tiene relación con x, los dos estimadores son consistentes y los aleatorios son más precisos; si se correlaciona, los aleatorios quedan sesgados y los fijos no. La prueba de Hausman compara los dos con H = d′[Var(FE) − Var(RE)]⁻¹d y rechaza cuando la diferencia es más grande de lo que el azar permite.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/12-datos-de-panel.html#12-lab-3

## Diferencias en diferencias

El panel permite estimar el efecto de una política cuando una parte de las unidades la recibe y otra no. Con la **diferencia en diferencias** (*difference in differences*, DiD) se comparan los *cambios* de los dos grupos entre un periodo antes y uno después.

Hay dos grupos (control $T_i=0$, tratadas $T_i=1$) y dos periodos ($D_t=0$ antes, $D_t=1$ después). Se estima por MCO

$$
y_{it}=\beta_0+\beta_1T_i+\beta_2D_t+\beta_3\,T_iD_t+\varepsilon_{it}.\tag{12.6}
$$

**Proposición 12.6** (la interacción es la diferencia en diferencias). En la regresión [(12.6)](https://aaramirez.github.io/mate-econometria/12-datos-de-panel.html#eq:eco12-did), el coeficiente $\hat\beta_3$ es igual a $(\bar y_{1,1}-\bar y_{1,0})-(\bar y_{0,1}-\bar y_{0,0})$, donde $\bar y_{g,d}$ es la media de las observaciones del grupo $g$ en el periodo $d$.

**Demostración · [Proposición 12.6](https://aaramirez.github.io/mate-econometria/12-datos-de-panel.html#eco12-did).** Las cuatro celdas $(g,d)$ son las únicas combinaciones de las ficticias, y el modelo tiene cuatro parámetros: está **saturado** (*saturated*: tantos parámetros como celdas), y en un modelo saturado MCO ajusta exactamente la media de cada celda. Por tanto $\hat\beta_0=\bar y_{0,0}$, $\hat\beta_0+\hat\beta_1=\bar y_{1,0}$, $\hat\beta_0+\hat\beta_2=\bar y_{0,1}$ y $\hat\beta_0+\hat\beta_1+\hat\beta_2+\hat\beta_3=\bar y_{1,1}$. Restando, $\hat\beta_1=\bar y_{1,0}-\bar y_{0,0}$ (la brecha previa) y $\hat\beta_2=\bar y_{0,1}-\bar y_{0,0}$ (el cambio del control), y $\hat\beta_3=\bar y_{1,1}-\bar y_{0,1}-\bar y_{1,0}+\bar y_{0,0}=(\bar y_{1,1}-\bar y_{1,0})-(\bar y_{0,1}-\bar y_{0,0})$. $\blacksquare$

∎

Si el supuesto de **tendencias paralelas** (*parallel trends*) se cumple (sin el tratamiento, las tratadas habrían cambiado lo mismo que el control), $\hat\beta_3$ estima el efecto sobre las tratadas. Si no, lo toma por efecto: el sesgo es la diferencia de tendencias. Con las provincias, «después» es $\text{año}\ge2018$. Las medias son $2{,}9397$ y $3{,}3003$ (control antes y después) y $2{,}6324$ y $3{,}3076$ (tratadas), y el resultado es $(3{,}3076-2{,}6324)-(3{,}3003-2{,}9397)=0{,}6753-0{,}3607=\mathbf{0{,}315}$, con error estándar agrupado de $0{,}083$. El efecto verdadero es $0{,}40$: la estimación sale baja porque las tratadas, que tienen menos ingreso, subían más despacio antes del programa ($0{,}017$ kg por año contra $0{,}042$) y porque la comparación simple no controla el ingreso ni el precio. Con efectos fijos por provincia, ficticias de año y los controles, el estimador da $0{,}4025$.

*Diagrama: **Tendencias de las provincias.** Consumo medio por año de las de control y las tratadas; a partir de 2018 las tratadas saltan y alcanzan al control. La línea de rayas es lo que habrían hecho sin programa; la brecha, el efecto.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/12-datos-de-panel.html#12-diagrama-8))

*Diagrama: **El cuadro de dos por dos.** Las cuatro medias, los dos cambios y su diferencia, $0{,}315$: el coeficiente de la interacción.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/12-datos-de-panel.html#12-diagrama-9))

> **Laboratorio interactivo: Mueve el efecto del tratamiento y la tendencia común, y luego rompe las tendencias paralelas y mira sesgarse el estimador**
>
> Veinte unidades, diez tratadas, doce periodos y tratamiento desde el 7. Mueves el efecto verdadero, la tendencia común (que el control resta) y una pendiente extra de las tratadas (la violación). Ves las medias, la línea contrafactual, la diferencia en diferencias y su sesgo. Antes de mover la pendiente extra, apuesta si el estimador queda encima o debajo. Un botón carga las provincias reales. ¿Qué tendencia común no altera el estimador? ¿Cuánto sesga una pendiente extra de 0,1?
>
> Simulación: veinte unidades, diez tratadas, doce periodos y tratamiento desde el periodo 7. yᵢₜ = αᵢ + tendencia·t + extra·t·(tratada) + efecto·(tratada × después) + ε. La diferencia en diferencias es el coeficiente de la interacción en una regresión con errores agrupados por unidad. Si la pendiente extra no es cero, se viola la tendencia paralela y el estimador se sesga en extra × (distancia entre los promedios de los periodos de después y de antes).
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/12-datos-de-panel.html#12-lab-4

## Errores estándar agrupados

Los quince años de una provincia comparten el efecto $\alpha_i$ y un error autocorrelacionado: no son 15 observaciones independientes. MCO, que supone independencia, calcula errores estándar demasiado chicos. El caso más simple lo calcula a mano el **factor de Moulton**.

**Proposición 12.7** (el factor de Moulton). Sea $y_{ig}=\beta_0+\beta_1x_g+\varepsilon_{ig}$ con $G$ grupos de $m$ observaciones, un regresor que **solo cambia entre grupos**, y errores con $\operatorname{Var}(\varepsilon_{ig})=\sigma^2$ y correlación $\rho$ dentro del grupo (y cero entre grupos). La varianza correcta de la pendiente de MCO es $1+(m-1)\rho$ veces la que calcula el programa bajo independencia.

**Demostración · [Proposición 12.7](https://aaramirez.github.io/mate-econometria/12-datos-de-panel.html#eco12-moulton).** Sea $\tilde x_g=x_g-\bar x$. Como $x$ es constante en el grupo, el estimador es $\hat\beta_1=\beta_1+\dfrac{\sum_g\tilde x_g\sum_i\varepsilon_{ig}}{m\sum_g\tilde x_g^2}$. Con $\sum_i\varepsilon_{ig}$ independiente entre grupos y de varianza $m\sigma^2+m(m-1)\rho\sigma^2=m\sigma^2[1+(m-1)\rho]$,

$$
\operatorname{Var}(\hat\beta_1)=\frac{\sum_g\tilde x_g^2\;m\sigma^2[1+(m-1)\rho]}{m^2\bigl(\sum_g\tilde x_g^2\bigr)^2}=\frac{\sigma^2[1+(m-1)\rho]}{m\sum_g\tilde x_g^2}.
$$

El programa, suponiendo independencia, calcula $\sigma^2/\sum_{g,i}\tilde x_g^2=\sigma^2/(m\sum_g\tilde x_g^2)$. El cociente es $1+(m-1)\rho$. $\blacksquare$

∎

Con $m=15$ años y $\rho=0{,}1$, el factor es $2{,}4$ (el error estándar ingenuo se queda corto en $\sqrt{2{,}4}=1{,}55$ veces); con $\rho=0{,}5$, $8$ ($2{,}8$ veces). Con la correlación de los residuos de las provincias ($\hat\rho=0{,}66$), $10{,}24$, o $3{,}2$ veces. El factor exacto exige un regresor constante en el grupo. El programa cambia en 2018, así que el cociente real es menor: el error estándar del programa pasa de $0{,}048$ a $0{,}095$, un factor de $1{,}99$. El del ingreso, de $0{,}000018$ a $0{,}000074$, de $4{,}1$.

La solución general es el estimador **agrupado** (*cluster-robust*), que no supone nada sobre la correlación dentro de la unidad y deja la covarianza libre entre unidades independientes. Su matriz «sándwich» es

$$
\widehat V=(X^\top X)^{-1}\Bigl(\sum_{g=1}^{G}X_g^\top\hat e_g\hat e_g^\top X_g\Bigr)(X^\top X)^{-1},\tag{12.7}
$$

con $X_g$ las filas de la unidad $g$ y $\hat e_g$ sus residuos, la misma idea que los errores robustos del [cap. 5](https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html) con bloques en lugar de observaciones, y con una corrección por muestras chicas (aquí $N/(N-k)$). Funciona bien con muchos grupos; con menos de 30 a 50 los errores quedan chicos y se usan correcciones. Con efectos fijos también se agrupa: el error estándar del programa es $0{,}036$ ingenuo y $0{,}045$ agrupado, y el del ingreso pasa de $0{,}000052$ a $0{,}000094$ (casi el doble). Quitar el efecto individual reduce el problema, no lo borra: los $\varepsilon_{it}$ de cada provincia tienen autocorrelación de $0{,}6$.

*Diagrama: **Moulton y los errores agrupados.** A la izquierda, cuánto se queda corto el error estándar ingenuo según el tamaño del grupo $m$ y la correlación $\rho$. A la derecha, el error estándar del programa, ingenuo y agrupado, en el modelo agrupado y en efectos fijos.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/12-datos-de-panel.html#12-diagrama-10))

> **Laboratorio interactivo: Sube la correlación dentro del grupo y mira cuánto se queda corto el error estándar ingenuo**
>
> Simula grupos con regresor constante en el grupo (o que cambia dentro) y correlación $\rho$ que eliges, 150 muestras por cada punto de la curva. Compara la desviación típica real de la pendiente con el error estándar ingenuo y con el agrupado, y la cobertura del intervalo del 95 %. Antes de simular, apuesta cuánto cubre el ingenuo con $\rho=0{,}5$. Un botón corre las provincias reales. ¿Con qué $\rho$ el ingenuo mide la mitad del verdadero? ¿Y si el regresor cambia dentro del grupo?
>
> Simulación: yᵢⱼ = 0 · xᵢⱼ + √ρ·cᵢ + √(1−ρ)·εᵢⱼ, con cᵢ y εᵢⱼ normales. Con 150 muestras por cada punto de la curva y los mismos números aleatorios, comparamos el error estándar que da MCO con el agrupado por grupo y la desviación típica real de la pendiente estimada. El factor de Moulton 1 + (m − 1)ρ es la razón entre la varianza correcta y la ingenua cuando x es constante en el grupo; si x cambia dentro del grupo, el problema existe pero es menor.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/12-datos-de-panel.html#12-lab-5

> **En la práctica.** **Dónde se usan los paneles.** Los estudios de políticas públicas (salarios mínimos, impuestos, programas de salud) se evalúan con diferencias en diferencias y efectos fijos por región y año; las empresas de consumo comparan tiendas o sucursales a lo largo del tiempo para aislar el efecto de una promoción; los bancos siguen carteras de clientes. En Python se usa `linearmodels.panel` (`PanelOLS`, `RandomEffects`, `FirstDifferenceOLS`, con `cov_type="clustered"`); en R, `plm` y `fixest`; en Stata, `xtreg`, `xtreg, fe` y `vce(cluster id)`. La regla que más se olvida: agrupar siempre los errores estándar por la unidad con que se asignó el tratamiento.

### Práctica (en la terminal): Efectos fijos, aleatorios y Hausman con `linearmodels.panel` sobre el panel de salarios `wagepan`

Vas a estimar el modelo de salarios de 545 hombres durante 8 años (1980 a 1987) con el modelo agrupado, efectos fijos y aleatorios, a leer la prueba de Hausman, a comparar el error estándar ingenuo con el agrupado y a repetir el efecto del programa de las provincias del curso. Trabaja en la carpeta `econometria` del [cap. 1](https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html), con el entorno activado.

```
# Windows
cd $HOME\econometria
.venv\Scripts\activate
curl.exe -O https://aaramirez.github.io/mate-econometria/datos/eco.py

# macOS y Linux
cd ~/econometria
source .venv/bin/activate
curl -O https://aaramirez.github.io/mate-econometria/datos/eco.py
```

1. Guarda este programa como `panel_wagepan.py`:

```
"""Cap. 12: datos de panel con linearmodels sobre wagepan (paquete wooldridge): agrupado, efectos fijos, aleatorios, Hausman y e.e. agrupados.
Uso: python panel_wagepan.py   (en la carpeta econometria, con el entorno activado; escribe panel_wagepan.png)"""
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import stats
from wooldridge import data
from linearmodels.panel import PooledOLS, PanelOLS, RandomEffects, FirstDifferenceOLS

from eco import provincias

warnings.filterwarnings("ignore")

w = data("wagepan")                       # 545 hombres seguidos de 1980 a 1987
print("columnas:", list(w.columns[:12]), "...", " filas:", len(w), " personas:", w.nr.nunique(), " años:", w.year.nunique())
P = w.set_index(["nr", "year"])
anio = pd.get_dummies(P.index.get_level_values("year"), prefix="d", drop_first=True).astype(float)
anio.index = P.index
vars_t = ["expersq", "married", "union"]  # varían en el tiempo (exper se pierde: es colineal con los años)
X = pd.concat([P[["educ", "black", "hisp"] + vars_t], anio], axis=1)
y = P.lwage

agr = PooledOLS(y, X.assign(const=1.0)).fit(cov_type="clustered", cluster_entity=True)
ea = RandomEffects(y, X.assign(const=1.0)).fit(cov_type="clustered", cluster_entity=True)
ef = PanelOLS(y, X[vars_t + list(anio.columns)], entity_effects=True).fit(cov_type="clustered", cluster_entity=True)
ef_ing = PanelOLS(y, X[vars_t + list(anio.columns)], entity_effects=True).fit()   # e.e. ingenuos, para comparar
print("\n== coeficientes (e.e. agrupados por persona) ==")
tab = pd.DataFrame({"agrupado": agr.params[vars_t + ["educ"]], "aleatorios": ea.params[vars_t + ["educ"]], "fijos": ef.params.reindex(vars_t + ["educ"])})
print(tab.round(4).to_string())
print("\ne.e. de 'union': agrupado %.4f | aleatorios %.4f | fijos agrupados %.4f | fijos ingenuos %.4f" % (
    agr.std_errors["union"], ea.std_errors["union"], ef.std_errors["union"], ef_ing.std_errors["union"]))
print("theta medio de los aleatorios: %.3f; varianzas: efecto %.4f, idiosincrática %.4f" % (
    float(np.mean(ea.theta.values)), ea.variance_decomposition["Effects"], ea.variance_decomposition["Residual"]))

# Hausman sobre los coeficientes que varían en el tiempo, con e.e. ingenuos en los dos
ea0 = RandomEffects(y, X.assign(const=1.0)).fit()
d = (ef_ing.params[vars_t] - ea0.params[vars_t]).values
V = (ef_ing.cov.loc[vars_t, vars_t] - ea0.cov.loc[vars_t, vars_t]).values
H = float(d @ np.linalg.inv(V) @ d)
print("\nHausman (expersq, married, union): H = %.2f con 3 gl, p = %.4f" % (H, 1 - stats.chi2.cdf(H, 3)))

# primeras diferencias
pd_ = FirstDifferenceOLS(y, X[vars_t + list(anio.columns)]).fit(cov_type="clustered", cluster_entity=True)
print("primeras diferencias: married %.4f, union %.4f" % (pd_.params["married"], pd_.params["union"]))

# lo mismo con las provincias del curso: el efecto del programa
pv = provincias().set_index(["provincia", "anio"])
Xp = pd.concat([pv[["ingreso", "precio", "programa"]], pd.get_dummies(pv.index.get_level_values("anio"), prefix="a", drop_first=True).astype(float).set_index(pv.index)], axis=1)
fp = PanelOLS(pv.consumo, Xp, entity_effects=True).fit(cov_type="clustered", cluster_entity=True)
print("\nprovincias, efectos fijos: programa %.4f (e.e. agrupado %.4f)" % (fp.params["programa"], fp.std_errors["programa"]))

fig, ax = plt.subplots(1, 2, figsize=(11, 4))
nombres = ["agrupado", "aleatorios", "fijos"]
for a, var, tit in zip(ax, ["union", "married"], ["pertenecer a un sindicato", "estar casado"]):
    for k, (est, c) in enumerate(zip([agr, ea, ef], ["#2b4fd8", "#7a3fc4", "#14835f"])):
        a.errorbar(est.params[var], k, xerr=1.96 * est.std_errors[var], fmt="o", color=c, capsize=4)
    a.set_yticks(range(3), nombres)
    a.axvline(0, c="gray", lw=0.8)
    a.set_title("efecto de " + tit + " en log(salario)")
plt.tight_layout()
plt.savefig("panel_wagepan.png", dpi=120)
plt.show()
```

2. Córrelo:

```
python panel_wagepan.py
```

**Qué observar:** que `wagepan` trae 4 360 filas, 545 personas y 8 años. Que el efecto de pertenecer a un sindicato cae de $0{,}189$ (agrupado) a $0{,}110$ (aleatorios) y a $0{,}080$ (fijos), y el de estar casado de $0{,}117$ a $0{,}077$ y a $0{,}047$: el modelo agrupado mezcla el efecto con las características fijas de quien se casa o se sindicaliza. Que los efectos fijos no estiman la educación (no cambia en el tiempo) y los aleatorios sí ($0{,}0635$). Que el error estándar de `union` con efectos fijos pasa de $0{,}0193$ (ingenuo) a $0{,}0227$ (agrupado por persona). Que $\hat\theta=0{,}643$ y que Hausman da $H=75{,}3$ con 3 grados de libertad: se rechaza, se eligen los fijos. Que primeras diferencias da $0{,}038$ y $0{,}041$ para casado y sindicato, parecidos a los fijos pero distintos con $T=8$. Y, al final, que las provincias dan $0{,}4025$ para el programa con error estándar agrupado de $0{,}045$, como en el texto. Si `plt.show()` no abre ventana, mira `panel_wagepan.png`.

## Ejercicios

**Ejercicio 12.1** ★☆☆. Dos unidades con dos periodos: $A$ con $(x,y)=(1,3)$ y $(3,7)$ y $B$ con $(2,10)$ y $(4,14)$. Calcula la pendiente agrupada (MCO sobre las cuatro observaciones), la de efectos fijos y la de primeras diferencias.

**Pista.** Para efectos fijos resta a cada $x$ y a cada $y$ la media de su unidad. Con $T=2$, las diferencias dan lo mismo.

**Solución.** Agrupada: $\bar x=2{,}5$, $\bar y=8{,}5$, $S_{xy}=15$, $S_{xx}=5$: pendiente $3$. Efectos fijos: en $A$, $\ddot x=(-1,1)$ y $\ddot y=(-2,2)$, igual en $B$: pendiente $2$. Diferencias: $(\Delta x,\Delta y)=(2,4)$ en las dos: $2$. La agrupada sube a 3 porque $B$ está más arriba y a la derecha: mezcla el efecto de la unidad con la pendiente.

**Ejercicio 12.2** ★☆☆. Con $\hat\sigma_u^2=0{,}0246$ y $\hat\sigma_\alpha^2=0{,}0616$, calcula $\theta$ con $T=1$, $T=4$ y $T=15$. ¿Qué pasa con $T=1$ y con $T\to\infty$?

**Pista.** $\theta=1-\sqrt{\sigma_u^2/(\sigma_u^2+T\sigma_\alpha^2)}$.

**Solución.** $T=1$: $1-\sqrt{0{,}0246/0{,}0862}=0{,}466$; $T=4$: $1-\sqrt{0{,}0246/0{,}2710}=0{,}699$; $T=15$: $0{,}839$. Con $T=1$ no se puede restar la media de la unidad (es el dato mismo): $\theta$ ya no tiene sentido como transformación y los datos son un corte transversal. Con $T\to\infty$, $\theta\to1$: efectos aleatorios y efectos fijos coinciden.

**Ejercicio 12.3** ★★☆. El consumo medio de las provincias de control pasó de $10$ a $12$ y el de las tratadas de $8$ a $13$. Calcula la diferencia en diferencias. Si las tratadas ya subían $1$ por periodo más que el control antes del programa, y los promedios de «después» y de «antes» distan 4 periodos, ¿cuál es el efecto verdadero?

**Pista.** El sesgo es la pendiente extra por la distancia entre los promedios de los dos periodos.

**Solución.** $(13-8)-(12-10)=5-2=3$. Con una pendiente extra de $1$ por periodo y 4 periodos de distancia, el sesgo es $1\cdot4=4$: el efecto verdadero sería $3-4=-1$. Es decir, bajo tendencias no paralelas el estimador mide algo distinto y puede hasta cambiar de signo.

**Ejercicio 12.4** ★★☆. Con $m=15$ observaciones por grupo, calcula el factor de Moulton $1+(m-1)\rho$ y su raíz para $\rho=0{,}1$, $0{,}3$ y $0{,}66$. Si el error estándar ingenuo del programa es $0{,}048$, ¿qué tendría que valer el correcto para un regresor constante en el grupo?

**Pista.** La raíz del factor multiplica el error estándar ingenuo.

**Solución.** $\rho=0{,}1$: $2{,}4$ y $1{,}55$; $\rho=0{,}3$: $5{,}2$ y $2{,}28$; $\rho=0{,}66$: $10{,}24$ y $3{,}20$. Con $\rho=0{,}66$, $0{,}048\cdot3{,}2=0{,}154$. El real es $0{,}095$ (factor $1{,}99$) porque el programa cambia en el tiempo: el factor es una cota superior para regresores que varían dentro de la unidad.

**Ejercicio 12.5** ★★☆. Demuestra que la matriz $I-J$ con $J=\tfrac1T\mathbf 1\mathbf 1^\top$ es simétrica e idempotente y que su rango es $T-1$. ¿Qué dice eso de los grados de libertad de la regresión intra-grupos?

**Pista.** $J^2=J$. El rango de una idempotente es su traza.

**Solución.** $J^\top=J$ y $J^2=\tfrac1{T^2}\mathbf 1(\mathbf 1^\top\mathbf 1)\mathbf 1^\top=\tfrac1T\mathbf 1\mathbf 1^\top=J$. Entonces $(I-J)^2=I-2J+J^2=I-J$. La traza es $T-1$ (la de $J$ es $1$), y para una idempotente rango es traza. Cada unidad aporta $T-1$ observaciones independientes tras restar la media; con $n$ unidades, $n(T-1)=N-n$, menos los $k$ coeficientes: $N-n-k$ grados de libertad.

**Ejercicio 12.6** ★★★. Demuestra que $\Omega=\sigma_u^2I_T+\sigma_\alpha^2\mathbf 1\mathbf 1^\top$ tiene correlación $\rho=\sigma_\alpha^2/(\sigma_\alpha^2+\sigma_u^2)$ entre dos periodos cualesquiera de la unidad. Con los valores de las provincias, ¿cuánto vale? ¿Se parece a la intraclase de los residuos del modelo agrupado ($0{,}66$)?

**Pista.** La diagonal es $\sigma_u^2+\sigma_\alpha^2$ y los demás elementos valen $\sigma_\alpha^2$.

**Solución.** Los elementos de la diagonal son $\sigma_u^2+\sigma_\alpha^2$ y los demás $\sigma_\alpha^2$, así que la correlación es $\sigma_\alpha^2/(\sigma_\alpha^2+\sigma_u^2)$. Con $0{,}0616$ y $0{,}0246$: $0{,}0616/0{,}0862=0{,}714$. Es mayor que $0{,}66$ porque aquel mide la correlación de los residuos del modelo agrupado, que ya absorbieron parte del efecto en los coeficientes, y este es la correlación del error compuesto del modelo de efectos aleatorios.

**Ejercicio 12.7** ★★★. Con los datos de las provincias, estima por MCO la DiD de $2\times2$ con $\text{después}=\text{año}\ge2018$ y comprueba que el coeficiente de la interacción es $0{,}315$. Cambia el corte a $\text{año}\ge2019$ y a $\text{año}\ge2016$ y comenta: ¿qué pasa con el estimador cuando se mueve la fecha del tratamiento antes de que exista? ¿Qué dice eso sobre una prueba de «placebo»?

**Pista.** Con el corte en 2016 hay dos años antes del programa que se tratan como si ya estuvieran tratados.

**Solución.** Con 2018: $0{,}315$ (e.e. agrupado $0{,}083$). Con un corte antes de 2018 (placebo en 2016), el estimador mide la diferencia de tendencias previas más la mezcla de periodos con y sin programa: se contamina con el efecto real, y no debería ser cero; para un placebo limpio se usa solo la ventana previa al programa (2010 a 2017), donde cualquier «efecto» distinto de cero delata una violación de las tendencias paralelas. Con 2019, el año 2018 ya tratado pasa a «antes», y el estimador baja. Moraleja: el estimador DiD es sensible a la ventana y la fecha.

## Con la IA

### Prompt para la IA: Revisa mi análisis de panel

```
Te paso: las unidades y los periodos, qué variables cambian en el tiempo y cuáles no, los coeficientes de MCO agrupado, de efectos fijos y de efectos aleatorios con sus errores estándar, el estadístico de Hausman con sus grados de libertad y si agrupé los errores y por qué variable. Dime, en orden: si la elección entre fijos y aleatorios es coherente con Hausman y con la teoría; qué variables no se pueden estimar con efectos fijos y por qué; si el número de grupos alcanza para los errores estándar agrupados; y, si hay un tratamiento, si las tendencias previas son paralelas. Si falta un dato para concluir, dime cuál.
```

## La idea clave

El panel sigue a las mismas unidades en el tiempo; el efecto individual no observado $\alpha_i$ se borra restando la media de cada unidad (intra-grupos, que es MCO con una ficticia por unidad y, con $T=2$, primeras diferencias) y es consistente aunque $\alpha_i$ esté correlacionado con los regresores. Los efectos aleatorios son MCG con la cuasi-media $\theta=1-\sqrt{\sigma_u^2/(\sigma_u^2+T\sigma_\alpha^2)}$, más eficientes pero sesgados si hay correlación; la prueba de Hausman elige. La diferencia en diferencias es el coeficiente de una interacción y exige tendencias paralelas. Y como los errores de una unidad se parecen, el error estándar ingenuo se queda corto en un factor que, con regresor constante en el grupo, es $1+(m-1)\rho$: se agrupa por unidad.

*Seguir a la misma unidad en el tiempo permite borrar todo lo que de ella no cambia.*

## Pruébate

### Pruébate

- **¿Qué hace la transformación intra-grupos?**
  Respuesta: Resta a cada variable la media de su unidad: el efecto individual $\alpha_i$ se cancela y MCO sobre lo que queda es consistente aunque $\alpha_i$ se correlacione con $x$.
- **¿Por qué los efectos fijos no estiman una variable que no cambia en el tiempo?**
  Respuesta: Porque tras restar la media de la unidad vale cero para todas las observaciones.
- **¿Cuándo coinciden efectos fijos y primeras diferencias?**
  Respuesta: Cuando $T=2$.
- **¿Qué es $\theta$ en efectos aleatorios?**
  Respuesta: La fracción de la media de cada unidad que se resta; con $\theta=0$ es el agrupado y con $\theta=1$ es efectos fijos.
- **¿Qué contrasta Hausman en un panel?**
  Respuesta: Si $\alpha_i$ está correlacionado con los regresores: si se rechaza, los efectos aleatorios están sesgados y se eligen los fijos.
- **¿Qué supuesto necesita la diferencia en diferencias?**
  Respuesta: Tendencias paralelas: sin el tratamiento, las dos ramas habrían cambiado lo mismo.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es la prueba de Mundlak y cómo da una versión de Hausman robusta a la heterocedasticidad?
   Pista: busca «Mundlak test random effects correlated».
2. ¿Qué problemas trae la diferencia en diferencias con tratamiento escalonado (cada unidad se trata en un año distinto) y qué propone el estimador de Callaway y Sant'Anna?
   Pista: busca «staggered difference in differences two-way fixed effects bias».
3. ¿Qué es un **estudio de eventos** (*event study*, una estimación del efecto en cada periodo alrededor del tratamiento) y cómo se usa para verificar las tendencias paralelas?
   Pista: busca «event study difference in differences leads and lags».
4. ¿Cómo se hacen los errores estándar agrupados con pocos grupos (wild cluster bootstrap)?
   Pista: busca «wild cluster bootstrap few clusters».
5. ¿Qué es un panel dinámico (Arellano-Bond) y por qué los efectos fijos fallan cuando se incluye la variable dependiente rezagada?
   Pista: busca «Nickell bias dynamic panel Arellano Bond».

## Para saber más

### Para saber más

- [Panel data](https://en.wikipedia.org/wiki/Panel_data) · definición y modelos básicos, en inglés
- [Fixed effects model](https://en.wikipedia.org/wiki/Fixed_effects_model) · efectos fijos y la transformación intra-grupos, en inglés
- [Difference in differences](https://en.wikipedia.org/wiki/Difference_in_differences) · el estimador y el supuesto de tendencias paralelas, en inglés
- [Documentación de linearmodels.panel](https://bashtage.github.io/linearmodels/panel/introduction.html) · los estimadores de la práctica, con ejemplos
- [El paquete wooldridge para Python](https://pypi.org/project/wooldridge/) · los datos de Wooldridge, entre ellos wagepan
- [Causal Inference: The Mixtape](https://mixtape.scunning.com/) · libro de libre acceso, con capítulos de panel y diferencias en diferencias
