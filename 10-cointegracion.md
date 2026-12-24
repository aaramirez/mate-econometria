---
titulo: "Regresión espuria, cointegración y corrección de errores"
curso: "Econometría"
posicion: "Capítulo 10 de 12"
url: https://aaramirez.github.io/mate-econometria/10-cointegracion.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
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
