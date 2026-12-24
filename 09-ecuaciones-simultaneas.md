---
titulo: "Modelos de ecuaciones simultáneas"
curso: "Econometría"
posicion: "Capítulo 09 de 12"
url: https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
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
