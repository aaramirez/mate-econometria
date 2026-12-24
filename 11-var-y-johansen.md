---
titulo: "Vectores autorregresivos, VECM y el método de Johansen"
curso: "Econometría"
posicion: "Capítulo 11 de 12"
url: https://aaramirez.github.io/mate-econometria/11-var-y-johansen.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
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
