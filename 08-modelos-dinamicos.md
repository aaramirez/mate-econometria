---
titulo: "Modelos dinámicos: rezagos distribuidos, expectativas y ajuste parcial"
curso: "Econometría"
posicion: "Capítulo 08 de 12"
url: https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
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
