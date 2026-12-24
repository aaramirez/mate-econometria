---
titulo: "Naturaleza de la econometría: del modelo económico al modelo econométrico"
curso: "Econometría"
posicion: "Capítulo 01 de 12"
url: https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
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
