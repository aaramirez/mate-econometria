---
titulo: "Endogeneidad y el método de variables instrumentales"
curso: "Econometría"
posicion: "Capítulo 07 de 12"
url: https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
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
