---
titulo: "Matrices de covarianzas no escalares y mínimos cuadrados generalizados"
curso: "Econometría"
posicion: "Capítulo 04 de 12"
url: https://aaramirez.github.io/mate-econometria/04-minimos-cuadrados-generalizados.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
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
