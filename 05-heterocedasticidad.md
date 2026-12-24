---
titulo: "Heterocedasticidad: pruebas y remedios"
curso: "Econometría"
posicion: "Capítulo 05 de 12"
url: https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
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
