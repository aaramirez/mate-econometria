---
titulo: "Datos de panel: efectos fijos y aleatorios"
curso: "Econometría"
posicion: "Capítulo 12 de 12"
url: https://aaramirez.github.io/mate-econometria/12-datos-de-panel.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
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
