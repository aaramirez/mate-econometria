---
titulo: "El modelo lineal con k variables en econometría"
curso: "Econometría"
posicion: "Capítulo 02 de 12"
url: https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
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
