---
titulo: "Estimación con restricciones y errores de especificación"
curso: "Econometría"
posicion: "Capítulo 03 de 12"
url: https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
---

# Estimación con restricciones y errores de especificación

*La teoría económica casi siempre dice algo sobre los coeficientes: que dos elasticidades suman uno, que un efecto es cero, que la función no cambió de un año a otro. Este capítulo enseña a imponer esas restricciones, a contrastarlas con una F (en la Cobb-Douglas de 150 tostadoras, la suma de elasticidades vale 1,0075 y F = 0,194, p = 0,660: se mantienen los rendimientos constantes) y a ver que Wald, razón de verosimilitudes y multiplicador de Lagrange son tres lecturas de una misma diferencia de sumas de cuadrados, siempre en el orden Wald ≥ razón de verosimilitudes ≥ multiplicador de Lagrange. Luego mira lo que cuesta especificar mal: omitir las personas del hogar infla la pendiente del ingreso de 0,003017 a 0,003795; omitir el ingreso de la demanda de café vuelve positiva la elasticidad precio (de −0,393 a +0,255); agregar una variable irrelevante apenas ensancha el error estándar. Cierra con la prueba RESET para la forma funcional y la prueba de Chow para el cambio estructural.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html.

El material de Matemática está en proceso de curado: puede tener errores.

El [capítulo 2](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html) estimó la demanda de café con mínimos cuadrados ordinarios (MCO, *ordinary least squares*) y leyó cada coeficiente como una elasticidad. Falta decidir qué creer de esos números. La teoría suele afirmar algo concreto sobre ellos, y cada afirmación es una **restricción** (*restriction*) sobre el vector de coeficientes. Además, el modelo mismo puede estar mal escrito: faltarle una variable, sobrarle otra, tener la forma equivocada o cambiar de coeficientes a mitad de la muestra. Aquí se aprende a imponer restricciones, a contrastarlas y a vigilar la especificación. La teoría general de la hipótesis lineal está en [Modelos lineales](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html); este capítulo la usa con el ojo del econometrista y le suma lo que ese curso no hace: las tres pruebas asintóticas, los errores de especificación y las pruebas que los detectan.

> **Imagínalo así.** Un arquitecto que dibuja una casa tiene dos fuentes de error. Puede exigirle al plano una regla que no se cumple (que los dos pisos midan igual cuando uno es más largo), o puede olvidar un muro de carga. Contrastar una restricción es medir si la regla cabe en el plano. Vigilar la especificación es recorrer la obra buscando muros que faltan, muros que sobran y vigas torcidas. El plano siempre se ve bien en el papel (el R² es alto): hay que ir a la obra.

*Diagrama: **Las pruebas de especificación, en orden.** Se estima; se contrastan las restricciones que pide la teoría; se revisa si falta o sobra alguna variable; se contrasta la forma funcional (RESET, *regression specification error test*) y la estabilidad de los coeficientes (Chow); y solo entonces se usa el modelo. Debajo de cada paso, lo que sale con los datos del café. La flecha de vuelta indica que una prueba fallida obliga a cambiar el modelo y empezar otra vez.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#03-diagrama-1))

## Mínimos cuadrados restringidos (deducción con multiplicadores de Lagrange)

Se usa la notación del curso: $y=X\beta+\varepsilon$, con $X$ de $n\times k$ y rango $k$, $\hat\beta=(X^\top X)^{-1}X^\top y$, $e=y-X\hat\beta$ y $\text{SCR}_L=e^\top e$ la suma de cuadrados de los residuos (SCR, *residual sum of squares*) del modelo **libre** (*unrestricted*, la L es de libre). Una **restricción lineal** (*linear restriction*) es $R\beta=r$, con $R$ de $J\times k$ y rango $J$, y $r$ un vector de $J$ constantes. Tres ejemplos del café:

- En una función de producción **Cobb-Douglas** (*Cobb-Douglas production function*), $\ln Q=\beta_0+\beta_L\ln L+\beta_K\ln K+\varepsilon$, los **rendimientos constantes a escala** (*constant returns to scale*) piden $\beta_L+\beta_K=1$: $R=(0\;\,1\;\,1)$, $r=1$, $J=1$.
- Que la demanda tenga elasticidad ingreso unitaria es $\beta_y=1$.
- Que las cuatro estaciones no importen, en la demanda trimestral, son tres ceros ($J=3$).

Una vez que se cree la restricción, conviene estimar con ella impuesta: es más eficiente si es verdad, porque usa información que de otro modo se desperdicia. El estimador sale de un problema de optimización con restricciones.

**Teorema 3.1** (mínimos cuadrados restringidos). Sea $Q=R(X^\top X)^{-1}R^\top$ (de $J\times J$). El problema $\min_\beta\,(y-X\beta)^\top(y-X\beta)$ sujeto a $R\beta=r$ tiene una solución única, el estimador de **mínimos cuadrados restringidos** (*restricted least squares*),

$$
\hat\beta_R=\hat\beta-(X^\top X)^{-1}R^\top Q^{-1}\,(R\hat\beta-r).\tag{3.1}
$$

**Demostración · [Teorema 3.1](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#eco03-mcr).** Se forma el lagrangiano $\mathcal L(\beta,\lambda)=\tfrac12(y-X\beta)^\top(y-X\beta)+\lambda^\top(R\beta-r)$, con un **multiplicador de Lagrange** (*Lagrange multiplier*) $\lambda\in\mathbb R^J$ por restricción. La condición de primer orden en $\beta$ es $-X^\top(y-X\beta)+R^\top\lambda=0$, es decir $X^\top X\beta=X^\top y-R^\top\lambda$, y al multiplicar por $(X^\top X)^{-1}$ queda $\beta=\hat\beta-(X^\top X)^{-1}R^\top\lambda$. Se impone la restricción: $R\beta=R\hat\beta-Q\lambda=r$, de donde $\lambda=Q^{-1}(R\hat\beta-r)$. La matriz $Q$ es invertible: $(X^\top X)^{-1}$ es definida positiva y $R$ tiene rango $J$, luego $v^\top Qv=(R^\top v)^\top(X^\top X)^{-1}(R^\top v)>0$ si $v\ne0$. Al sustituir $\lambda$ aparece [(3.1)](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#eq:eco03-mcr). Es un mínimo global y único: la función objetivo es estrictamente convexa (su hessiano $X^\top X$ es definido positivo) y el conjunto $\{R\beta=r\}$ es un subespacio afín, de modo que el único punto estacionario es el mínimo. $\blacksquare$

∎

La fórmula se lee sola: el estimador restringido es el libre **corregido** por cuánto incumple el libre la restricción, $R\hat\beta-r$, repartido entre los coeficientes según su precisión. Si $\hat\beta$ ya cumple $R\hat\beta=r$, la corrección es cero. El multiplicador $\hat\lambda=Q^{-1}(R\hat\beta-r)$ es el «precio» de la restricción: cuánto sube la suma de cuadrados por cada unidad que se fuerza. Será el punto de partida de la prueba del multiplicador de Lagrange.

El cuadrado de ese precio tiene una forma geométrica, que sale de un teorema de Pitágoras.

**Corolario 3.2** (el costo de restringir). Si $e_R=y-X\hat\beta_R$ y $\text{SCR}_R=e_R^\top e_R$, entonces

$$
\text{SCR}_R-\text{SCR}_L=(\hat\beta-\hat\beta_R)^\top X^\top X(\hat\beta-\hat\beta_R)=(R\hat\beta-r)^\top Q^{-1}(R\hat\beta-r)\ \ge 0,\tag{3.2}
$$

con igualdad si y solo si $\hat\beta$ cumple la restricción.

**Demostración · [Corolario 3.2](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#eco03-pitagoras).** Se escribe $e_R=y-X\hat\beta_R=e+X(\hat\beta-\hat\beta_R)$. Como $X^\top e=0$, el producto cruzado $2\,e^\top X(\hat\beta-\hat\beta_R)$ se anula y $e_R^\top e_R=e^\top e+(\hat\beta-\hat\beta_R)^\top X^\top X(\hat\beta-\hat\beta_R)$: es la primera igualdad. Para la segunda, con $d=R\hat\beta-r$ y $A=(X^\top X)^{-1}$, la fórmula [(3.1)](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#eq:eco03-mcr) da $\hat\beta-\hat\beta_R=AR^\top Q^{-1}d$, y entonces $(\hat\beta-\hat\beta_R)^\top X^\top X(\hat\beta-\hat\beta_R)=d^\top Q^{-1}RA\,(X^\top X)\,AR^\top Q^{-1}d=d^\top Q^{-1}(RAR^\top)Q^{-1}d=d^\top Q^{-1}d$, porque $RAR^\top=Q$. Es no negativa porque $Q^{-1}$ es definida positiva, y se anula solo si $d=0$. $\blacksquare$

∎

*Diagrama: **Pitágoras de las sumas de cuadrados.** Esquema no a escala. El residuo libre $e$ es perpendicular al espacio de las columnas de $X$; el ajuste restringido es otro punto de ese espacio, sobre la restricción. El triángulo $y$, $X\hat\beta$, $X\hat\beta_R$ tiene el ángulo recto en $X\hat\beta$, así que $\text{SCR}_R$ es la suma de $\text{SCR}_L$ y del cuadrado de la distancia entre los dos ajustes. Con las tostadoras: $3{,}2926=3{,}2883+0{,}0043$.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#03-diagrama-3))

Con las 150 tostadoras del país del café (producción en toneladas al año, trabajo en empleados y capital en millones de pesos), la regresión libre en logaritmos da $\hat\beta_L=0{,}6062$ (e.e., *error estándar*, la desviación típica estimada del coeficiente: $0{,}0249$) y $\hat\beta_K=0{,}4013$ (e.e. $0{,}0229$), con suma $1{,}0075$ y $\text{SCR}_L=3{,}2883$. Imponer $\beta_K=1-\beta_L$ equivale a regresar $\ln(Q/K)$ sobre $\ln(L/K)$, lo que da $\hat\beta_L^R=0{,}6012$, $\hat\beta_K^R=0{,}3988$ y $\text{SCR}_R=3{,}2926$. Restringir costó $0{,}0043$: casi nada, un $0{,}13\,\%$ de la suma de cuadrados. Es la señal de que la restricción es creíble. La fórmula matricial [(3.1)](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#eq:eco03-mcr) reproduce los mismos coeficientes.

> **Laboratorio interactivo: Rendimientos constantes a escala en una Cobb-Douglas: impón la restricción y mira el estadístico F**
>
> Usas las 150 tostadoras (o solo las primeras 30, 50 o 100). Eliges el valor de la suma $\beta_L+\beta_K$ bajo la hipótesis y ves la recta de la restricción en el plano de las dos elasticidades, el punto libre, el restringido (donde la recta toca la elipse más pequeña posible) y la elipse crítica del 5 %. ¿Qué valor de la suma deja de rechazarse? ¿Qué pasa con muestras de 30? Comprueba que la F por sumas de cuadrados, la F de la fórmula matricial y $t^2$ son el mismo número.
>
> Cobb-Douglas de las tostadoras: log(producción) = β₀ + β_L log(trabajo) + β_K log(capital) + error. La elipse verde es el contorno de las estimaciones que no se rechazan al 5 %; la azul de rayas, la mínima que toca la recta de H₀, y el punto restringido es donde la toca. Si la recta no entra en la elipse verde, la restricción se rechaza. El F es exactamente el nivel de esa elipse tangente.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#03-lab-2

## La prueba F de restricciones lineales

Cuando $\hat\beta$ incumple poco la restricción, $\text{SCR}_R$ casi no se separa de $\text{SCR}_L$. La prueba pregunta si la diferencia es mayor de lo que el azar explicaría. Hay que compararla con la escala natural de la suma de cuadrados, que es $\hat\sigma^2=\text{SCR}_L/(n-k)$.

**Teorema 3.3** (la prueba F de restricciones lineales). Con la hipótesis nula $H_0:R\beta=r$, el estadístico

$$
F=\frac{(R\hat\beta-r)^\top Q^{-1}(R\hat\beta-r)}{J\,s^2}=\frac{(\text{SCR}_R-\text{SCR}_L)/J}{\text{SCR}_L/(n-k)},\qquad s^2=\frac{\text{SCR}_L}{n-k},\tag{3.3}
$$

tiene las dos formas iguales, y si además $\varepsilon\sim N(0,\sigma^2I)$ y $H_0$ es cierta, $F\sim F_{J,\,n-k}$ (la distribución de Snedecor, *F distribution*).

**Demostración · [Teorema 3.3](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#eco03-f).** La igualdad de las dos formas es exactamente el corolario [Corolario 3.2](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#eco03-pitagoras): el numerador del primer cociente es $\text{SCR}_R-\text{SCR}_L$. Para la distribución, bajo $H_0$ se tiene $R\hat\beta-r=R(\hat\beta-\beta)=R(X^\top X)^{-1}X^\top\varepsilon$, un vector normal de media cero y covarianza $\sigma^2Q$; la forma cuadrática $d^\top Q^{-1}d/\sigma^2$ de un normal con su propia covarianza es una $\chi^2_J$. Por otro lado, $\text{SCR}_L=\varepsilon^\top M_X\varepsilon$ y $\text{SCR}_L/\sigma^2\sim\chi^2_{n-k}$. Los dos vectores $\hat\beta-\beta=(X^\top X)^{-1}X^\top\varepsilon$ y $e=M_X\varepsilon$ son conjuntamente normales y no correlacionados, porque $(X^\top X)^{-1}X^\top\sigma^2M_X=0$, así que son independientes, y también lo son sus formas cuadráticas. Un cociente de dos $\chi^2$ independientes, cada una dividida entre sus grados de libertad, es una $F_{J,n-k}$. $\blacksquare$

∎

Con una sola restricción, $J=1$, la $F$ es el cuadrado de una $t$: $F=t^2$ con $t=(R\hat\beta-r)/\sqrt{s^2Q}$. En las tostadoras, la suma estimada vale $1{,}0075$ con error estándar $0{,}0170$ (las dos elasticidades están correlacionadas $-0{,}75$, y eso hace que la suma sea mucho más precisa que cada una) y $t=0{,}0075/0{,}0170=0{,}44$. Así,

$$
F=\frac{(3{,}2926-3{,}2883)/1}{3{,}2883/147}=0{,}194,\qquad p=0{,}660.
$$

El valor crítico del 5 % de la $F_{1,147}$ es $3{,}905$: no se rechaza. Los datos no contradicen los rendimientos constantes a escala. Si la restricción es cierta, imponerla gana precisión: queda un solo coeficiente libre de elasticidad en vez de dos. Cuando la restricción es falsa, el contraste lo nota: con $H_0:\beta_L+\beta_K=0{,}95$ la F es $11{,}5$; con $1{,}05$, $6{,}3$; con $1{,}1$, $29{,}7$ (el último, casi $2\cdot10^{-7}$ de valor $p$).

*Diagrama: **La prueba F, de las dos regresiones al veredicto.** A la izquierda, el modelo libre (3 coeficientes, $\text{SCR}_L=3{,}2883$) y el restringido (2 coeficientes, $\text{SCR}_R=3{,}2926$); al centro, la fórmula; a la derecha abajo, la densidad $F_{1,147}$ con la región de rechazo y el observado $F=0{,}194$, muy lejos de ella.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#03-diagrama-4))

*Diagrama: **La elipse y la recta.** En el plano $(\beta_L,\beta_K)$, la elipse verde es el contorno de nivel $F$ crítica (el de una sola restricción lineal, no la región de confianza conjunta): una recta de restricción que la corte no se rechaza al 5 %. La recta naranja es $\beta_L+\beta_K=1$: la cruza. El punto restringido es donde la recta toca la elipse más pequeña posible, y el nivel de esa elipse es la $F$. La recta de la suma $1{,}1$ queda fuera y se rechaza.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#03-diagrama-2))

Se puede contrastar cualquier conjunto de restricciones al mismo tiempo. Con $J=2$ ($\beta_L+\beta_K=1$ **y** $\beta_L=0{,}6$) la F de las tostadoras es $0{,}099$ (p $=0{,}906$). Un caso útil es la **significancia global** (*overall significance*): todas las pendientes son cero, $J=k-1$; es la F que reporta todo programa de regresión.

### Práctica (en la terminal): Contrasta con `car::linearHypothesis` que la suma de dos elasticidades vale uno, en R

Con la tabla de las 150 tostadoras estimas la Cobb-Douglas libre, contrastas $\beta_L+\beta_K=1$ con `linearHypothesis`, repites la F comparando sumas de cuadrados con el modelo restringido y contrastas también una restricción falsa y dos restricciones a la vez. Trabaja en la carpeta `econometria` del [cap. 1](https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html), con el entorno activado (el programa de R no usa Python, pero así dejas todo en el mismo lugar); si llegas directo, crea la carpeta y el entorno como dice el cap. 1. El programa lee los datos directo de la web, así que no necesita `eco.py`.

```
# Windows
cd $HOME\econometria
.venv\Scripts\activate

# macOS y Linux
cd ~/econometria
source .venv/bin/activate
```

1. Instala el paquete `car` una sola vez. Estas líneas son código de R: se escriben dentro de R (el comando `R` abre la consola), no en la terminal del sistema:

```
install.packages("car")
```

2. Guarda este programa como `restricciones.R`.

```
# Cap. 3: contrastar con car::linearHypothesis que la suma de dos elasticidades vale uno (rendimientos constantes)
library(car)
e <- read.csv("https://aaramirez.github.io/mate-econometria/datos/empresas.csv")
e$lq <- log(e$produccion); e$ll <- log(e$trabajo); e$lk <- log(e$capital)

libre <- lm(lq ~ ll + lk, data = e)                      # modelo libre: tres coeficientes
print(round(summary(libre)$coefficients, 4))
cat("suma de elasticidades:", round(coef(libre)["ll"] + coef(libre)["lk"], 4), "\n")

# 1. La F de la restricción ll + lk = 1 con car
print(linearHypothesis(libre, "ll + lk = 1"))

# 2. La misma F comparando sumas de cuadrados: ln(Q/K) = a + alfa ln(L/K) impone beta_K = 1 - beta_L
restringido <- lm(I(lq - lk) ~ I(ll - lk), data = e)
scr_l <- sum(resid(libre)^2); scr_r <- sum(resid(restringido)^2)
n <- nrow(e); k <- 3; J <- 1
F <- ((scr_r - scr_l) / J) / (scr_l / (n - k))
cat(sprintf("SCR libre = %.4f, SCR restringido = %.4f, F = %.4f, p = %.4f\n", scr_l, scr_r, F, pf(F, J, n - k, lower.tail = FALSE)))
cat(sprintf("alfa (trabajo) = %.4f, beta_K = 1 - alfa = %.4f\n", coef(restringido)[2], 1 - coef(restringido)[2]))

# 3. Una restricción que los datos sí contradicen: suma = 1,1
print(linearHypothesis(libre, "ll + lk = 1.1"))
# 4. Varias restricciones a la vez (J = 2): suma = 1 y elasticidad del trabajo = 0,6
print(linearHypothesis(libre, c("ll + lk = 1", "ll = 0.6")))
```

3. Córrelo en una terminal, con R instalado, o pega el programa en la consola de webR, en `https://webr.r-wasm.org/latest/` (gratis y sin registro; el paquete `car` está disponible allí, y el primer `library(car)` tarda unos segundos en cargar):

```
Rscript restricciones.R
```

**Qué observar:** que los coeficientes libres son $0{,}6062$ y $0{,}4013$ y suman $1{,}0075$; que `linearHypothesis` da $F=0{,}1941$ con valor $p=0{,}6602$ y exactamente la misma $F$ sale de $(3{,}2926-3{,}2883)/(3{,}2883/147)$, con el modelo restringido de $\alpha=0{,}6012$; que con $\beta_L+\beta_K=1{,}1$ la $F$ vale $29{,}684$ (p $=2{,}09\cdot10^{-7}$) y que con las dos restricciones juntas ($J=2$) la $F$ es $0{,}0985$ ($p=0{,}9063$). Esas salidas se verificaron con R en webR.

## Wald, razón de verosimilitudes y multiplicador de Lagrange: tres pruebas para lo mismo

La F es exacta si los errores son normales. Fuera de ese mundo se usan tres pruebas asintóticas con la misma hipótesis nula, que miran la verosimilitud desde tres lados (la teoría general está en [Inferencia estadística](https://aaramirez.github.io/mate-inferencia/08-razon-de-verosimilitudes.html)). Con errores normales, la log-verosimilitud del modelo es $\ell(\beta,\sigma^2)=-\tfrac n2\ln(2\pi\sigma^2)-(y-X\beta)^\top(y-X\beta)/(2\sigma^2)$ y, concentrando $\sigma^2$ en su valor de máxima verosimilitud $\text{SCR}/n$, el máximo vale $\hat\ell=-\tfrac n2[\ln(2\pi)+1+\ln(\text{SCR}/n)]$.

**Definición 3.4** (las tres pruebas). Sean $\hat\ell_L$ y $\hat\ell_R$ el máximo de la log-verosimilitud sin y con la restricción, y $\hat\sigma^2=\text{SCR}_L/n$ y $\tilde\sigma^2=\text{SCR}_R/n$ las varianzas de máxima verosimilitud de cada modelo.

- **Wald** (*Wald test*): mide la distancia entre la estimación libre y la restricción, en unidades de su varianza: $W=(R\hat\beta-r)^\top\bigl[\hat\sigma^2R(X^\top X)^{-1}R^\top\bigr]^{-1}(R\hat\beta-r)$. Solo necesita estimar el modelo libre.
- **Razón de verosimilitudes** (*likelihood ratio test*, LR): mide cuánto baja la verosimilitud al restringir, $\text{LR}=2(\hat\ell_L-\hat\ell_R)$. Necesita los dos modelos.
- **Multiplicador de Lagrange** o de puntaje (*Lagrange multiplier*, LM, o *score test*): mide la pendiente de la log-verosimilitud en el punto restringido, $\text{LM}=u^\top I^{-1}u$, con el puntaje $u=X^\top e_R/\tilde\sigma^2$ y la información $I=X^\top X/\tilde\sigma^2$, es decir $\text{LM}=e_R^\top X(X^\top X)^{-1}X^\top e_R/\tilde\sigma^2$. Solo necesita estimar el modelo restringido, que es la gran ventaja práctica cuando el libre es difícil de estimar.

Las tres convergen a una $\chi^2_J$ bajo $H_0$ cuando $n$ crece. En el modelo lineal con errores normales las tres se escriben solo con las dos sumas de cuadrados.

**Teorema 3.5** (W, LR y LM con sumas de cuadrados). En el modelo lineal con errores normales,

$$
W=n\,\frac{\text{SCR}_R-\text{SCR}_L}{\text{SCR}_L},\qquad \text{LR}=n\ln\frac{\text{SCR}_R}{\text{SCR}_L},\qquad \text{LM}=n\,\frac{\text{SCR}_R-\text{SCR}_L}{\text{SCR}_R}.\tag{3.4}
$$

**Demostración · [Teorema 3.5](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#eco03-forma).** **Wald.** Como $\hat\sigma^2R(X^\top X)^{-1}R^\top=(\text{SCR}_L/n)\,Q$, $W=n\,d^\top Q^{-1}d/\text{SCR}_L$, y por [(3.2)](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#eq:eco03-costo) $d^\top Q^{-1}d=\text{SCR}_R-\text{SCR}_L$. **Razón de verosimilitudes.** De la expresión de $\hat\ell$, $\hat\ell_L-\hat\ell_R=-\tfrac n2[\ln(\text{SCR}_L/n)-\ln(\text{SCR}_R/n)]=\tfrac n2\ln(\text{SCR}_R/\text{SCR}_L)$, y al multiplicar por 2 queda LR. **Multiplicador de Lagrange.** Como $e_R=e+X(\hat\beta-\hat\beta_R)$ y $P_Xe=0$, $P_Xe_R=X(\hat\beta-\hat\beta_R)$, y entonces $e_R^\top P_Xe_R=(\hat\beta-\hat\beta_R)^\top X^\top X(\hat\beta-\hat\beta_R)=\text{SCR}_R-\text{SCR}_L$ por el corolario [Corolario 3.2](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#eco03-pitagoras). Dividido entre $\tilde\sigma^2=\text{SCR}_R/n$ da LM. $\blacksquare$

∎

Dos consecuencias. Primero, las tres son funciones de la misma razón $x=(\text{SCR}_R-\text{SCR}_L)/\text{SCR}_L\ge0$: $W=nx$, $\text{LR}=n\ln(1+x)$ y $\text{LM}=nx/(1+x)$. Segundo, la F es la misma cantidad a otra escala: $F=\dfrac{n-k}{J}\,x$, es decir $W=\dfrac{nJ}{n-k}F$. Y la LM tiene otra lectura: $\text{LM}=n\,R^2_u$, donde $R^2_u$ es el $R^2$ sin centrar de regresar $e_R$ sobre $X$. Esa forma, «regresión auxiliar de los residuos y $nR^2$», volverá en las pruebas de heterocedasticidad (*heteroskedasticity*) y autocorrelación (*autocorrelation*) de los [capítulos 5](https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html) y [6](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html).

**Teorema 3.6** (W ≥ LR ≥ LM). En el modelo lineal con errores normales, $W\ge\text{LR}\ge\text{LM}$, con igualdad solo si $\text{SCR}_R=\text{SCR}_L$.

**Demostración · [Teorema 3.6](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#eco03-orden).** Sea $x\ge0$ como arriba. Basta con ver que $\dfrac{x}{1+x}\le\ln(1+x)\le x$, porque multiplicando por $n$ salen $\text{LM}\le\text{LR}\le W$. Sea $g(x)=x-\ln(1+x)$: $g(0)=0$ y $g'(x)=1-\tfrac1{1+x}=\tfrac x{1+x}\ge0$, así que $g\ge0$ y $\ln(1+x)\le x$. Sea $h(x)=\ln(1+x)-\tfrac x{1+x}$: $h(0)=0$ y $h'(x)=\tfrac1{1+x}-\tfrac1{(1+x)^2}=\tfrac x{(1+x)^2}\ge0$, así que $h\ge0$ y $\tfrac x{1+x}\le\ln(1+x)$. Las dos funciones crecen estrictamente para $x>0$, de modo que las desigualdades son estrictas salvo en $x=0$. $\blacksquare$

∎

El orden tiene una consecuencia práctica: con el mismo valor crítico $\chi^2_J$, Wald rechaza más veces que la razón de verosimilitudes y esta más que el multiplicador de Lagrange. En muestras chicas pueden decidir distinto una misma restricción; por eso se prefiere la F exacta si los errores son normales. Con las tostadoras ($n=150$), $W=0{,}1980$, $\text{LR}=0{,}1979$ y $\text{LM}=0{,}1978$: son prácticamente iguales porque $x=0{,}0013$ es minúsculo y las tres curvas se pegan. Con la restricción falsa $\beta_L+\beta_K=1{,}1$ se separan: $W=30{,}29$, $\text{LR}=27{,}59$ y $\text{LM}=25{,}20$. Los tres están muy por encima del crítico $\chi^2_1$ del 5 % ($3{,}84$).

*Diagrama: **Las tres pruebas sobre la log-verosimilitud concentrada.** Con la restricción falsa $\beta_L+\beta_K=1{,}1$: Wald es la distancia horizontal entre el máximo (la estimación libre, $1{,}0075$) y la hipótesis, medida con la parábola que aproxima la curva en el máximo; la razón de verosimilitudes es el doble de la caída vertical; el multiplicador de Lagrange es la pendiente (la tangente) en el valor de la hipótesis. Salen $30{,}29$, $27{,}59$ y $25{,}20$: Wald es el mayor y el multiplicador, el menor.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#03-diagrama-5))

> **Laboratorio interactivo: Wald, razón de verosimilitudes y multiplicador de Lagrange sobre la misma restricción: mueve el tamaño de muestra y mira el orden entre los tres estadísticos**
>
> Con las primeras $n$ tostadoras (de 20 a 150) y el valor de la suma que eliges como hipótesis ($0{,}8$ a $1{,}2$) ves las tres barras, el valor crítico de la $\chi^2_1$ y, abajo, las tres funciones de $x$ de las que salen. Antes de revelar, apuesta cuál será el mayor. ¿Se separan con una muestra chica? ¿Y cuando la hipótesis está lejos de la verdad? ¿Cambia alguna vez el orden?
>
> Con x = (SCR_R − SCR_L)/SCR_L, los tres estadísticos son n veces una función de x. Abajo se ve por qué se ordenan: x/(1 + x) ≤ log(1 + x) ≤ x. Con n grande y una restricción cercana a la verdad, x es chico y las tres curvas casi se pegan; aleja la restricción (suma 0,9 o 1,1) o achica n y se separan.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#03-lab-3

## Sesgo por variable omitida (demostración)

El primer error de especificación es el más grave: dejar fuera una variable que sí importa. Sea el modelo verdadero $y=X_1\beta_1+X_2\beta_2+\varepsilon$ con $E(\varepsilon\mid X)=0$, y supongamos que se estima por error con $X_1$ solamente, $\tilde\beta_1=(X_1^\top X_1)^{-1}X_1^\top y$. Se llama **sesgo por variable omitida** (*omitted variable bias*) a lo que se desvía.

**Teorema 3.7** (sesgo por variable omitida)

$$
E(\tilde\beta_1\mid X)=\beta_1+(X_1^\top X_1)^{-1}X_1^\top X_2\,\beta_2=\beta_1+\Delta\beta_2,\tag{3.5}
$$

donde $\Delta=(X_1^\top X_1)^{-1}X_1^\top X_2$ reúne los coeficientes de regresar cada columna de $X_2$ sobre $X_1$. El sesgo es cero si $\Delta\beta_2=0$, lo que ocurre, por ejemplo, si la omitida no afecta a $y$ ($\beta_2=0$) o si no se mueve con las incluidas ($X_1^\top X_2=0$).

**Demostración · [Teorema 3.7](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#eco03-omitida).** Se sustituye $y=X_1\beta_1+X_2\beta_2+\varepsilon$: $\tilde\beta_1=(X_1^\top X_1)^{-1}X_1^\top(X_1\beta_1+X_2\beta_2+\varepsilon)=\beta_1+\Delta\beta_2+(X_1^\top X_1)^{-1}X_1^\top\varepsilon$. El último término tiene esperanza cero condicionada a $X$. $\blacksquare$

∎

La fórmula es una esperanza; en cada muestra vale una identidad **exacta** igual de útil. Si se estima el modelo largo y se obtienen $b_1,b_2$ con residuos $e$ (que cumplen $X_1^\top e=0$), al multiplicar $y=X_1b_1+X_2b_2+e$ por $(X_1^\top X_1)^{-1}X_1^\top$ resulta

$$
\tilde b_1=b_1+\hat\Delta\,b_2:
$$

el coeficiente del modelo corto es el del largo más el efecto de la omitida ($b_2$) por cuánto se mueve esta con las incluidas ($\hat\Delta$). No es una aproximación: es álgebra, y se verifica en el laboratorio. Con una sola omitida, el sesgo es $\beta_2\,\delta$: el producto del efecto de la omitida por la pendiente de la omitida sobre la incluida. Su signo es el de $\beta_2$ por el de $\delta$. Y no se arregla con más datos: $\tilde\beta_1$ converge a $\beta_1+\beta_2\delta$, no a $\beta_1$ (la inconsistencia llevará al [capítulo 7](https://aaramirez.github.io/mate-econometria/07-variables-instrumentales.html): omitir una variable relevante es una de las tres fuentes de endogeneidad, *endogeneity*: un regresor correlacionado con el error).

*Diagrama: **El grafo causal de la variable omitida.** En la curva de Engel de los 600 hogares, el ingreso afecta al gasto de dos maneras: directamente ($\beta_1=0{,}003017$) y a través de las personas del hogar, porque los hogares de mayor ingreso son algo más numerosos ($\delta=0{,}000303$ personas por peso) y cada persona agrega $\beta_2=2{,}5647$ pesos de gasto. El modelo sin personas atribuye los dos caminos al ingreso: $0{,}003017+2{,}5647\times0{,}000303=0{,}003795$.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#03-diagrama-6))

En los hogares, el modelo largo, `gasto ~ ingreso + personas`, da $0{,}003017$ por peso de ingreso, y el corto, sin personas, $0{,}003795$: un $26\,\%$ más. La diferencia $0{,}000778$ es exactamente $b_2\hat\delta=2{,}5647\times0{,}000303$. En la demanda trimestral, el efecto es peor: la elasticidad precio del modelo con ingreso es $-0{,}3928$, y al omitir el ingreso se vuelve $+0{,}2550$. Es la misma trampa de la regresión «absurda» del [capítulo 1](https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html), con otra cifra: allí, sin ingreso ni trimestres, la pendiente del precio era $+0{,}300$; aquí, sin el ingreso pero con los trimestres, es $+0{,}255$. El ingreso afecta al consumo ($b_2=0{,}6195$) y sube con el precio ($\hat\delta=1{,}0455$, en una regresión de $\ln y$ sobre $\ln p$ y los trimestres), de modo que el sesgo $0{,}6195\times1{,}0455=0{,}648$ lleva la elasticidad de $-0{,}393$ a $+0{,}255$: del signo correcto al incorrecto.

*Diagrama: **Tabla de signos del sesgo.** Si la omitida afecta positivamente a $y$ ($\beta_2>0$) y crece con la incluida ($\delta>0$), la pendiente se exagera. Los dos casos del café, abajo: omitir las personas exagera el efecto del ingreso en el hogar; omitir el ingreso cambia el signo de la elasticidad precio de la demanda.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#03-diagrama-7))

> **Laboratorio interactivo: Variable omitida: quita una variable correlacionada con otra y mira cómo se sesga el coeficiente que queda, con la fórmula del sesgo al lado**
>
> Mueves la correlación $\rho$ entre $x_1$ y $x_2$ y el efecto $\beta_2$ de $x_2$ sobre $y$ (el verdadero $\beta_1$ vale 1). Ves la recta del modelo corto contra la verdadera y el histograma de la pendiente en 300 muestras, con y sin la omitida, y la marca de $\beta_1+\beta_2\delta$. También puedes pasar a los hogares reales. ¿Qué pasa con $\rho=0$? ¿Y con $\beta_2=0$? ¿Se achica el sesgo con $n=2\,000$?
>
> El modelo verdadero es y = 1 + 1·x₁ + β₂·x₂ + error, con x₁ y x₂ de media 0, varianza 1 y correlación ρ. Quitar x₂ deja su efecto en el error, y como x₂ se mueve con x₁, la pendiente del modelo corto recoge los dos: converge a β₁ + β₂·δ con δ = ρ. Las 300 muestras del histograma usan el tamaño n elegido: el sesgo no se achica al crecer n.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#03-lab-1

## Variables irrelevantes: sin sesgo, con más varianza

El error contrario es incluir variables que no pertenecen. Suponga que el modelo verdadero es $y=X_1\beta_1+\varepsilon$ (es decir, $\beta_2=0$ de arriba) y se estima con $X=[X_1\;X_2]$.

**Proposición 3.8** (variables irrelevantes). El estimador de $\beta_1$ del modelo largo es insesgado, y su varianza es mayor o igual que la del corto: $\operatorname{Var}(\hat\beta_1)=\sigma^2(X_1^\top M_2X_1)^{-1}\succeq\sigma^2(X_1^\top X_1)^{-1}=\operatorname{Var}(\tilde\beta_1)$, con $M_2=I-P_{X_2}$, donde $A\succeq B$ significa que $A-B$ es semidefinida positiva.

**Demostración · [Proposición 3.8](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#eco03-irrelevante).** Como $y=X\beta+\varepsilon$ con $\beta=(\beta_1,0)$, el MCO del modelo largo es insesgado para $\beta$ completo, luego $E\hat\beta_1=\beta_1$ y $E\hat\beta_2=0$. Por Frisch-Waugh-Lovell ([cap. 2](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html)), $\hat\beta_1=(X_1^\top M_2X_1)^{-1}X_1^\top M_2y$ y su varianza es $\sigma^2(X_1^\top M_2X_1)^{-1}$. Además $X_1^\top X_1-X_1^\top M_2X_1=X_1^\top P_{X_2}X_1=(P_{X_2}X_1)^\top(P_{X_2}X_1)$, que es semidefinida positiva; luego $X_1^\top M_2X_1\preceq X_1^\top X_1$, y como la inversión invierte el orden entre matrices definidas positivas, $(X_1^\top X_1)^{-1}\preceq(X_1^\top M_2X_1)^{-1}$. $\blacksquare$

∎

Con una sola incluida, $\operatorname{Var}(\hat\beta_1)=\sigma^2/[S_{11}(1-R_{1\cdot2}^2)]$, donde $S_{11}$ es la suma de cuadrados de $x_1$ (centrada) y $R^2_{1\cdot2}$ es el $R^2$ de regresar $x_1$ sobre las demás: la varianza se multiplica por $1/(1-R^2_{1\cdot2})$ (el **factor de inflación de la varianza**, *variance inflation factor*). Si la irrelevante tiene correlación $0{,}6$ con $x_1$, el error estándar sube un $25\,\%$; con $0{,}9$, un $129\,\%$. Además $s^2=\text{SCR}/(n-k)$ sigue siendo insesgado para $\sigma^2$: lo único que se pierde es precisión y un grado de libertad por variable. En los hogares, agregar un número de hogar (un índice que no significa nada) mueve el error estándar del ingreso de $0{,}0001608$ a $0{,}0001610$, con $t=0{,}81$ para el coeficiente de ese índice; agregar una variable de ruido normal con semilla 2026 da $t=-0{,}61$ y baja el $R^2$ ajustado de $0{,}60808$ a $0{,}60767$.

*Diagrama: **Omitida frente a irrelevante, en 2 000 muestras.** El modelo verdadero es $y=1+x_1+2x_2+\varepsilon$, con $n=100$ y $x_2$ correlacionada $0{,}6$ con $x_1$, más una $x_3$ sin efecto también correlacionada $0{,}6$ con $x_1$. El modelo correcto estima $1{,}00$ con desviación $0{,}13$; el que omite $x_2$, $2{,}20$ con $0{,}19$ (sesgado: más preciso pero equivocado); el que agrega $x_3$, $1{,}00$ con $0{,}15$ (insesgado, un poco más disperso).* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#03-diagrama-8))

La asimetría resume la sección: omitir una relevante sesga y no se corrige con más datos; incluir una irrelevante solo ensancha. Eso inclina a «mejor que sobre a que falte», pero con límites: con $n$ pequeño cada variable de más cuesta un grado de libertad, y con regresores casi colineales el costo en varianza es enorme (la multicolinealidad, *multicollinearity*, está en [Modelos lineales](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html)). Tampoco es licencia para meter variables hasta que el $R^2$ suba: las variables se eligen con la teoría, no con el $R^2$.

## Forma funcional equivocada: la prueba RESET de Ramsey

El tercer error es la forma. Si la relación verdadera es una curva y se ajusta una recta, los residuos conservan la curvatura. La **prueba RESET** (*regression specification error test*, de Ramsey, 1969) la detecta con una idea sencilla. Los valores ajustados $\hat y=X\hat\beta$ son una combinación lineal de las columnas de $X$, de modo que $\hat y^2$ y $\hat y^3$ no están en su espacio, pero sí aparecerían si la media verdadera fuera una función suave de $X\beta$: su desarrollo de Taylor, $g(X\beta)\approx g_0+g_1X\beta+g_2(X\beta)^2+g_3(X\beta)^3$, incluye esas potencias. Entonces se agregan al modelo y se contrasta, con la F de este capítulo, que sus coeficientes valen cero:

$$
y=X\beta+\gamma_2\hat y^2+\gamma_3\hat y^3+u,\qquad H_0:\gamma_2=\gamma_3=0\quad(J=2).
$$

Es, otra vez, una prueba de restricciones: libre es el modelo con las potencias, restringido el original. Con ninguna curvatura omitida, la F sigue (aproximadamente) una $F_{2,\,n-k-2}$. Si rechaza, la forma está mal; **no** dice cuál es la correcta. Para elegirla se prueban transformaciones (logaritmos, cuadrados, interacciones) o se recurre a pruebas de modelos no anidados como la de Davidson y MacKinnon.

Con los datos del café:

- Hogares, curva de Engel lineal (la forma verdadera de los datos): $F=1{,}92$, $p=0{,}147$. No rechaza.
- Demanda trimestral en niveles: $F=1{,}13$ ($p=0{,}328$). En logaritmos: $F=0{,}85$ ($p=0{,}431$). Ninguna de las dos formas se rechaza, y es una advertencia: RESET no distingue entre dos formas razonables; el log-log del [capítulo 2](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html) se elige por su lectura como elasticidad.
- Hogares en logaritmos, $\ln\text{gasto}\sim\ln\text{ingreso}+\text{personas}$: $F=6{,}99$, $p=0{,}001$. Rechaza: la curva de Engel de estos datos es lineal, y forzar logaritmos deja curvatura en los residuos.

*Diagrama: **RESET, visto en los residuos.** Los residuos contra los valores ajustados de los 600 hogares, con la media por tramos. En la forma lineal (izquierda) la línea es casi plana; en la de logaritmos (derecha) dibuja un arco. RESET cuantifica ese arco con $F=6{,}99$.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#03-diagrama-9))

> **Laboratorio interactivo: RESET: ajusta una recta a datos curvos y mira las potencias de los valores ajustados delatar la forma funcional**
>
> Datos simulados con $y=2+x+c\,x^2+\text{error}$ y semilla 2026, o los hogares reales (lineal o en logaritmos). Mueves la curvatura $c$ y el tamaño $n$ y ves la recta, la curva que resulta de agregar $\hat y^2$ y $\hat y^3$, los residuos con su media por tramos y la F de RESET. ¿Desde qué curvatura la rechaza con $n=150$? ¿Y con $n=60$? ¿Qué porcentaje de falsos positivos esperas con $c=0$?
>
> RESET de Ramsey: se vuelve a regresar y sobre las X de siempre más las potencias 2 y 3 de los valores ajustados, ŷ² y ŷ³, y se contrasta con una F de J = 2 restricciones que sus coeficientes valen cero. Con c = 0 la forma lineal es la correcta y la prueba rechaza el 5 % de las veces, por azar. Con los hogares, la forma lineal (la verdadera) pasa y la de logaritmos (la equivocada) es rechazada.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#03-lab-5

## Cambio estructural: la prueba de Chow

El último error es suponer que los coeficientes valen siempre lo mismo. La demanda de café de 1995 puede no ser la de 2024: nuevos hábitos, un programa público, otra moneda. Un **cambio estructural** (*structural break*) es un cambio de coeficientes en una fecha. La **prueba de Chow** (*Chow test*, 1960) contrasta que los coeficientes de dos períodos son iguales, con una fecha elegida de antemano.

**Proposición 3.9** (la prueba de Chow como F de restricciones). Sean $n_1$ y $n_2$ las observaciones antes y desde la fecha de corte, con $n=n_1+n_2$, y $\text{SCR}_1$, $\text{SCR}_2$ y $\text{SCR}_P$ las sumas de cuadrados de las dos submuestras y de la muestra conjunta («pooled»). Para $H_0:\beta^{(1)}=\beta^{(2)}$ (los $k$ coeficientes iguales),

$$
F=\frac{(\text{SCR}_P-\text{SCR}_1-\text{SCR}_2)/k}{(\text{SCR}_1+\text{SCR}_2)/(n-2k)}\sim F_{k,\,n-2k}\tag{3.6}
$$

bajo $H_0$ y con errores normales de la misma varianza en los dos períodos.

**Demostración · [Proposición 3.9](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#eco03-chow).** El modelo con coeficientes distintos se escribe apilado: $\begin{pmatrix}y_1\\y_2\end{pmatrix}=\begin{pmatrix}X_1&0\\0&X_2\end{pmatrix}\begin{pmatrix}\beta^{(1)}\\\beta^{(2)}\end{pmatrix}+\varepsilon$, con $2k$ parámetros. Su matriz $X^\top X$ es diagonal por bloques, de modo que el MCO del modelo apilado es el MCO de cada submuestra por separado y su suma de cuadrados es $\text{SCR}_L=\text{SCR}_1+\text{SCR}_2$. La hipótesis $\beta^{(1)}=\beta^{(2)}$ es $R\beta=0$ con $R=(I_k\;\,-I_k)$, de $J=k$ filas y rango $k$, y el modelo que la impone es la regresión conjunta, de suma $\text{SCR}_R=\text{SCR}_P$. Se aplica el teorema [Teorema 3.3](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#eco03-f) con $J=k$ y $n-2k$ grados de libertad del modelo libre. $\blacksquare$

∎

La prueba requiere que la varianza del error sea la misma en los dos períodos y que se conozca la fecha. Si solo cambia el intercepto o un coeficiente, se contrasta esa parte con ficticias y una $t$ o una $F$ con $J$ menor. Si la fecha se busca mirando los datos, el estadístico mayor sobre todas las fechas ya no es una $F$ ordinaria: se usan los valores críticos de Andrews (el supremo de las F, *sup-F*) y de Quandt.

Se contrasta la demanda estática del capítulo 2 ($\ln q\sim\ln p+\ln y$ y ficticias trimestrales, $k=6$, $n=120$, F crítica del 5 %: $2{,}18$):

| fecha de corte | $n_1$ y $n_2$ | $F$ | valor $p$ |
|---|---|---|---|
| 2005T1 | 40 y 80 | $1{,}26$ | $0{,}281$ |
| 2010T1 | 60 y 60 | $1{,}82$ | $0{,}103$ |
| 2015T1 | 80 y 40 | $3{,}23$ | $0{,}006$ |

En 2015T1 rechaza. Pero el modelo con que se simularon los datos **no tiene ningún quiebre**: el coeficiente de la demanda de largo plazo es constante. Lo que infla la F es el residuo autocorrelacionado de la regresión estática (**Durbin-Watson**, *Durbin-Watson statistic*, que vale cerca de 2 si los errores no se arrastran y menos si se arrastran: $1{,}019$ aquí), que la prueba de Chow, que supone errores independientes, toma por inestabilidad. Barriendo las fechas, el máximo es $F=6{,}27$ en 2012T4. Es una advertencia general: cuando una prueba de especificación rechaza, la causa puede ser otra falla. El [capítulo 6](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html) vuelve sobre esos residuos, y el [capítulo 8](https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html) los explica con una dinámica omitida.

*Diagrama: **El estadístico de Chow según la fecha del corte.** La curva supera el valor crítico del 5 % ($2{,}18$) en gran parte del rango, con un máximo de $6{,}27$ en 2012T4. Los tres cortes de la tabla están marcados. El modelo verdadero no tiene quiebre: la F alta es un síntoma del residuo autocorrelacionado.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#03-diagrama-10))

> **Laboratorio interactivo: Prueba de Chow: arrastra la fecha del quiebre y mira el estadístico F subir cuando coincide con el cambio verdadero**
>
> Con datos simulados cuyo coeficiente cambia en una fecha oculta (o con la demanda de café real) arrastras la fecha del corte en la gráfica de la F y ves los dos ajustes separados contra el ajuste conjunto. Dosificas el tamaño del quiebre y la autocorrelación del error. Revela la fecha verdadera. ¿Dónde está el máximo? ¿Qué pasa con tamaño 0 y $\rho=0{,}8$?
>
> En los datos simulados, después del quiebre cambian el intercepto y la pendiente (tamaño 0 = no hay quiebre). La F de Chow se calcula para cada fecha; arrastra la línea naranja del gráfico de abajo (o usa el deslizador). Sube el ρ del error con tamaño 0 y mira cuántas fechas «detectan» un quiebre que no existe: el residuo autocorrelacionado infla la prueba (cap. 6). Los datos reales usan lq ~ lp + ly + trimestres.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/03-restricciones-y-especificacion.html#03-lab-4

> **En la práctica.** **Dónde viven estas pruebas.** Las pruebas de restricciones y de especificación son rutina en todo paquete: `statsmodels` ofrece `f_test` y `wald_test` en los resultados de `OLS` y `linear_reset` y `breaks_cusumolsresid` en `statsmodels.stats.diagnostic`; en R, `car::linearHypothesis`, `lmtest::resettest` y `strucchange::sctest` (Chow) hacen lo mismo, y Stata, EViews y gretl las traen en un menú. Los bancos centrales contrastan restricciones de homogeneidad y simetría en sistemas de demanda y de política monetaria; las empresas de consumo masivo, la estabilidad de las elasticidades de precio antes y después de una promoción o de una crisis; y en la evaluación de programas públicos, el cambio estructural en la fecha en que arranca el programa es la pregunta misma.

## Ejercicios

**Ejercicio 3.1** ★☆☆. Con la Cobb-Douglas de las 150 tostadoras ($\text{SCR}_L=3{,}2883$), la restricción falsa $\beta_L+\beta_K=1{,}1$ da $\text{SCR}_R=3{,}9523$. Calcula la $F$, decide al 5 % (crítico $3{,}905$) y dime qué dice el signo de $\hat\beta_L+\hat\beta_K-1{,}1$.

**Pista.** $F=\dfrac{(\text{SCR}_R-\text{SCR}_L)/J}{\text{SCR}_L/(n-k)}$ con $J=1$ y $n-k=147$.

**Solución.** $F=0{,}6640/(3{,}2883/147)=0{,}6640/0{,}022369=29{,}68$, mucho mayor que $3{,}905$: se rechaza. La suma estimada ($1{,}0075$) es menor que $1{,}1$ por $0{,}0925$, unos $5{,}4$ errores estándar ($0{,}0925/0{,}0170$), y $5{,}45^2=29{,}7$: es la $t^2$.

**Ejercicio 3.2** ★☆☆. Con las mismas sumas de cuadrados de la restricción $1{,}1$, calcula $W$, $\text{LR}$ y $\text{LM}$ y verifica el orden.

**Pista.** $x=(\text{SCR}_R-\text{SCR}_L)/\text{SCR}_L$; luego $nx$, $n\ln(1+x)$ y $nx/(1+x)$.

**Solución.** $x=0{,}20194$. $W=150\cdot0{,}20194=30{,}29$; $\text{LR}=150\ln(1{,}20194)=27{,}59$; $\text{LM}=150\cdot0{,}20194/1{,}20194=25{,}20$. Se cumple $30{,}29>27{,}59>25{,}20$, y los tres superan el crítico $3{,}84$.

**Ejercicio 3.3** ★★☆. Demuestra que con $J=1$ la $F$ de restricciones es el cuadrado de la $t$ de la combinación $R\hat\beta$, y que el resultado es el mismo contraste.

**Pista.** Con $J=1$, $R$ es un vector fila y $Q=R(X^\top X)^{-1}R^\top$ es un escalar. La $t$ es $(R\hat\beta-r)/\sqrt{s^2Q}$.

**Solución.** Con $J=1$, $Q$ es un número positivo y $F=(R\hat\beta-r)\,Q^{-1}(R\hat\beta-r)/s^2=(R\hat\beta-r)^2/(s^2Q)=t^2$. Como además $F_{1,m}=t_m^2$ (el cuadrado de una $t$ con $m$ grados de libertad es una $F_{1,m}$), rechazar con $F>F_{1,m;\,0{,}05}$ es lo mismo que rechazar con $|t|>t_{m;\,0{,}025}$.

**Ejercicio 3.4** ★★☆. Usando la identidad $\tilde b_1=b_1+\hat\delta\,b_2$, calcula la elasticidad precio de la demanda sin el ingreso a partir de $b_p=-0{,}3928$, $b_y=0{,}6195$ y $\hat\delta=1{,}0455$ (la pendiente de regresar $\ln y$ sobre $\ln p$ y los trimestres). ¿Cambia el signo? ¿Qué signo esperabas?

**Pista.** La omitida es $\ln y$; la incluida, $\ln p$.

**Solución.** $\tilde b_p=-0{,}3928+0{,}6195\times1{,}0455=-0{,}3928+0{,}6477=+0{,}2549$, que coincide con la regresión sin ingreso ($0{,}2550$). Esperabas un sesgo positivo ($b_y>0$ y $\hat\delta>0$) y la magnitud supera la elasticidad verdadera, así que cambia de signo: parece que la demanda sube con el precio.

**Ejercicio 3.5** ★★☆. Demuestra que, con una sola variable relevante $x_1$ y una irrelevante $x_3$, $\operatorname{Var}(\hat\beta_1)/\operatorname{Var}(\tilde\beta_1)=1/(1-r^2)$, donde $r$ es la correlación de $x_1$ con $x_3$ (las dos con constante). ¿En cuánto crece el error estándar con $r=0{,}6$ y con $r=0{,}9$?

**Pista.** Con constante, $X_1^\top M_2X_1$ es la suma de cuadrados centrada de $x_1$ por $(1-r^2)$.

**Solución.** Con constante y $x_3$ como la única otra columna, $x_1^\top M_2x_1$ es la suma de cuadrados de los residuos de regresar $x_1$ sobre $x_3$ y la constante: $S_{11}(1-r^2)$. Entonces $\operatorname{Var}(\hat\beta_1)=\sigma^2/[S_{11}(1-r^2)]$ y $\operatorname{Var}(\tilde\beta_1)=\sigma^2/S_{11}$; el cociente es $1/(1-r^2)$. Los errores estándar crecen por $1/\sqrt{1-r^2}$: $1{,}25$ con $r=0{,}6$ y $2{,}29$ con $r=0{,}9$.

**Ejercicio 3.6** ★★☆. Un modelo con $k=3$ coeficientes se estima en dos períodos de $n_1=50$ y $n_2=40$ observaciones, con $\text{SCR}_1=0{,}30$, $\text{SCR}_2=0{,}25$ y $\text{SCR}_P=0{,}70$. Calcula la F de Chow y decide al 5 % (crítico de la $F_{3,84}$: $2{,}71$).

**Pista.** Los grados de libertad del denominador son $n-2k=90-6=84$.

**Solución.** $F=\dfrac{(0{,}70-0{,}55)/3}{0{,}55/84}=\dfrac{0{,}05}{0{,}006548}=7{,}64$, con $p=0{,}0001$: se rechaza la estabilidad de los coeficientes.

**Ejercicio 3.7** ★★★. Demuestra que $\text{LM}=n\,R_u^2$, donde $R^2_u$ es el $R^2$ sin centrar de regresar $e_R$ sobre $X$, y expresa LM en función de la $F$ y de $n$, $k$ y $J$.

**Pista.** $R_u^2=e_R^\top P_Xe_R/e_R^\top e_R$ y $e_R^\top P_Xe_R=\text{SCR}_R-\text{SCR}_L$. Luego despeja $x$ de la F.

**Solución.** La regresión de $e_R$ sobre $X$ tiene valores ajustados $P_Xe_R$, así que $R_u^2=e_R^\top P_Xe_R/e_R^\top e_R=(\text{SCR}_R-\text{SCR}_L)/\text{SCR}_R$, y $nR_u^2=\text{LM}$. En función de la $F$: $x=JF/(n-k)$ y $\text{LM}=nx/(1+x)=\dfrac{nJF}{n-k+JF}$. Con las tostadoras, $F=0{,}194$, $J=1$ y $n-k=147$ da $150\cdot0{,}194/147{,}194=0{,}1977$ (con la $F$ sin redondear, $0{,}1978$).

**Ejercicio 3.8** ★★★. Con `eco.py`, usa las tostadoras para contrastar $H_0:\beta_L=0{,}6$ con la F, W, LR y LM, en Python y con las sumas de cuadrados. Luego contrasta con RESET (potencias 2 y 3) la regresión lineal de la producción en niveles contra trabajo y capital, y comenta.

**Pista**

`statsmodels` da `f_test("lL = 0.6")`; el modelo restringido es `lQ - 0.6*lL ~ lK`. Para RESET, `linear_reset(modelo, power=3, use_f=True)`.

**Solución.** Con la hipótesis $\beta_L=0{,}6$ sale $F=0{,}0613$ ($p=0{,}805$), con $W=0{,}0626$, $\text{LR}=0{,}0625$ y $\text{LM}=0{,}0625$ (casi iguales, porque $x=0{,}0004$ es chico). En niveles, `produccion ~ trabajo + capital`, RESET rechaza con claridad ($F=13{,}03$, $p=6{,}2\cdot10^{-6}$): la función de producción es potencial y una forma lineal deja curvatura; en logaritmos no ($F=0{,}50$, $p=0{,}605$).

## Con la IA

### Prompt para la IA: Revisa mi especificación y mis pruebas

```
Te paso un modelo econométrico (variables, signos esperados y qué dice la teoría sobre los coeficientes), su estimación con errores estándar, $n$, $R^2$, la F de significancia global, las F de las restricciones que contrasté con sus sumas de cuadrados, el RESET y una prueba de Chow en una fecha. Dime, en orden: qué restricciones de la teoría faltó contrastar; qué variable omitida podría explicar el signo de un coeficiente, con la dirección del sesgo según el signo de $\beta_2$ y de $\delta$; si agregar una variable cuesta más de lo que sirve; qué dice RESET sobre la forma funcional; y si el rechazo de la prueba de Chow podría deberse a autocorrelación del error y no a un quiebre real. Si falta un dato para concluir, dime cuál.
```

## La idea clave

Una restricción $R\beta=r$ se impone con multiplicadores de Lagrange y $\hat\beta_R=\hat\beta-(X^\top X)^{-1}R^\top Q^{-1}(R\hat\beta-r)$; cuesta $\text{SCR}_R-\text{SCR}_L=(R\hat\beta-r)^\top Q^{-1}(R\hat\beta-r)\ge0$, y la $F$ compara ese costo con la escala del error ($0{,}194$ con las tostadoras: los rendimientos constantes se mantienen). Wald, razón de verosimilitudes y multiplicador de Lagrange son $nx$, $n\ln(1+x)$ y $nx/(1+x)$ con $x=(\text{SCR}_R-\text{SCR}_L)/\text{SCR}_L$, y por eso $W\ge\text{LR}\ge\text{LM}$. Omitir una variable relevante sesga por $\beta_2\delta$ y no se arregla con más datos (de $0{,}003017$ a $0{,}003795$; de $-0{,}393$ a $+0{,}255$); agregar una irrelevante conserva el insesgamiento y paga con varianza. RESET busca curvatura con $\hat y^2$ y $\hat y^3$, y Chow, que es una F con $J=k$, un quiebre en una fecha fija; en ambos, un rechazo puede ser otra falla, como el residuo autocorrelacionado que infla la F de 2015T1 a $3{,}23$.

*Omitir una variable relevante sesga; agregar una irrelevante solo cuesta precisión.*

## Pruébate

### Pruébate

- **¿Qué suma de cuadrados es mayor, la del modelo restringido o la del libre?**
  Respuesta: La restringida, siempre: $\text{SCR}_R-\text{SCR}_L=(R\hat\beta-r)^\top Q^{-1}(R\hat\beta-r)\ge0$.
- **¿Cuándo es la $F$ el cuadrado de una $t$?**
  Respuesta: Cuando hay una sola restricción, $J=1$: $F=t^2$ con la $t$ de la combinación $R\hat\beta$.
- **¿Por qué $W\ge\text{LR}\ge\text{LM}$ en el modelo lineal?**
  Respuesta: Son $nx$, $n\ln(1+x)$ y $nx/(1+x)$, y $x/(1+x)\le\ln(1+x)\le x$ para $x\ge0$.
- **¿De qué depende el sesgo por omitir una variable?**
  Respuesta: Del efecto de la omitida ($\beta_2$) por cuánto se mueve con la incluida ($\delta$): su signo es el producto de los dos signos; si alguno vale cero, no hay sesgo.
- **¿Qué cuesta incluir una variable irrelevante?**
  Respuesta: El estimador sigue insesgado, pero su varianza sube por el factor $1/(1-R^2_{1\cdot2})$, y se pierde un grado de libertad.
- **¿Qué contrasta RESET y qué no dice?**
  Respuesta: Que las potencias de los valores ajustados no agregan nada ($J=2$); si rechaza, la forma funcional está mal, pero no dice cuál es la correcta.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es la prueba CUSUM (*cumulative sum*, suma acumulada) de estabilidad de coeficientes y qué ventaja tiene sobre la de Chow cuando no se conoce la fecha del quiebre?
   Pista: busca «CUSUM test recursive residuals Brown Durbin Evans».
2. ¿Cómo se calculan los valores críticos de la prueba del supremo de la F (Quandt-Andrews) cuando la fecha del quiebre es desconocida?
   Pista: busca «Andrews 1993 supF test critical values structural change unknown date».
3. ¿Qué es la prueba J de Davidson y MacKinnon y cuándo reemplaza a RESET para elegir entre dos formas funcionales?
   Pista: busca «Davidson MacKinnon J test non-nested models».
4. ¿Cómo se calcula la prueba de Wald cuando la restricción no es lineal, con el método delta?
   Pista: busca «Wald test nonlinear restrictions delta method».
5. ¿Qué dice el criterio de información de Akaike (AIC, *Akaike information criterion*) sobre si una variable «sobra», frente a una prueba t?
   Pista: busca «AIC model selection nested models likelihood ratio».

## Para saber más

### Para saber más

- [Econometrics with R](https://www.econometrics-with-r.org/) · libro de libre acceso con los modelos y las pruebas de este capítulo en R, en inglés
- [Ramsey RESET test](https://en.wikipedia.org/wiki/Ramsey_RESET_test) · la prueba y su historia, en inglés
- [Chow test](https://en.wikipedia.org/wiki/Chow_test) · la prueba de cambio estructural y sus variantes, en inglés
- [Omitted-variable bias](https://en.wikipedia.org/wiki/Omitted-variable_bias) · la fórmula del sesgo y sus ejemplos, en inglés
- [Wald, razón de verosimilitudes y multiplicador de Lagrange en Wikipedia](https://en.wikipedia.org/wiki/Likelihood-ratio_test) · las tres pruebas clásicas, en inglés
- [f_test en statsmodels](https://www.statsmodels.org/stable/generated/statsmodels.regression.linear_model.RegressionResults.f_test.html) · la F de restricciones en Python
- [linear_reset en statsmodels](https://www.statsmodels.org/stable/generated/statsmodels.stats.diagnostic.linear_reset.html) · RESET en Python, la función de la práctica del curso
- [linearHypothesis en car](https://www.rdocumentation.org/packages/car/topics/linearHypothesis) · la función de R de la práctica, con ejemplos
