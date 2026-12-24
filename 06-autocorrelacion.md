---
titulo: "Autocorrelación de los errores"
curso: "Econometría"
posicion: "Capítulo 06 de 12"
url: https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
---

# Autocorrelación de los errores

*La demanda estática de café del país inventado, estimada con 120 trimestres, da una elasticidad precio de −0,393 con error estándar 0,0254. Pero sus residuos no son ruido: el de un trimestre se parece al anterior (correlación 0,489), el estadístico de Durbin-Watson vale 1,019 (con errores independientes rondaría 2) y la prueba de Breusch-Godfrey rechaza con LM = 28,79 (el estadístico del multiplicador de Lagrange, *Lagrange multiplier*). Este capítulo explica por qué la autocorrelación hace mentir al error estándar (un intervalo ingenuo del 95 % cubre apenas el 66 % si los errores y el regresor tienen memoria de 0,8), deduce la matriz de covarianzas de un error **AR(1)**, la prueba de **Durbin-Watson** con su zona de indecisión, la de **Breusch-Godfrey** como $nR^2$, los estimadores de **Cochrane-Orcutt** y **Prais-Winsten** (con la matriz $P$ completa) y los errores estándar de **Newey-West** (0,0338 con cuatro rezagos). La lección central: aquí la autocorrelación avisa de una dinámica omitida, y Cochrane-Orcutt, que la «corrige», acaba estimando el corto plazo.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html.

El material de Matemática está en proceso de curado: puede tener errores.

El [cap. 5](https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html) trató la primera forma de $\Omega$: varianzas distintas con errores independientes. Aquí viene la segunda, la que domina en series de tiempo: los errores **no son independientes** y cada uno arrastra algo del anterior. La versión estadística, con las ventas de viviendas ordenadas por fecha, está en [Modelos lineales](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html); este capítulo usa la demanda de café del [cap. 2](https://aaramirez.github.io/mate-econometria/02-modelo-lineal-con-k-variables.html), estimada con los 120 trimestres de 1995 a 2024, $lq_t=\beta_0+\beta_1\,lp_t+\beta_2\,ly_t+\text{trimestres}+\varepsilon_t$, con $lq$, $lp$ y $ly$ los logaritmos del consumo, el precio y el ingreso. Todo es ficticio. MCO (*ordinary least squares*, mínimos cuadrados ordinarios) da $\hat\beta_1=-0{,}3928$ y $\hat\beta_2=0{,}6195$, con $\hat\sigma=0{,}0204$.

> **Imagínalo así.** Un termómetro que se demora. Si el de hoy marca lo que marcó ayer más una pequeña corrección, los errores de lectura se acumulan en rachas: tres días leyendo de más, cuatro de menos. Contar cada lectura como un dato independiente es creer que se tiene más información de la que hay, y los intervalos salen demasiado angostos. Es lo que ocurre con residuos que se parecen al anterior: cada trimestre cuenta como medio dato nuevo, no como uno entero.

## Naturaleza y causas: inercia, variables omitidas y especificación dinámica

**Definición 6.1** (autocorrelación). Hay **autocorrelación** (*autocorrelation*, *serial correlation*) cuando $\operatorname{Cov}(\varepsilon_t,\varepsilon_s)\ne0$ para algún $t\ne s$, es decir, cuando $\operatorname{Var}(\varepsilon\mid X)=\sigma^2\Omega$ con $\Omega$ no diagonal. Es **positiva** si errores vecinos tienen el mismo signo (rachas) y **negativa** si alternan.

Como en el cap. 5, MCO sigue siendo insesgado (con regresores estrictamente exógenos) pero deja de ser eficiente y su error estándar usual es el equivocado. Hay tres causas, y distinguirlas decide el remedio.

- **Inercia.** Muchas variables económicas se mueven despacio: el consumo, el empleo, el producto. Un choque que las desvía de su nivel esperado dura varios períodos, y el error de un trimestre hereda parte del anterior.
- **Variable omitida.** Si algo que importa y que cambia despacio queda fuera (una preferencia, una regulación, la competencia), su efecto pasa al error y el error hereda su persistencia. Una variable omitida con tendencia produce residuos que ondulan alrededor de cero.
- **Especificación dinámica.** Si el consumo de hoy depende de su valor de ayer y el modelo estático lo ignora, el término omitido $\phi\,lq_{t-1}$ va al error, que hereda la persistencia de $lq$. Ahí es una **dinámica omitida**, y es el caso de este capítulo.

También hay causas «de fabricación»: datos suavizados o interpolados, medias móviles o una forma funcional equivocada (una curva ajustada con una recta deja residuos en rachas).

*Diagrama: **Los residuos de la demanda estática.** Los 120 residuos de 1995T1 a 2024T4, con la banda de dos desviaciones estimadas. En azul y rojo, las rachas de cuatro o más trimestres seguidos con el mismo signo. Si los errores fueran independientes se esperarían unos 59 cambios de signo en 119 pasos; hay 45. La autocorrelación del primer rezago es 0,489 y Durbin-Watson, 1,019.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#06-diagrama-1))

*Diagrama: **Cada residuo contra el anterior, y el correlograma.** A la izquierda, $e_t$ contra $e_{t-1}$: la nube sube con pendiente 0,49. A la derecha, las autocorrelaciones de 1 a 12 rezagos con la banda de $\pm1{,}96/\sqrt{120}=\pm0{,}179$: las dos primeras salen de la banda (0,487 y 0,226) y decaen como $0{,}49^h$ (puntos verdes), el patrón de un AR(1).* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#06-diagrama-2))

## Errores AR(1) y su matriz de covarianzas

El esquema más usado es el **autorregresivo de primer orden**, AR(1): $\varepsilon_t=\rho\,\varepsilon_{t-1}+u_t$ con $|\rho|<1$ y $u_t$ ruido blanco de varianza $\sigma_u^2$ ([Series de tiempo](https://aaramirez.github.io/mate-series-de-tiempo/04-ar-y-ma.html)).

**Proposición 6.2** (covarianzas de un error AR(1)). Si $\varepsilon_t=\rho\varepsilon_{t-1}+u_t$, con $u_t$ ruido blanco de varianza $\sigma_u^2$ no correlacionado con $\varepsilon_s$ para $s<t$, y el proceso es estacionario ($|\rho|<1$), entonces

$$
\operatorname{Var}(\varepsilon_t)=\frac{\sigma_u^2}{1-\rho^2},\qquad\operatorname{Cov}(\varepsilon_t,\varepsilon_{t-h})=\rho^{\,h}\,\frac{\sigma_u^2}{1-\rho^2}.\tag{6.1}
$$

Es decir, $\operatorname{Var}(\varepsilon)=\sigma_\varepsilon^2\,\Omega$ con $\Omega_{ij}=\rho^{|i-j|}$ y $\sigma_\varepsilon^2=\sigma_u^2/(1-\rho^2)$.

**Demostración · [Proposición 6.2](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#eco06-ar1).** Por estacionariedad $\operatorname{Var}(\varepsilon_t)=\operatorname{Var}(\varepsilon_{t-1})=\gamma_0$. Tomando varianza en la definición, y como $u_t$ no se correlaciona con $\varepsilon_{t-1}$, $\gamma_0=\rho^2\gamma_0+\sigma_u^2$, de donde $\gamma_0=\sigma_u^2/(1-\rho^2)$. Multiplicando la definición por $\varepsilon_{t-h}$ ($h\ge1$) y tomando esperanza, $\gamma_h=\rho\gamma_{h-1}+E(u_t\varepsilon_{t-h})=\rho\gamma_{h-1}$, porque $u_t$ no se correlaciona con el pasado. Iterando, $\gamma_h=\rho^h\gamma_0$. $\blacksquare$

∎

Dos consecuencias. La memoria se pierde geométricamente: con $\rho=0{,}5$ la correlación a dos pasos es $0{,}25$; con $\rho=0{,}9$ es $0{,}81$ y todavía vale $0{,}59$ a cinco pasos. Y la varianza del error, $\sigma_\varepsilon^2$, es mayor que la de la innovación: con $\sigma_u=0{,}01$ y $\rho=0{,}9$ es $0{,}01^2/0{,}19=5{,}26\cdot10^{-4}$ (desviación $0{,}0229$, 2,3 veces $\sigma_u$).

*Diagrama: **La matriz $\Omega$ de un AR(1).** Correlaciones de seis errores consecutivos, como mapa de calor. Con $\rho=0{,}5$ (izquierda) cada paso corta la correlación a la mitad; con $\rho=0{,}9$ (derecha) casi no cae: $1$, $0{,}90$, $0{,}81$, $0{,}73$, $0{,}66$, $0{,}59$. La matriz es constante a lo largo de cada diagonal: depende solo de la distancia $|i-j|$.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#06-diagrama-3))

### Por qué miente el error estándar

Con regresor $x_t$ también autocorrelacionado (con coeficiente $\rho_x$), la varianza de la pendiente de MCO es, para $n$ grande y aproximadamente,

$$
\operatorname{Var}(\hat\beta_1)\approx\frac{\sigma_\varepsilon^2}{S_{xx}}\cdot\frac{1+\rho\,\rho_x}{1-\rho\,\rho_x},\tag{6.2}
$$

donde $S_{xx}=\sum(x_t-\bar x)^2$. La fórmula clásica estima solo $\sigma_\varepsilon^2/S_{xx}$ y se pierde el factor. La razón: $\operatorname{Var}\bigl(\sum d_t\varepsilon_t\bigr)=\sum_t\sum_sd_td_s\gamma_{|t-s|}$ con $d_t=x_t-\bar x$; si $x$ y $\varepsilon$ ondulan juntos, los productos $d_td_s$ y $\gamma_{|t-s|}$ tienen el mismo signo en muchos pares y se suman, en lugar de cancelarse. Con $\rho=\rho_x=0{,}8$ el factor es $1{,}64/0{,}36=4{,}56$: la desviación real es $2{,}1$ veces la que anuncia la fórmula y el intervalo ingenuo del 95 % cubre solo el $P(|Z|<1{,}96/2{,}13)=64\,\%$ (66 % en la simulación del laboratorio, con $n=100$). Con $\rho=0{,}5$ y $\rho_x=0{,}8$ el factor es $1{,}4/0{,}6=2{,}33$ y la cobertura baja al $80\,\%$.

Si la autocorrelación es positiva y el regresor también, el error estándar ingenuo **se queda corto** (lo normal en economía: casi todo es persistente). Si fueran de signos opuestos, se pasaría.

> **Laboratorio interactivo: Mueve ρ del error AR(1): mira los residuos ondular, el Durbin-Watson alejarse de 2 y la cobertura caer**
>
> Con el deslizador de ρ (de −0,9 a 0,95) y el tamaño de la muestra, el laboratorio simula y = 1 + 2x + u, con x autocorrelacionado en 0,8, y muestra los residuos en el tiempo, su autocorrelación r₁, el Durbin-Watson de la muestra y, con 400 muestras nuevas, el histograma de la pendiente con la curva que anuncia el error estándar ingenuo y la real, y la cobertura del intervalo ingenuo y del de Newey-West. Antes de moverlo, apuesta qué fracción de intervalos del 95 % cubre el valor verdadero con ρ = 0,8. ¿Qué pasa con la cobertura cuando ρ es negativo? ¿Cuánto vale el Durbin-Watson medio comparado con 2(1 − ρ)? ¿Corrige Newey-West del todo?
>
> Modelo: y = 1 + 2·x + u, con x = AR(1) de coeficiente 0,8 (un regresor con memoria, como el precio o el ingreso) y u = AR(1) de coeficiente ρ. La cobertura sale de 400 muestras nuevas; Newey-West usa L = 4 rezagos, el valor del capítulo (la regla 0,75·n^(1/3) da 3,5 con n = 100 y 3,7 con n = 120: se redondea a 4).
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#06-lab-1

## La prueba de Durbin-Watson y su zona de indecisión

Con los residuos de MCO $e_1,\dots,e_n$ en orden temporal, el estadístico de **Durbin-Watson** (*Durbin-Watson statistic*) es

$$
d=\frac{\sum_{t=2}^n(e_t-e_{t-1})^2}{\sum_{t=1}^ne_t^2}.\tag{6.3}
$$

**Proposición 6.3** (Durbin-Watson ≈ 2(1 − ρ̂)). Sea $r_1=\sum_{t=2}^ne_te_{t-1}\big/\sum_{t=1}^ne_t^2$. Entonces $d=2(1-r_1)-\dfrac{e_1^2+e_n^2}{\sum e_t^2}$, de modo que $d\approx2(1-r_1)$ con $0\le d\le4$ en esencia: cerca de 2 no hay autocorrelación, cerca de 0 es positiva y fuerte, cerca de 4 es negativa y fuerte.

**Demostración · [Proposición 6.3](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#eco06-dw).** Se desarrolla el cuadrado: $\sum_{t=2}^n(e_t-e_{t-1})^2=\sum_{t=2}^ne_t^2+\sum_{t=2}^ne_{t-1}^2-2\sum_{t=2}^ne_te_{t-1}$. Pero $\sum_{t=2}^ne_t^2=S-e_1^2$ y $\sum_{t=2}^ne_{t-1}^2=S-e_n^2$, con $S=\sum_{t=1}^ne_t^2$. Entonces el numerador es $2S-e_1^2-e_n^2-2\sum e_te_{t-1}$, y dividiendo entre $S$ sale la fórmula. Como $e_1^2+e_n^2$ es un término de dos datos entre $n$, se pierde con $n$ grande. $\blacksquare$

∎

Con los residuos de la demanda, $r_1=0{,}489$ y $d=1{,}019$, casi exactamente $2(1-0{,}489)=1{,}022$. De ahí la lectura: $\hat\rho\approx1-d/2=0{,}49$.

*Diagrama: **Durbin-Watson contra la autocorrelación estimada.** En 500 muestras simuladas de 100 observaciones con errores AR(1) de $\rho$ entre $-0{,}9$ y $0{,}97$ (semilla 2026), los puntos caen sobre la recta $d=2(1-\hat\rho)$. A la derecha, la lectura: cerca de 2, nada; cerca de 0, autocorrelación positiva; cerca de 4, negativa.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#06-diagrama-4))

### La zona de indecisión

Bajo la nula $\rho=0$ la distribución de $d$ **depende de $X$**: los residuos son $e=M\varepsilon$ con $M=I-X(X^\top X)^{-1}X^\top$, y el $d$ de cada muestra es un cociente de formas cuadráticas cuya distribución depende de los valores propios de $MA$, con $A$ la matriz de diferencias, y esos cambian con los regresores. Por eso no hay una tabla única de valores críticos. Durbin y Watson (1950 y 1951) demostraron que, para cada $n$ y $k$, el $d$ de cualquier $X$ queda **entre dos estadísticos** que no dependen de $X$, de modo que su valor crítico queda entre dos cotas tabuladas, $d_L$ y $d_U$ (se enuncia sin demostración):

- si $d<d_L$ se rechaza $H_0\colon\rho=0$ a favor de $\rho>0$;
- si $d>d_U$ no se rechaza;
- si $d_L\le d\le d_U$, **la prueba no concluye**.

Para autocorrelación negativa se usa $4-d$ en lugar de $d$. Con $n=120$ y $k=6$ parámetros, al 5 %: $d_L=1{,}616$ y $d_U=1{,}790$. La demanda tiene $d=1{,}019$, muy por debajo de $d_L$: se rechaza (con $n=120$ `R` calcula el valor $p$ con una aproximación normal, $3\cdot10^{-8}$, y el exacto es $4\cdot10^{-9}$). La zona de indecisión se estrecha al crecer $n$ y se ensancha con $k$.

*Diagrama: **Las zonas de Durbin-Watson para la demanda.** El eje de 0 a 4 con $d_L=1{,}616$, $d_U=1{,}790$, $4-d_U=2{,}210$ y $4-d_L=2{,}384$, y el $d$ observado, 1,019, en la zona de rechazo. Abajo, cómo se estrecha la zona con $n$ (con $k=6$): de $1{,}23$–$1{,}79$ con 40 observaciones a $1{,}72$–$1{,}82$ con 200.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#06-diagrama-5))

> **Laboratorio interactivo: Zona de indecisión: mira dónde cae el estadístico de Durbin-Watson frente a dL y dU para distintos n y k**
>
> Con los deslizadores de n (de 15 a 200), de k (de 2 a 8) y de la autocorrelación verdadera ρ, y con un deslizador del propio estadístico d (de 0 a 4) que lo mueve a mano, el laboratorio dibuja el eje de 0 a 4 con las zonas de rechazo, de indecisión y de no rechazo, simula una muestra y marca su $d$ (o el que fijes con el deslizador de d, con la zona en que cae), y con 300 muestras muestra qué fracción cae en cada zona. El botón «La demanda del café» fija n = 120, k = 6 y el $d$ de 1,019. ¿Qué fracción cae en la zona de indecisión con n = 20 y ρ = 0,3? ¿Y con n = 200? ¿A partir de qué ρ rechaza casi siempre?
>
> Mueve el deslizador d y mira en qué zona cae el estadístico frente a dL y dU; al cambiar n, k, ρ o la semilla vuelve el d de una muestra simulada. Las cotas dL y dU (5 %) son las exactas con constante, calculadas con el método de Imhof; para n y k que no están en las tablas se usa la tabla más cercana. La simulación usa regresores normales independientes y errores AR(1); mira cuántas veces el resultado cae en la zona de indecisión.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#06-lab-2

La prueba tiene límites que explican por qué existe la siguiente. Exige **regresores no estocásticos o estrictamente exógenos**: si la dependiente rezagada es un regresor, $d$ se sesga hacia 2 y pierde potencia. Solo ve la autocorrelación de **primer orden**. Y tiene la zona de duda.

## La prueba de Breusch-Godfrey

La prueba de **Breusch-Godfrey** (*Breusch-Godfrey test*) no tiene ninguna de esas limitaciones. Contrasta $H_0$: no hay autocorrelación hasta el orden $p$ en el modelo $\varepsilon_t=\rho_1\varepsilon_{t-1}+\dots+\rho_p\varepsilon_{t-p}+u_t$.

**Teorema 6.4** (Breusch-Godfrey como nR² (se enuncia, con la idea)). Sea $R^2$ el coeficiente de determinación de la regresión de $e_t$ sobre los **regresores originales** $x_t$ y los residuos rezagados $e_{t-1},\dots,e_{t-p}$ (con ceros para los que no existen). Bajo $H_0$ y con regresores predeterminados (incluida la dependiente rezagada), el estadístico $LM=nR^2$ tiene distribución asintótica $\chi^2_p$.

*Idea.* Es el contraste del multiplicador de Lagrange: se estima el modelo restringido ($\rho_j=0$, es decir, MCO), y el puntaje respecto de $\rho_j$ evaluado ahí es proporcional a $\sum_te_te_{t-j}$ (la covarianza muestral de los residuos con su rezago $j$). Como en la prueba de Breusch-Pagan del [cap. 5](https://aaramirez.github.io/mate-econometria/05-heterocedasticidad.html), la forma cuadrática del puntaje con su matriz de información equivale a $n$ por el $R^2$ de una regresión auxiliar, **y esa regresión debe incluir $X$**: si la dependiente rezagada es regresor, $e_{t-1}$ está correlacionado con $X$, y al dejar $X$ en la auxiliar se mide solo lo que de $e_{t-1}$ los regresores no explican. Con $X$ en la auxiliar la prueba sigue siendo válida. La demostración completa está en Breusch (1978) y Godfrey (1978).

Con la demanda, la auxiliar con un rezago da $R^2=0{,}2399$ y $LM=120\cdot0{,}2399=28{,}79$ contra $3{,}84$ ($p=8\cdot10^{-8}$); el coeficiente de $e_{t-1}$ es $0{,}492$ ($t=5{,}97$), casi la $\hat\rho$ de Durbin-Watson. Con cuatro rezagos $LM=31{,}51$ contra $9{,}49$ ($p=2{,}4\cdot10^{-6}$): como la mayor parte la aporta el primero, subir de 1 a 4 casi no añade.

*Diagrama: **Breusch-Godfrey, paso a paso.** MCO, residuos, regresión auxiliar de $e_t$ sobre los regresores y $p$ rezagos, $LM=nR^2$ y comparación con la $\chi^2_p$. Con la demanda: $LM=28{,}79$ con un rezago y $31{,}51$ con cuatro.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#06-diagrama-6))

Una situación real en estos datos muestra para qué sirve. Si a la demanda sin ficticias se le agrega la dependiente rezagada ($lq_t$ sobre $lq_{t-1}$, $lp_t$ y $ly_t$, con 119 datos), el coeficiente de $lq_{t-1}$ es $0{,}541$ y Durbin-Watson sube a $1{,}709$, un valor que apenas rozaría la zona de duda y que una lectura apurada tomaría por inofensivo. Breusch-Godfrey con un rezago da $LM=12{,}65$ ($p=0{,}0004$): rechaza. Y cuando se incluyen las ficticias de trimestre, $d=2{,}166$ y Breusch-Godfrey da $p=0{,}194$: ahí sí desaparece la autocorrelación, como verá el [cap. 8](https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html). En simulación (500 muestras de 100 datos, $\phi=0{,}5$, $\rho=0{,}2$, semilla 2026) Breusch-Godfrey rechaza el $32\,\%$ de las veces y Durbin-Watson (con $d<d_L$) el $26\,\%$, y el $d$ medio es $1{,}75$ en lugar de $2(1-0{,}2)=1{,}6$; con $\rho=0$ y $\phi=0{,}6$, Durbin-Watson rechaza apenas el $1{,}4\,\%$, lejos del $5\,\%$ nominal.

> **Laboratorio interactivo: Breusch-Godfrey frente a Durbin-Watson: agrega la dependiente rezagada como regresor y mira cuál de las dos pruebas sigue sirviendo**
>
> Con los deslizadores de φ (la memoria de la dependiente) y de ρ (la autocorrelación del error), el laboratorio simula 500 muestras de y_t = φ y_(t−1) + x_t + u_t con u autocorrelacionado, estima y sobre y_(t−1) y x, y compara la fracción de muestras en que rechazan Durbin-Watson y Breusch-Godfrey, el Durbin-Watson medio contra 2(1 − ρ) y el φ estimado contra el verdadero. ¿Con φ = 0,5 y ρ = 0,2, cuál prueba rechaza más? ¿Cuánto se sesga φ? ¿Qué pasa con ρ = 0?
>
> Modelo: y_t = φ·y_(t−1) + 1·x_t + u_t, con u = AR(1) de coeficiente ρ, n = 100, x normal, 500 muestras. Se estima y sobre y_(t−1) y x. Durbin-Watson rechaza si DW < dL (1,634 para n = 100, k = 3; no cuenta la zona de indecisión, así que es conservadora); Breusch-Godfrey, si su valor p es menor que 0,05.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#06-lab-3

## Estimación de Cochrane-Orcutt y de Prais-Winsten

Si los errores son AR(1) con $\rho$ conocida, el modelo se vuelve esférico con una transformación, y es el caso de MCG (*generalized least squares*, mínimos cuadrados generalizados) del [cap. 4](https://aaramirez.github.io/mate-econometria/04-minimos-cuadrados-generalizados.html). Con $\varepsilon_t=\rho\varepsilon_{t-1}+u_t$,

$$
y_t-\rho\,y_{t-1}=\beta_0(1-\rho)+\beta_1(x_t-\rho\,x_{t-1})+u_t,\qquad t=2,\dots,n,\tag{6.4}
$$

con errores $u_t$ ruido blanco: MCO sobre los datos transformados es MCG, y es el mejor estimador lineal insesgado. Pero $\rho$ no se conoce. El procedimiento de **Cochrane-Orcutt** (*Cochrane-Orcutt*, 1949) lo estima en ciclo:

1. MCO sobre los datos originales; residuos $e_t$.
2. $\hat\rho=\sum_{t\ge2}e_te_{t-1}\big/\sum_{t\ge2}e_{t-1}^2$ (regresión de $e_t$ sobre $e_{t-1}$).
3. Se transforma $y_t-\hat\rho\,y_{t-1}$ y $x_t-\hat\rho\,x_{t-1}$ y se estima por MCO con $n-1$ datos.
4. Con los coeficientes nuevos se recalculan los residuos **de la ecuación original** y se repite desde 2 hasta que $\hat\rho$ no cambie.

El inconveniente es la **primera observación**: no hay $y_0$ y se pierde. En muestras chicas pesa; en 120 trimestres, poco.

**Proposición 6.5** (la transformación de Prais-Winsten). Sea $P$ la matriz de $n\times n$ con primera fila $\bigl(\sqrt{1-\rho^2},0,\dots,0\bigr)$ y, para $t\ge2$, fila $t$ con $-\rho$ en la columna $t-1$ y $1$ en la columna $t$. Si $\varepsilon$ es AR(1) estacionario con $\operatorname{Var}(\varepsilon)=\sigma_\varepsilon^2\Omega$, entonces $P\Omega P^\top=(1-\rho^2)I$, es decir, $\Omega^{-1}=P^\top P/(1-\rho^2)$, y $P\varepsilon$ tiene varianza $\sigma_u^2I$.

**Demostración · [Proposición 6.5](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#eco06-pw).** Sea $\varepsilon^*=P\varepsilon$. Para $t\ge2$, $\varepsilon^*_t=\varepsilon_t-\rho\varepsilon_{t-1}=u_t$, con varianza $\sigma_u^2$. Para $t=1$, $\varepsilon^*_1=\sqrt{1-\rho^2}\,\varepsilon_1$ con varianza $(1-\rho^2)\sigma_u^2/(1-\rho^2)=\sigma_u^2$, por [(6.1)](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#eq:eco06-ar1). Falta que no se correlacionen: para $t\ge2$ y $s<t$, $\operatorname{Cov}(u_t,\varepsilon_s)=0$ porque $u_t$ no se correlaciona con el pasado; como $\varepsilon^*_s$ es combinación de $\varepsilon_s$ y $\varepsilon_{s-1}$, $\operatorname{Cov}(u_t,\varepsilon^*_s)=0$ para $s<t$. Entonces $\operatorname{Var}(\varepsilon^*)=\sigma_u^2I$. Como $\operatorname{Var}(\varepsilon^*)=P\operatorname{Var}(\varepsilon)P^\top=\sigma_\varepsilon^2P\Omega P^\top$ y $\sigma_\varepsilon^2=\sigma_u^2/(1-\rho^2)$, resulta $P\Omega P^\top=(1-\rho^2)I$. $\blacksquare$

∎

Con la matriz $P$, **Prais-Winsten** (1954) aplica MCO al modelo transformado $Py=PX\beta+P\varepsilon$ con **los $n$ datos**: es el MCG de verdad (teorema de Aitken, [cap. 4](https://aaramirez.github.io/mate-econometria/04-minimos-cuadrados-generalizados.html)), con $\hat\rho$ en lugar de $\rho$. La primera observación entra multiplicada por $\sqrt{1-\hat\rho^2}$. **Cochrane-Orcutt es lo mismo sin la primera fila.**

*Diagrama: **La matriz $P$ de Prais-Winsten con $\rho=0{,}9$.** Primera fila: $\sqrt{1-0{,}81}=0{,}436$ y ceros; las demás, $-0{,}9$ en la diagonal anterior y $1$ en la actual. A la derecha, el efecto sobre los datos: $y_1$ se multiplica por 0,436 y los demás se reemplazan por $y_t-\rho y_{t-1}$. Cuadro verde: por qué los errores quedan con varianza $\sigma_u^2$ y sin correlación.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#06-diagrama-7))

*Diagrama: **Cochrane-Orcutt iterado.** El ciclo (MCO, residuos, $\hat\rho$, transformar) a la izquierda y, a la derecha, $\hat\rho$ en cada iteración con la demanda del café: $0{,}489$, $0{,}628$, $0{,}743$, $0{,}834$, $0{,}881$, $0{,}895$, hasta $0{,}900$. La elasticidad precio pasa de $-0{,}29$ a $-0{,}015$ y la del ingreso de $0{,}56$ a $0{,}382$.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#06-diagrama-8))

### Qué estima Cochrane-Orcutt aquí

Aplicado a la demanda estática, el procedimiento no se detiene en $0{,}49$: $\hat\rho$ sube con cada vuelta ($0{,}489$; $0{,}628$; $0{,}743$; $0{,}834$; $0{,}881$; $0{,}895$) hasta $0{,}900$, y los coeficientes se mueven con él: elasticidad precio $-0{,}0154$ (error estándar $0{,}0471$) y de ingreso $0{,}3822$ ($0{,}0825$). Prais-Winsten con ese $\hat\rho$ da $-0{,}0146$ y $0{,}3953$. El valor de Durbin-Watson de la regresión transformada es $2{,}25$: la autocorrelación desapareció.

Pero el precio se fue a cero. ¿Qué pasó? La demanda estática estima una relación de **nivel** y omite la dinámica (el consumo de hoy depende del de ayer). Un $\hat\rho=0{,}9$ cercano a 1 transforma la ecuación en algo parecido a **primeras diferencias**, $\Delta lq_t=\beta_1\Delta lp_t+\beta_2\Delta ly_t+u_t$, que relaciona los cambios de trimestre a trimestre. Eso es el **corto plazo**, y el corto plazo del ingreso es $0{,}38$ (el modelo con que se simularon los datos tiene $0{,}40$: parecido). El precio da casi cero porque en el corto plazo el precio y el consumo se determinan juntos (simultaneidad), que es el tema del [cap. 9](https://aaramirez.github.io/mate-econometria/09-ecuaciones-simultaneas.html): la elasticidad de corto plazo del precio sale sesgada hacia cero.

Esa es la lección del capítulo. Una autocorrelación fuerte no es una molestia que se quita con una transformación: es un **aviso de que al modelo le falta algo**. Cuando lo que falta es la dinámica, Cochrane-Orcutt impone una restricción falsa (que los coeficientes de los rezagos sean $-\rho$ por los contemporáneos, la «restricción de factor común») y termina estimando otra cosa. El [cap. 8](https://aaramirez.github.io/mate-econometria/08-modelos-dinamicos.html) estima un modelo dinámico (ARDL, *autoregressive distributed lag*, autorregresivo con rezagos distribuidos) que sí agrega el rezago: da una elasticidad de largo plazo del precio de $-0{,}451$ y del ingreso de $0{,}656$, cerca de los valores verdaderos ($-0{,}45$ y $0{,}70$), y residuos sin autocorrelación.

*Diagrama: **La lección.** A la izquierda, las dos elasticidades según el método: MCO estático ($-0{,}393$ y $0{,}620$), Cochrane-Orcutt ($-0{,}015$ y $0{,}382$, el corto plazo), el modelo dinámico del cap. 8 (ARDL) en el largo plazo ($-0{,}451$ y $0{,}656$) y los valores con que se simularon los datos. A la derecha, la autocorrelación de los residuos del modelo estático (0,487 en el primer rezago) y del dinámico (cerca de cero): al agregar la dinámica, la autocorrelación desaparece.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#06-diagrama-9))

> **Laboratorio interactivo: Cochrane-Orcutt paso a paso: mira converger la estimación de ρ**
>
> Con los botones «Siguiente iteración», «Hasta converger» y «Reiniciar», el laboratorio recorre el ciclo de Cochrane-Orcutt con la demanda del café: en cada iteración muestra $\hat\rho$ y las elasticidades precio e ingreso con su error estándar y el Durbin-Watson de la regresión, y al converger compara con Prais-Winsten. ¿Cuántas iteraciones se necesitan para que $\hat\rho$ cambie menos de 0,001? ¿Qué le pasa a la elasticidad precio? ¿Por qué sube $\hat\rho$ en cada vuelta en lugar de quedarse en 0,49?
>
> Iteración 0 es MCO sobre los datos originales. En cada vuelta: se estima ρ con los residuos de la anterior, se transforma y_t − ρ y_(t−1), x_t − ρ x_(t−1) y se estima otra vez por MCO (n − 1 = 119 trimestres). Los 120 datos son los de la tabla trimestral.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#06-lab-4

## Errores estándar de Newey-West

Cuando no se quiere modelar la autocorrelación (o no se sabe si es AR(1)), se hace lo mismo que en el cap. 5: se acepta MCO y se corrige **solo el error estándar**. El estimador sándwich necesita ahora el relleno $\operatorname{Var}\bigl(\sum x_t\varepsilon_t\bigr)=\sum_t\sum_sE(\varepsilon_t\varepsilon_sx_tx_s^\top)$, que ya no es una suma de $n$ términos sino una de $n^2$: las covarianzas entre observaciones vecinas cuentan. Newey y West (1987) proponen estimarlo con las covarianzas muestrales hasta el rezago $L$, pesadas con el núcleo de Bartlett:

$$
\widehat S=\widehat\Gamma_0+\sum_{j=1}^L\Bigl(1-\frac{j}{L+1}\Bigr)\bigl(\widehat\Gamma_j+\widehat\Gamma_j^\top\bigr),\qquad\widehat\Gamma_j=\sum_{t=j+1}^ne_te_{t-j}\,x_tx_{t-j}^\top,\tag{6.5}
$$

y $\widehat V_{NW}=(X^\top X)^{-1}\widehat S\,(X^\top X)^{-1}$. Con $L=0$ es el sándwich de White (solo heterocedasticidad, cap. 5).

El peso $1-j/(L+1)$ no es adorno: **hace $\widehat S$ semidefinida positiva**. Sin pesos (cortar en $L$ y sumar todo igual) la matriz estimada puede tener valores propios negativos, y entonces algún error estándar sería la raíz de un número negativo. Los pesos de Bartlett lo evitan porque equivalen a un promedio de productos del tipo $\bigl(\sum_{t}x_te_t\bigr)\bigl(\sum_{t}x_te_t\bigr)^\top$ sobre ventanas de $L+1$ observaciones, y esas formas son siempre semidefinidas positivas (se enuncia). A cambio, el estimador es consistente solo si $L$ crece con $n$, más despacio que $n$: la regla de Stock y Watson, $L=0{,}75\,n^{1/3}$, da $L=3{,}7\approx4$ con 120 trimestres; $4(n/100)^{2/9}=4{,}2$ da lo mismo.

*Diagrama: **Los pesos de Bartlett y el error estándar según $L$.** A la izquierda, los pesos $1-j/(L+1)$ para $L=4$ y $L=8$: bajan en línea recta hasta cero. A la derecha, el error estándar de Newey-West del precio en la demanda según $L$: $0{,}0236$ con $L=0$, $0{,}0310$ con 2, $0{,}0338$ con 4 y $0{,}0348$ con 8, contra $0{,}0254$ del ingenuo.* ([ver el diagrama](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#06-diagrama-10))

Con $L=4$ (los errores estándar de este tipo se llaman **HAC**, *heteroskedasticity and autocorrelation consistent*, consistentes ante heterocedasticidad y autocorrelación) el error estándar del precio es $0{,}0338$ ($t=-11{,}6$, no $-15{,}5$) y el intervalo del 95 % pasa de $[-0{,}443;\,-0{,}343]$ a $[-0{,}459;\,-0{,}327]$, un 33 % más ancho. Con $L=0$ (solo heterocedasticidad) el error sale $0{,}0236$, algo menor que el ingenuo: lo que importa aquí es la autocorrelación. El del ingreso casi no cambia ($0{,}0206$ contra $0{,}0189$). La corrección no es perfecta: en simulaciones con $n=100$, errores y regresor con memoria $0{,}8$, el intervalo ingenuo cubre el $66\,\%$ y el de Newey-West con $L=4$, el $82\,\%$ (con $\rho=0{,}5$, $80\,\%$ y $87\,\%$): mejora pero con muestras chicas no llega a $95\,\%$. Y no arregla lo que la autocorrelación **avisa**: los coeficientes siguen siendo los de la demanda estática.

> **Laboratorio interactivo: Newey-West: mueve el número de rezagos del núcleo y mira cambiar el error estándar de la pendiente**
>
> Con el deslizador de rezagos $L$ (de 0 a 12), el laboratorio dibuja los pesos de Bartlett y el error estándar de Newey-West de la elasticidad precio o de ingreso de la demanda del café contra $L$, con el error estándar ingenuo al lado, y calcula el estadístico $t$ y el intervalo del 95 %. ¿En qué $L$ se estabiliza el error estándar del precio? ¿Qué pasa con el del ingreso? ¿Qué $L$ da la regla de Stock y Watson?
>
> Se estima la demanda estática (lq sobre constante, trimestres, lp y ly, 120 trimestres) y se corrige solo el error estándar: los coeficientes no cambian. L = 0 es el sándwich de White (solo heterocedasticidad). Sin corrección de muestra pequeña, como sandwich::NeweyWest con prewhite = FALSE.
>
> Se usa en la página: https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#06-lab-5

### Práctica (en la terminal): Prueba la autocorrelación de la demanda de café y reestima con errores estándar de Newey-West (R)

Vas a estimar en R la demanda estática con la tabla trimestral, aplicar las pruebas de Durbin-Watson y de Breusch-Godfrey de `lmtest`, corregir el error estándar con `sandwich::NeweyWest` y repetir a mano el ciclo de Cochrane-Orcutt. Trabaja en la carpeta `econometria` del [cap. 1](https://aaramirez.github.io/mate-econometria/01-naturaleza-de-la-econometria.html), con el entorno activado, y con R instalado (o en [webR](https://webr.r-wasm.org/latest/), donde los paquetes se instalan con `webr::install()`). La tabla se lee directo desde el sitio del curso.

```
# Windows
cd $HOME\econometria
.venv\Scripts\activate
Rscript -e "install.packages(c('lmtest','sandwich'), repos='https://cloud.r-project.org')"

# macOS y Linux
cd ~/econometria
source .venv/bin/activate
Rscript -e "install.packages(c('lmtest','sandwich'), repos='https://cloud.r-project.org')"
```

1. Guarda este programa como `autocorrelacion.R`.

```
# Cap. 6: autocorrelación de la demanda estática y errores estándar de Newey-West (lmtest y sandwich)
# Uso: Rscript autocorrelacion.R   (escribe Rplots.pdf con los residuos y su correlograma)
library(lmtest)
library(sandwich)
d <- read.csv("https://aaramirez.github.io/mate-econometria/datos/trimestral.csv")
d$trim <- factor(rep(1:4, length.out = nrow(d)))     # la tabla empieza en el primer trimestre de 1995
d$lq <- log(d$consumo); d$lp <- log(d$precio); d$ly <- log(d$ingreso)
m <- lm(lq ~ lp + ly + trim, data = d)
print(round(coef(summary(m)), 4))

# 1. las pruebas: la hipótesis nula es que no hay autocorrelación
print(dwtest(m))
print(dwtest(m, exact = TRUE))                     # con n = 120 el valor p por defecto es la aproximación normal
for (p in c(1, 4)) print(bgtest(m, order = p))
e <- resid(m)
cat("autocorrelación de los residuos, rezagos 1 a 4:", round(acf(e, plot = FALSE)$acf[2:5], 3), "\n")

# 2. errores estándar de Newey-West con cuatro rezagos (el núcleo de Bartlett, sin prewhitening)
nw <- NeweyWest(m, lag = 4, prewhite = FALSE, adjust = FALSE)
cat("\nMCO con errores estándar ingenuos y de Newey-West (4 rezagos)\n")
print(round(coeftest(m)[2:3, ], 4))
print(round(coeftest(m, vcov. = nw)[2:3, ], 4))
for (L in c(0, 2, 4, 8)) {
  v <- NeweyWest(m, lag = L, prewhite = FALSE, adjust = FALSE)
  cat("rezagos", L, ": e.e. de lp", round(sqrt(v["lp", "lp"]), 4), " de ly", round(sqrt(v["ly", "ly"]), 4), "\n")
}

# 3. Cochrane-Orcutt a mano: estimar rho con los residuos y transformar, hasta que rho no cambie
X <- model.matrix(m); y <- d$lq; n <- length(y)
b <- solve(t(X) %*% X, t(X) %*% y)
rho <- 0
for (it in 1:30) {
  e <- as.vector(y - X %*% b)
  rho <- sum(e[-1] * e[-n]) / sum(e[-n]^2)
  if (it <= 6) cat("iteración", it, ": rho =", round(rho, 4), "\n")
  ys <- y[-1] - rho * y[-n]
  Xs <- X[-1, ] - rho * X[-n, ]
  b <- solve(t(Xs) %*% Xs, t(Xs) %*% ys)
}
cat("rho final =", round(rho, 4), "\n")
cat("elasticidad precio:  MCO", round(coef(m)["lp"], 4), " Cochrane-Orcutt", round(b["lp", 1], 4), "\n")
cat("elasticidad ingreso: MCO", round(coef(m)["ly"], 4), " Cochrane-Orcutt", round(b["ly", 1], 4), "\n")
par(mfrow = c(1, 2))
plot(resid(m), type = "l", main = "residuos de la demanda estática", ylab = "", xlab = "trimestre (1 = 1995T1)")
abline(h = 0, col = "gray")
acf(resid(m), main = "autocorrelación de los residuos")
```

2. Córrelo:

```
# Windows
Rscript autocorrelacion.R

# macOS y Linux
Rscript autocorrelacion.R
```

**Qué observar:** que Durbin-Watson da $1{,}0195$ ($p=3\cdot10^{-8}$ con la aproximación normal y $4\cdot10^{-9}$ con `exact = TRUE`) y Breusch-Godfrey $LM=28{,}79$ con un rezago y $31{,}5$ con cuatro: las dos rechazan, y los rezagos extra casi no agregan, porque la autocorrelación es de primer orden; que los coeficientes de MCO no cambian ($-0{,}3928$ y $0{,}6195$) pero el error estándar del precio pasa de $0{,}0254$ a $0{,}0338$ con cuatro rezagos de Newey-West (que es el rezago que elige la regla $0{,}75\,n^{1/3}$) y el del ingreso, de $0{,}0189$ a $0{,}0206$; que $\hat\rho$ de Cochrane-Orcutt sube de $0{,}489$ en la primera iteración a $0{,}900$; y que la elasticidad del precio cae de $-0{,}393$ a $-0{,}015$: no porque el café sea insensible al precio, sino porque el procedimiento estima el corto plazo y la demanda estática omite la dinámica.

> **En la práctica.** **Dónde vive esto.** En R, `lmtest::dwtest` y `bgtest` y `sandwich::NeweyWest` (o `vcovHAC`); en Stata, `estat dwatson`, `estat bgodfrey` y la opción `vce(hac nwest #)` de `newey` y `ivregress`; en Python, `durbin_watson`, `acorr_breusch_godfrey` y `cov_type="HAC"` en `statsmodels`, y `GLSAR` para el procedimiento iterado de Cochrane-Orcutt. Los analistas de demanda, de ingresos y de tráfico de una empresa trabajan casi siempre con series: la regla es mirar los residuos en el tiempo, correr Breusch-Godfrey y reportar errores HAC, pero también preguntar **qué falta en el modelo** antes de transformar.

## Ejercicios

**Ejercicio 6.1** ★☆☆. Un modelo con $n=60$ y $k=4$ parámetros da $d=1{,}25$. Con $d_L=1{,}480$ y $d_U=1{,}689$ (5 %), ¿qué decide la prueba y cuánto vale aproximadamente $\hat\rho$?

**Pista.** Compara $d$ con $d_L$, y usa $\hat\rho\approx1-d/2$.

**Solución.** $1{,}25<d_L=1{,}480$: se rechaza la ausencia de autocorrelación positiva. $\hat\rho\approx1-1{,}25/2=0{,}375$.

**Ejercicio 6.2** ★☆☆. Con $n=80$ observaciones, la regresión auxiliar de Breusch-Godfrey de orden 2 da $R^2=0{,}07$. Calcula el estadístico y decide al 5 % (crítico de la $\chi^2_2$: $5{,}99$).

**Pista.** $LM=nR^2$ con $p=2$ grados de libertad.

**Solución.** $LM=80\cdot0{,}07=5{,}6<5{,}99$: no se rechaza al 5 % ($p=0{,}061$), aunque por poco; al 10 % sí se rechazaría. Un valor así pide mirar el correlograma de los residuos antes de concluir.

**Ejercicio 6.3** ★★☆. Un error AR(1) tiene $\rho=0{,}9$ y $\sigma_u=0{,}01$. Calcula su varianza, su desviación estándar y la covarianza a tres rezagos.

**Pista.** Usa [(6.1)](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#eq:eco06-ar1): $\gamma_0=\sigma_u^2/(1-\rho^2)$ y $\gamma_h=\rho^h\gamma_0$.

**Solución.** $\gamma_0=10^{-4}/0{,}19=5{,}26\cdot10^{-4}$, desviación $0{,}0229$. $\gamma_3=0{,}9^3\cdot5{,}26\cdot10^{-4}=0{,}729\cdot5{,}26\cdot10^{-4}=3{,}84\cdot10^{-4}$, correlación $0{,}729$.

**Ejercicio 6.4** ★★☆. Con [(6.2)](https://aaramirez.github.io/mate-econometria/06-autocorrelacion.html#eq:eco06-var), $\rho=0{,}5$ y $\rho_x=0{,}8$, calcula cuántas veces es la desviación real de la pendiente la anunciada por la fórmula clásica, y la cobertura del intervalo ingenuo del 95 %.

**Pista.** El factor de varianza es $(1+\rho\rho_x)/(1-\rho\rho_x)$; la razón de desviaciones es su raíz, y la cobertura es $P(|Z|<1{,}96/\text{razón})$.

**Solución.** $\rho\rho_x=0{,}4$ y el factor vale $1{,}4/0{,}6=2{,}33$; la razón de desviaciones es $\sqrt{2{,}33}=1{,}53$. La cobertura es $P(|Z|<1{,}96/1{,}53=1{,}28)=80\,\%$, que coincide con la simulación del capítulo ($80{,}2\,\%$). Con $\rho=0{,}9$ el factor sube a $1{,}72/0{,}28=6{,}1$ y la cobertura a la mitad: $P(|Z|<0{,}79)=57\,\%$ ($58\,\%$ simulado).

**Ejercicio 6.5** ★★☆. Con $n=100$ y errores AR(1) de $\rho=0{,}5$, la fórmula $d\approx2(1-\hat\rho)$ da $1$. En 5 000 muestras simuladas (regresor AR(1) de $0{,}8$) el Durbin-Watson medio es $1{,}07$. Explica la diferencia.

**Pista.** La proposición dice $d=2(1-r_1)-(e_1^2+e_n^2)/S$, y $r_1$ de los residuos de MCO no es $\rho$.

**Solución.** Los residuos de MCO ajustan parte de la persistencia del error, de modo que $r_1$ subestima $\rho$ en unas centésimas (en promedio unos $0{,}47$ con $\rho=0{,}5$ y $n=100$), y $2(1-r_1)$ queda algo por encima de $2(1-\rho)=1$. El término de bordes, $(e_1^2+e_n^2)/S$ (dos datos entre 100), baja $d$ en un par de centésimas. Los dos efectos son pequeños con $n=100$ y dejan la media simulada en $1{,}07$.

**Ejercicio 6.6** ★★☆. Con $\rho=0{,}6$ construye la matriz $P$ de Prais-Winsten para $n=3$ y comprueba que $P\Omega P^\top=(1-\rho^2)I$ con $\Omega_{ij}=\rho^{|i-j|}$.

**Pista.** $P=\begin{pmatrix}0{,}8&0&0\\-0{,}6&1&0\\0&-0{,}6&1\end{pmatrix}$ y $\Omega$ tiene $1$ en la diagonal, $0{,}6$ y $0{,}36$ fuera.

**Solución.** Primera fila de $P\Omega$: $0{,}8\,(1;\,0{,}6;\,0{,}36)$. Por $P^\top$, el elemento $(1,1)$ es $0{,}64=1-\rho^2$ y el $(1,2)$ es $0{,}8\cdot(-0{,}6+0{,}6)=0$. Segunda fila de $P\Omega$: $-0{,}6(1;\,0{,}6;\,0{,}36)+(0{,}6;\,1;\,0{,}6)=(0;\,0{,}64;\,0{,}384)$; por $P^\top$, el $(2,2)$ es $0{,}64$ y el $(2,3)$ es $0{,}64\cdot(-0{,}6)+0{,}384=0$. Tercera fila: $-0{,}6(0{,}6;\,1;\,0{,}6)+(0{,}36;\,0{,}6;\,1)=(0;\,0;\,0{,}64)$, el $(3,3)$ vale $0{,}64$. El resultado es $0{,}64\,I$.

**Ejercicio 6.7** ★★★. Con $n=120$, ¿qué $L$ dan las reglas $0{,}75\,n^{1/3}$ y $4(n/100)^{2/9}$? Si se hubiera usado $L=0$ en la demanda, ¿qué error estándar se habría obtenido y qué enseña eso?

**Pista.** $120^{1/3}=4{,}93$ y $(1{,}2)^{2/9}=1{,}041$. Los errores estándar de Newey-West con $L=0$ están en el texto.

**Solución.** $0{,}75\cdot4{,}93=3{,}7$ y $4\cdot1{,}041=4{,}2$: ambas dan $L=4$. Con $L=0$ el error estándar del precio es $0{,}0236$ (el ingenuo, $0{,}0254$): sin rezagos solo se corrige heterocedasticidad, y aquí casi no la hay. El de $L=4$, $0{,}0338$, muestra que lo que corrige el error estándar es la autocorrelación.

**Ejercicio 6.8** ★★★. Con Python y la semilla 2026 simula 5 000 muestras de $n=100$ con $x$ AR(1) de $0{,}8$ y errores AR(1) de $\rho$ en $0$, $0{,}5$ y $0{,}9$, y calcula la cobertura del intervalo del 95 % con el error estándar ingenuo y con Newey-West de 4 rezagos (`cov_type="HAC"`, `maxlags=4`). ¿Por qué Newey-West queda por debajo del 95 %?

**Pista.** Usa `np.random.default_rng(2026)`, `sm.OLS(y, X).fit(cov_type="HAC", cov_kwds={"maxlags": 4})` y cuenta cuántas veces $|\hat\beta-\beta|\le1{,}96\,\text{e.e.}$

**Solución.** Con $\rho=0$: $94{,}3\,\%$ (ingenuo) y $91{,}5\,\%$ (Newey-West); con $0{,}5$: $80{,}2\,\%$ y $87{,}4\,\%$; con $0{,}9$: $58{,}2\,\%$ y $76{,}9\,\%$. Newey-West mejora cuando hay autocorrelación pero no llega al $95\,\%$: con $n=100$ el relleno se estima con ruido y con pocos rezagos (4 es poco cuando $\rho$ es $0{,}9$ y la memoria dura decenas de períodos); y cuando no hay autocorrelación, pierde un poco por estimar covarianzas de más. La solución en $\rho$ alto es modelar la dinámica o usar un $L$ mayor.

## Con la IA

### Prompt para la IA: Revisa mi diagnóstico de autocorrelación

```
Te paso una regresión con series de tiempo: n, k, la frecuencia de los datos, los resultados de Durbin-Watson (con dL y dU si los tengo) y de Breusch-Godfrey con 1 y 4 rezagos, el correlograma de los residuos y los errores estándar ingenuos y de Newey-West de cada coeficiente. Dime, en orden: si hay evidencia de autocorrelación y de qué orden; si la dependiente rezagada está entre los regresores y qué prueba es válida entonces; si el patrón sugiere una dinámica omitida, una variable omitida o una forma funcional equivocada; qué conclusiones cambian al usar errores HAC; y cuál es el siguiente paso antes de aplicar Cochrane-Orcutt. Si falta un dato para concluir, dime cuál.
```

### Prompt para la IA: Explícame Prais-Winsten con números

```
Con $\rho=0{,}8$ y una serie de cinco datos, calcula a mano la matriz $P$, los datos transformados y la regresión de MCO sobre ellos, y compáralos con los que daría Cochrane-Orcutt. Explica qué se gana al conservar la primera observación.
```

## La idea clave

La autocorrelación hace que cada residuo dependa del anterior, y con ella MCO sigue insesgado pero su error estándar miente: con errores y regresor persistentes, la varianza real es el factor $(1+\rho\rho_x)/(1-\rho\rho_x)$ veces la anunciada, y un intervalo ingenuo del 95 % cubre el 66 % ($\rho=\rho_x=0{,}8$). Con un error AR(1), $\Omega_{ij}=\rho^{|i-j|}$ y $\sigma_\varepsilon^2=\sigma_u^2/(1-\rho^2)$. Durbin-Watson mide $d\approx2(1-\hat\rho)$ y tiene una zona de indecisión entre $d_L$ y $d_U$ porque su distribución depende de $X$; Breusch-Godfrey es $nR^2$ de una auxiliar que incluye los regresores y sirve aun con la dependiente rezagada. Cochrane-Orcutt y Prais-Winsten transforman los datos con $P$ (cuya primera fila, $\sqrt{1-\rho^2}$, conserva la primera observación) para volver los errores esféricos; Newey-West deja intacto el estimador y corrige el error estándar con el núcleo de Bartlett. En la demanda de café, $d=1{,}019$ avisa de una dinámica que falta: Cochrane-Orcutt llega a $\hat\rho=0{,}90$ y estima el corto plazo ($-0{,}015$ y $0{,}382$), y solo un modelo dinámico recupera el largo plazo.

*En series de tiempo, un residuo que se parece al anterior avisa de un error en el modelo antes que en el estimador.*

## Pruébate

### Pruébate

- **¿Qué le pasa a MCO con errores autocorrelacionados?**
  Respuesta: Sigue insesgado (con regresores exógenos) pero deja de ser eficiente y su error estándar usual es el equivocado.
- **¿Cuál es la varianza de un error AR(1)?**
  Respuesta: $\sigma_u^2/(1-\rho^2)$, mayor que la de la innovación; y $\operatorname{Cov}(\varepsilon_t,\varepsilon_{t-h})=\rho^h\sigma_u^2/(1-\rho^2)$.
- **¿Qué valor de Durbin-Watson indica autocorrelación positiva fuerte?**
  Respuesta: Un valor cercano a 0, porque $d\approx2(1-\hat\rho)$; con $\hat\rho=0{,}49$ vale 1,02.
- **¿Por qué Durbin-Watson tiene una zona de indecisión?**
  Respuesta: Porque su distribución bajo la nula depende de $X$ y solo se conocen cotas, $d_L$ y $d_U$, que no dependen de $X$.
- **¿Por qué Breusch-Godfrey incluye los regresores en la auxiliar?**
  Respuesta: Para que el rezago $e_{t-1}$ mida solo lo que los regresores no explican, y la prueba siga siendo válida aunque haya dependiente rezagada.
- **¿Qué diferencia hay entre Cochrane-Orcutt y Prais-Winsten?**
  Respuesta: Prais-Winsten conserva la primera observación multiplicándola por $\sqrt{1-\hat\rho^2}$; Cochrane-Orcutt la pierde.
- **¿Qué corrige Newey-West?**
  Respuesta: Solo el error estándar, con covarianzas hasta el rezago $L$ pesadas por el núcleo de Bartlett (que hace semidefinida positiva la matriz); los coeficientes no cambian.
- **¿Qué significa que $\hat\rho$ de Cochrane-Orcutt suba hasta 0,90 con la demanda?**
  Respuesta: Que el modelo estático omite la dinámica; la transformación casi toma diferencias y estima el corto plazo.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Cómo se contrasta la restricción de factor común con la prueba COMFAC (un Wald o una razón de verosimilitudes sobre el modelo con rezagos) y qué se concluye si rechaza?
   Pista: busca «COMFAC test common factor Sargan Hendry» y la opción `linearHypothesis` de `car` en R.
2. ¿Qué hace el *prewhitening* de Andrews y Monahan en los errores HAC y cuándo conviene?
   Pista: busca «Andrews Monahan prewhitening HAC» y la opción `prewhite` de `sandwich::NeweyWest`.
3. ¿Qué son los errores estándar con ancho de banda fijo (Kiefer y Vogelsang) y por qué mejoran la cobertura con muestras chicas?
   Pista: busca «fixed-b asymptotics HAC Kiefer Vogelsang».
4. ¿Cómo se calcula el valor $p$ exacto de Durbin-Watson (método de Imhof o de Pan) y por qué `dwtest` usa una aproximación normal con $n\ge100$?
   Pista: busca «Durbin-Watson exact p-value Imhof Pan lmtest».
5. ¿Por qué una tendencia omitida produce Durbin-Watson bajo, y cómo se distingue de una autocorrelación genuina?
   Pista: agrega una tendencia a la demanda y mira cambiar $d$; busca «spurious regression Granger Newbold».

## Para saber más

### Para saber más

- [Durbin–Watson statistic](https://en.wikipedia.org/wiki/Durbin%E2%80%93Watson_statistic) · el estadístico y su zona de indecisión, en inglés
- [Prueba de Breusch–Godfrey](https://en.wikipedia.org/wiki/Breusch%E2%80%93Godfrey_test) · la prueba y su relación con Durbin-Watson, en inglés
- [Cochrane–Orcutt estimation](https://en.wikipedia.org/wiki/Cochrane%E2%80%93Orcutt_estimation) · el procedimiento iterado, en inglés
- [Prais–Winsten estimation](https://en.wikipedia.org/wiki/Prais%E2%80%93Winsten_estimation) · la variante que conserva la primera observación, en inglés
- [Autocorrelación](https://es.wikipedia.org/wiki/Autocorrelaci%C3%B3n) · el concepto, en español
- [Newey–West estimator](https://en.wikipedia.org/wiki/Newey%E2%80%93West_estimator) · el estimador HAC y el núcleo de Bartlett, en inglés
- [Econometrics with R, errores estándar HAC](https://www.econometrics-with-r.org/15.4-hac-standard-errors.html) · Newey-West con ejemplos en R, de libre acceso, en inglés
- [lmtest en CRAN (Comprehensive R Archive Network, el repositorio oficial de paquetes de R)](https://cran.r-project.org/package=lmtest) · el paquete con dwtest y bgtest, las funciones de la práctica
- [sandwich en CRAN](https://cran.r-project.org/web/packages/sandwich/index.html) · el paquete de CRAN con NeweyWest y vcovHAC, con su documentación
- [Newey y West (1987), A simple, positive semi-definite, heteroskedasticity and autocorrelation consistent covariance matrix](https://doi.org/10.2307/1913610) · el artículo original, en inglés
