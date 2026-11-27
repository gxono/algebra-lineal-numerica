---
tags: [parcial, capitulo6]
---

# Parcial 2 (2025) - Problema 1 (25 pts): iteración de Newton-Jacobi

## Enunciado

> Consideremos el sistema no lineal de dos ecuaciones con dos incógnitas $f(x,y)=0$, $g(x,y)=0$, $x,y\in\mathbb{R}$. (1)
>
> Una *iteración de Jacobi* para resolver este sistema comenzando de un valor inicial $(x_0,y_0)$ viene dada por: para $i=0,1,2,\dots$, tomar $x_{i+1}$ como la solución $x$ de la ecuación no lineal $f(x,y_i)=0$, y tomar $y_{i+1}$ como la solución $y$ de la ecuación no lineal $g(x_i,y)=0$.
>
> Notemos que en cada paso de la iteración se requiere resolver dos ecuaciones no lineales. Si combinamos la iteración de Jacobi con el método de Newton para resolver ecuaciones escalares, obtenemos la *iteración de Newton-Jacobi* siguiente:
> $$x_{i+1}=x_i-\frac{\partial f}{\partial x}(x_i,y_i)^{-1}f(x_i,y_i),\qquad y_{i+1}=y_i-\frac{\partial g}{\partial y}(x_i,y_i)^{-1}g(x_i,y_i).$$
>
> **(a)** Supongamos que $f$ y $g$ son de clase $\mathcal C^2$ en un entorno de una solución $(x_*,y_*)$ del sistema (1) y que $\frac{\partial f}{\partial x}(x_*,y_*)\neq0$ y $\frac{\partial g}{\partial y}(x_*,y_*)\neq0$. Demostrar que si $\left|\dfrac{\frac{\partial f}{\partial y}\frac{\partial g}{\partial x}}{\frac{\partial f}{\partial x}\frac{\partial g}{\partial y}}\right|<1$ en $(x_*,y_*)$ entonces la iteración de Newton-Jacobi converge a la solución $(x_*,y_*)$ del sistema (1) si se toma un valor inicial $(x_0,y_0)$ suficientemente cerca de la misma.
> *Sugerencia:* Considerar la iteración de Newton-Jacobi como una iteración de punto fijo asociada a una función $G:\mathbb{R}^2\to\mathbb{R}^2$.
>
> **(b)** Si se sabe que $\left|\dfrac{\frac{\partial f}{\partial y}\frac{\partial g}{\partial x}}{\frac{\partial f}{\partial x}\frac{\partial g}{\partial y}}\right|>1$ en $(x_*,y_*)$, ¿cómo se puede modificar el algoritmo para que converja?

Notación: $f_x=\frac{\partial f}{\partial x}$, etc., y
$$
q:=\frac{f_y\,g_x}{f_x\,g_y}\Big|_{(x_*,y_*)}\qquad(\text{la condición es }|q|<1).
$$

> [!idea] Qué significa "$f$ y $g$ de clase $\mathcal C^2$" y por qué se pide
> Una función es de **clase $\mathcal C^1$** si todas sus derivadas parciales primeras existen y son continuas, y de **clase $\mathcal C^2$** si además todas sus derivadas parciales segundas ($f_{xx}$, $f_{xy}$, $f_{yy}$, ...) existen y son continuas. Definición completa y ejemplos: [[Funciones de clase Ck]].
>
> En este problema se pide $\mathcal C^2$ (una derivada más de lo que usa el método) por lo siguiente: la función de iteración $G$ ya **contiene** las derivadas $f_x$ y $g_y$. Para aplicar Ostrowski hay que **derivar $G$**, y eso hace aparecer derivadas segundas de $f$ y $g$ ($f_{xx}$, $f_{xy}$, ...). Con $f,g\in\mathcal C^2$, esas derivadas existen y son continuas, así que $G$ es $\mathcal C^1$ y su jacobiano $G'$ en la solución tiene sentido.

## Hoja de ruta (para este problema y sus variantes)

> [!algoritmo] Cómo se prueba la convergencia local de cualquier iteración de punto fijo
> 1. **Escribir el método como $x_{i+1}=G(x_i)$.** Es lo que pide la sugerencia, y es el único camino que da el curso para iteraciones de este tipo. *Por qué:* todos los resultados del Capítulo 6 están enunciados para iteraciones de punto fijo ([[Iteracion de punto fijo y teorema de Ostrowski]]).
> 2. **Ver que $G$ está bien definida y es diferenciable cerca de la solución.** Acá hay que dividir por $f_x$ y $g_y$: por eso la hipótesis $f_x,g_y\neq0$ en la solución, más continuidad para que sigan siendo no nulas en un entorno.
> 3. **Ver que la solución es punto fijo**: $G(x_*)=x_*$.
> 4. **Calcular el jacobiano $G'(x_*)$.** Atajo: en la solución, todos los términos que llevan $f$ o $g$ como factor se anulan (ver [[#Atajo para derivar G en la solución]]).
> 5. **Calcular $\rho(G'(x_*))$** con el polinomio característico, y ver que es $<1$ con la hipótesis.
> 6. **Aplicar el [[Teorema 6.8|teorema de Ostrowski]]:** "$G$ diferenciable en un punto fijo $x_*$ con $\rho(G'(x_*))<1$ ⟹ $x_*$ es punto de atracción", es decir, la iteración converge desde todo $x_0$ suficientemente cerca de $x_*$.
>
> La misma receta prueba la convergencia local de Newton ([[6.8 - Derivada de G en Newton es nula|Problema 6.8]], donde $G'(x_*)=0$), del Newton simplificado ([[6.16 - Newton simplificado|6.16]]) y de cualquier variante que aparezca en el parcial.

## Resolución

### (a) Es un punto fijo con $\rho(G'(x_*,y_*))=\sqrt{|q|}$

Siguiendo la sugerencia, Newton-Jacobi es $(x_{i+1},y_{i+1})=G(x_i,y_i)$ con
$$
G(x,y)=\begin{pmatrix}G_1(x,y)\\G_2(x,y)\end{pmatrix}=\begin{pmatrix}x-\dfrac{f(x,y)}{f_x(x,y)}\\[2mm]y-\dfrac{g(x,y)}{g_y(x,y)}\end{pmatrix}.
$$

> [!demostracion]+
> **1. $G$ está bien definida y es $\mathcal C^1$ ([[Funciones de clase Ck|qué es]]) cerca de la solución.** $f_x$ y $g_y$ son continuas (porque $f,g\in\mathcal C^2$) y no nulas en $(x_*,y_*)$, así que son no nulas en un entorno $U$ (si una función continua es no nula en un punto, lo es en un entorno). Ahí $G$ es cociente de funciones $\mathcal C^1$ con denominador no nulo: $G\in\mathcal C^1(U)$. (Hace falta $\mathcal C^2$ en $f,g$ precisamente porque $G$ involucra $f_x$ y $g_y$, y queremos derivar $G$.)
>
> **2. $(x_*,y_*)$ es punto fijo.** $f(x_*,y_*)=g(x_*,y_*)=0$, luego $G(x_*,y_*)=(x_*,y_*)$.
>
> **3. Jacobiano de $G$ en la solución.** Derivando con la regla del cociente:
> $$\frac{\partial G_1}{\partial x}=1-\frac{f_x^2-f\,f_{xx}}{f_x^2}=\frac{f\,f_{xx}}{f_x^2},\qquad\frac{\partial G_1}{\partial y}=-\frac{f_yf_x-f\,f_{xy}}{f_x^2}=-\frac{f_y}{f_x}+\frac{f\,f_{xy}}{f_x^2},$$
> $$\frac{\partial G_2}{\partial x}=-\frac{g_x}{g_y}+\frac{g\,g_{xy}}{g_y^2},\qquad\frac{\partial G_2}{\partial y}=\frac{g\,g_{yy}}{g_y^2}.$$
> En $(x_*,y_*)$ se anulan $f$ y $g$, y todos los términos con $f$ o $g$ en el numerador desaparecen:
> $$G'(x_*,y_*)=\begin{pmatrix}0&-\dfrac{f_y}{f_x}\\[2mm]-\dfrac{g_x}{g_y}&0\end{pmatrix}.$$
>
> **4. Radio espectral.** El polinomio característico es $\det\big(\lambda I-G'(x_*,y_*)\big)=\lambda^2-\dfrac{f_yg_x}{f_xg_y}=\lambda^2-q$, así que $\lambda=\pm\sqrt q$ (reales si $q>0$, imaginarios puros si $q<0$) y
> $$\rho\big(G'(x_*,y_*)\big)=\sqrt{|q|}.$$
> Si $|q|<1$, $\rho(G'(x_*,y_*))<1$.
>
> **5. Conclusión.** $G$ es diferenciable en el punto fijo con $\rho(G')<1$: por el [[Teorema 6.8|teorema de Ostrowski]], $(x_*,y_*)$ es punto de atracción, es decir, Newton-Jacobi converge si $(x_0,y_0)$ está suficientemente cerca. (Como además $G\in\mathcal C^1$, por el [[6.2 - Contraccion local si rho menor que 1|Problema 6.2]] $G$ es incluso una contracción en una bola cerrada alrededor de la solución.)

### Atajo para derivar $G$ en la solución

En el paso 3 no hace falta hacer toda la cuenta de la regla del cociente. Vale en general:

> Si $\varphi$ es diferenciable en $x_*$ con $\varphi(x_*)=0$, y $\psi$ es continua y no nula en $x_*$, entonces $\varphi/\psi$ es diferenciable en $x_*$ y $\nabla\!\left(\dfrac{\varphi}{\psi}\right)\!(x_*)=\dfrac{\nabla\varphi(x_*)}{\psi(x_*)}$.

*Por qué:* $\frac{\varphi(x)}{\psi(x)}-0=\varphi(x)\cdot\frac1{\psi(x)}=\big[\nabla\varphi(x_*)\cdot(x-x_*)+o(\|x-x_*\|)\big]\big[\tfrac1{\psi(x_*)}+o(1)\big]$, y el producto es $\frac{\nabla\varphi(x_*)}{\psi(x_*)}\cdot(x-x_*)+o(\|x-x_*\|)$. No hace falta derivar $\psi$: como $\varphi(x_*)=0$, el término $\varphi\,\nabla\psi$ desaparece.

Aplicado a $G_1=x-f/f_x$ (con $\varphi=f$, $\psi=f_x$): $\nabla G_1(x_*)=(1,0)-\frac{(f_x,f_y)}{f_x}=\big(0,-\frac{f_y}{f_x}\big)$. Lo mismo para $G_2$. En dos líneas sale la matriz del paso 3.

> [!pendiente] ¿Hace falta de verdad $\mathcal C^2$?
> Para **Ostrowski** no: alcanza con que $G$ sea diferenciable **en el punto** $x_*$, y por el atajo de arriba eso vale con $f,g\in\mathcal C^1$ (entonces $f_x$ y $g_y$ son continuas). El enunciado pide $\mathcal C^2$ porque con eso $G$ es $\mathcal C^1$ en todo un entorno y la cuenta del paso 3 es directa. Si en una variante del parcial piden "con hipótesis mínimas", esta es la observación. En el parcial conviene usar la hipótesis que da el enunciado y decir para qué se usa.

### Velocidad de convergencia

La convergencia es **lineal** (no cuadrática como Newton: los términos cruzados $-f_y/f_x$, $-g_x/g_y$ no se anulan porque cada ecuación ignora la dependencia en la otra variable), con factor asintótico $\sqrt{|q|}$ por paso. Más exactamente:
$$
G'(x_*,y_*)^2=\begin{pmatrix}q&0\\0&q\end{pmatrix}=q\,I,
$$
así que **cada dos pasos el error se multiplica por $\approx q$** (un escalar). Si $q<0$ los autovalores $\pm i\sqrt{|q|}$ son imaginarios y el error "gira": los cocientes de un paso oscilan, los de dos pasos no. Verificado en el [[Parcial 2 2025 - Problema 2|Problema 2]]: el cociente $e_{k+2}/e_k$ medido coincide con $|q|$ a 4 decimales en las cuatro raíces.

**Cuántas iteraciones:** para reducir el error en un factor $10^{-d}$ hacen falta $k\approx\dfrac{2d\,\ln10}{\ln(1/|q|)}$ pasos. Con $|q|=0.93$ (la raíz $r_2$ del Problema 2) y $d=6$: $k\approx380$. En el Problema 2 alcanzan 270, porque arrancando a $\approx0.02$ de la raíz basta reducir el error unas $2\times10^4$ veces ($d\approx4.3$).

> [!idea]
> Es exactamente el paralelo no lineal del [[Metodo de Jacobi|método de Jacobi]] para un sistema $2\times2$: allí $M_J=\begin{pmatrix}0&-a_{12}/a_{11}\\-a_{21}/a_{22}&0\end{pmatrix}$ y $\rho(M_J)=\sqrt{|a_{12}a_{21}/(a_{11}a_{22})|}$. Acá el rol de $A$ lo juega el jacobiano $F'(x_*,y_*)=\begin{pmatrix}f_x&f_y\\g_x&g_y\end{pmatrix}$, y la condición $|q|<1$ es "la diagonal domina" en el sentido de $|f_yg_x|<|f_xg_y|$.

### (b) Si $|q|>1$: intercambiar los roles de las ecuaciones

Usar $f$ para actualizar $y$ y $g$ para actualizar $x$ (equivalente: reordenar el sistema como $g=0$, $f=0$), suponiendo $f_y(x_*,y_*)\neq0$ y $g_x(x_*,y_*)\neq0$:
$$
x_{i+1}=x_i-\frac{g(x_i,y_i)}{g_x(x_i,y_i)},\qquad y_{i+1}=y_i-\frac{f(x_i,y_i)}{f_y(x_i,y_i)}.
$$

*Por qué funciona:* en el caso lineal, Jacobi converge cuando la diagonal "domina" a lo de afuera. Reordenar las ecuaciones cambia **qué** entradas del jacobiano quedan en la diagonal: si $|f_yg_x|>|f_xg_y|$, las que dominan son las de la antidiagonal, y al intercambiar pasan a ser la diagonal.

> [!demostracion]+
> Exactamente la misma cuenta de (a) (con el atajo) con $\tilde G(x,y)=\big(x-g/g_x,\ y-f/f_y\big)$ da
> $$\tilde G'(x_*,y_*)=\begin{pmatrix}0&-\dfrac{g_y}{g_x}\\[2mm]-\dfrac{f_x}{f_y}&0\end{pmatrix},\qquad\lambda^2=\frac{g_yf_x}{g_xf_y}=\frac1q,$$
> así que $\rho(\tilde G')=\sqrt{1/|q|}<1$ cuando $|q|>1$. Las hipótesis $f_y,g_x\neq0$ están garantizadas: $|q|>1$ con $f_x,g_y$ finitos y no nulos obliga a $f_yg_x\neq0$. Por Ostrowski, converge localmente.

Las dos variantes son complementarias: **una de las dos converge localmente siempre que $|q|\neq1$**, y conviene la que tiene el factor más chico ($\sqrt{|q|}$ o $1/\sqrt{|q|}$).

Otras opciones, menos directas:
- **Newton completo** (resolver el $2\times2$ con $F'$): converge cuadráticamente sin condición sobre $q$, pero ya no es "Jacobi" (necesita $f_y$ y $g_x$ en cada paso y un sistema lineal).
- Ojo: la variante **Gauss-Seidel** (usar $x_{i+1}$ ya calculado al actualizar $y$) **no** arregla el caso $|q|>1$: su jacobiano en la solución es $\begin{pmatrix}0&-f_y/f_x\\0&q\end{pmatrix}$, con $\rho=|q|$ (ver [[#Si cambian los datos]]).
- Si $|q|=1$ ninguna de las dos variantes tiene garantía (Ostrowski no decide, ver [[6.1 - Rho igual a 1 no decide|Problema 6.1]]).

## Si cambian los datos

Variantes posibles del enunciado y cómo se adapta la resolución. Todas salen de la misma [[#Hoja de ruta (para este problema y sus variantes)|hoja de ruta]]: lo único que cambia es $G$ y, por lo tanto, $G'(x_*)$.

| Variante | $G'(x_*)$ | Conclusión | Referencia |
|---|---|---|---|
| **Newton-Gauss-Seidel**: $x_{i+1}=x_i-\frac{f}{f_x}(x_i,y_i)$, $y_{i+1}=y_i-\frac{g}{g_y}(x_{i+1},y_i)$ | $\begin{pmatrix}0&-f_y/f_x\\0&q\end{pmatrix}$ | $\rho=\vert q\vert$: converge si $\vert q\vert<1$, y **más rápido** que Jacobi ($\vert q\vert<\sqrt{\vert q\vert}$) | como Gauss-Seidel vs. Jacobi: [[Metodo de Gauss-Seidel]]. Verificado en el Problema 2: cociente medido $0.9291$ y $0.7475$, contra $\vert q\vert=0.9292$ y $0.7475$ |
| **$n$ ecuaciones**: $x^{(i+1)}_j=x^{(i)}_j-\frac{f_j}{\partial_jf_j}(x^{(i)})$ | $I-D^{-1}F'(x_*)=-D^{-1}(L+U)$, con $F'(x_*)=D+L+U$ | es la **matriz de Jacobi** de $F'(x_*)$: converge si $\rho(M_J)<1$, por ejemplo si $F'(x_*)$ es e.d.d. | [[Teorema de convergencia de Jacobi con e.d.d.]] |
| Piden probarlo **por contracción** (no por Ostrowski) | igual | $G\in\mathcal C^1$ y $\rho(G'(x_*))<1$ ⟹ hay una norma con $\Vert G'(x_*)\Vert<1$ ([[Teorema 4.20]]), por continuidad $\Vert G'\Vert\leq\gamma<1$ en una bola, y es contracción ([[Criterio de contraccion via la derivada\|Corolario 6.19]]) | [[6.2 - Contraccion local si rho menor que 1\|Problema 6.2]] |
| Piden **la velocidad** o **cuántas iteraciones** | igual | lineal, factor $\sqrt{\vert q\vert}$ por paso y exactamente $q$ cada dos pasos | [[#Velocidad de convergencia]] |
| $f_x(x_*)=0$ o $g_y(x_*)=0$ | $G$ no está definida | no se puede usar la variante original; probar la intercambiada si $f_y,g_x\neq0$ | (b) |
| $\vert q\vert=1$ | $\rho=1$ | Ostrowski no decide | [[6.1 - Rho igual a 1 no decide\|Problema 6.1]] |
| Piden mostrar que **no** es cuadrática | $G'(x_*)\neq0$ si $f_y\neq0$ o $g_x\neq0$ | el error se multiplica por una constante no nula cada dos pasos: es lineal | comparar con [[6.8 - Derivada de G en Newton es nula\|6.8]] (Newton: $G'(x_*)=0$) |

## Ver también
- [[Iteracion de punto fijo y teorema de Ostrowski]], [[Teorema 6.8]]
- [[Metodo de Jacobi]] (el caso lineal)
- [[Parcial 2 2025 - Problema 2]] (la aplicación)
- [[Parcial 2 2025 - Indice|Parcial 2 (2025)]]
