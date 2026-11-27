---
tags: [parcial, capitulo7, capitulo3]
---

# Parcial 2 (2025) - Problema 3 (25 pts): QR en tridiagonales simétricas

## Enunciado

> **(a)** Demostrar que si una matriz $A$ tiene componentes reales y es simétrica y tridiagonal, entonces el algoritmo $QR$ genera una sucesión de matrices simétricas y tridiagonales.
>
> **(b)** En este caso. ¿Se puede implementar un método $QR$ utilizando rotaciones de Givens?
>
> **(c)** ¿Cuál es el número de operaciones necesarias en cada iteración del método $QR$ en este caso? Con o sin rotaciones de Givens, según sea la respuesta del punto anterior.

Recordatorio: el **algoritmo QR** ([[Algoritmo QR - definicion y convergencia]], Sección 7.4 del apunte) es $A_0=A$ y, para $k=0,1,\dots$: factorizar $A_k=Q_kR_k$ y tomar $A_{k+1}=R_kQ_k$.

## Hoja de ruta

> [!algoritmo] Las tres partes, y la idea de cada una
> - **(a)** Probar que **un** paso $A\mapsto\tilde A=RQ$ conserva cada propiedad (real, simétrica, tridiagonal), y concluir por inducción. Truco: "tridiagonal" = "Hessenberg" + "simétrica", y esas dos sí se conservan por separado ([[7.15 - QR preserva hermiticidad|7.15]] y [[7.14 - QR preserva Hessenberg|7.14]]).
> - **(b)** Ver **cuántas** entradas hay que anular para triangularizar (una por columna) y que una [[Rotaciones de Givens|rotación de Givens]] anula exactamente una. Después, hacer la cuenta de cómo queda $RQ$ para no calcular nada de más.
> - **(c)** Contar las operaciones de las fórmulas de (b), por cada $i$, y sumar sobre $i=1,\dots,n-1$.

## (a) Simétrica + Hessenberg = tridiagonal

> [!demostracion]+
> Basta ver un paso: si $A$ es real, simétrica y tridiagonal, $A=QR$ y $\tilde A=RQ$, entonces $\tilde A$ es real, simétrica y tridiagonal. Por inducción vale para toda la sucesión $A_k$.
>
> **Real.** La QR de una matriz real (Householder o Givens) tiene $Q$ y $R$ reales, así que $\tilde A$ es real.
>
> **Simétrica.** $Q$ es ortogonal y cuadrada, así que $Q^{-1}=Q^T$, $R=Q^TA$ y
> $$\tilde A=RQ=Q^TAQ,\qquad\tilde A^T=Q^TA^T(Q^T)^T=Q^TAQ=\tilde A.$$
> (Es el [[7.15 - QR preserva hermiticidad|Problema 7.15]] en versión real. No hace falta que $A$ sea invertible.)
>
> **Upper Hessenberg.** Una tridiagonal es en particular upper Hessenberg ($a_{ij}=0$ si $i>j+1$), y el paso QR conserva la forma Hessenberg ([[7.14 - QR preserva Hessenberg|Problema 7.14]]). Hay dos argumentos:
> - Si $A$ es **no singular**: $R$ es invertible y $Q=AR^{-1}$ es Hessenberg × triangular superior, que es Hessenberg ([[7.13 - Producto de matrices Hessenberg|lema del 7.13]]). Entonces $\tilde A=RQ$ es triangular superior × Hessenberg, también Hessenberg.
> - En general (también si $A$ es singular), si la QR se calcula con Givens como en (b): $RQ=R\,G_1^TG_2^T\cdots G_{n-1}^T$, y multiplicar a derecha por $G_i^T$ reemplaza la columna $i$ por una combinación de las columnas $i$ e $i+1$. Por inducción, antes de aplicar $G_i^T$ la columna $i+1$ tiene ceros debajo de la fila $i+1$ (viene de $R$, triangular), así que la nueva columna $i$ tiene ceros debajo de la fila $i+1$. Lo único que se puede llenar es la entrada $(i+1,i)$: el resultado es Hessenberg.
>
> **Tridiagonal.** $\tilde A$ es upper Hessenberg, así que $\tilde a_{ij}=0$ si $i>j+1$. Por simetría, $\tilde a_{ij}=\tilde a_{ji}=0$ si $j>i+1$. Entonces $\tilde a_{ij}=0$ siempre que $|i-j|>1$: **$\tilde A$ es tridiagonal**.

*Por qué este camino:* probar directamente que $RQ$ es tridiagonal exige seguir entrada por entrada. Separar en "Hessenberg" (que viene de la forma de $Q$) y "simétrica" (que viene de $Q^TAQ$) reduce todo a dos resultados ya probados.

> [!pendiente] El detalle del caso singular
> Si $A$ es singular y se usa una QR "cualquiera" (no la de Householder o Givens), la factorización no es única y $RQ$ puede no ser Hessenberg: hay un contraejemplo en el [[7.14 - QR preserva Hessenberg|Problema 7.14]]. En ese caso $RQ$ sigue siendo simétrica, pero puede dejar de ser tridiagonal. El enunciado habla de "el algoritmo QR", así que se asume una implementación estándar (Householder/Givens), con la que el resultado vale siempre.

Verificado: 200 pasos de QR sobre una tridiagonal simétrica $6\times6$ dejan las entradas fuera de la banda en $\sim10^{-16}$ y $\|A_k-A_k^T\|\sim10^{-15}$ ([[7.7 - Implementar el algoritmo QR|Problema 7.7]]).

## (b) Sí: $n-1$ rotaciones de Givens por paso

**Por qué Givens.** Para triangularizar hay que anular todo lo que está debajo de la diagonal. En una tridiagonal eso es **un solo** elemento por columna, $a_{i+1,i}$, y una rotación de Givens en el plano $(i,i+1)$ anula exactamente un elemento tocando solo dos filas. Householder, en cambio, está pensado para anular una columna entera de una vez: acá sería desperdiciar trabajo (aunque con reflectores de $2\times2$ es equivalente).

Notación: $A$ tiene diagonal $a_1,\dots,a_n$ y subdiagonal (= superdiagonal) $b_1,\dots,b_{n-1}$, es decir $A_{ii}=a_i$, $A_{i+1,i}=A_{i,i+1}=b_i$.

**Convención para la rotación.** $G_i$ es la identidad salvo el bloque $2\times2$ en filas y columnas $i,i+1$:
$$
G_i=\begin{pmatrix}c_i&s_i\\-s_i&c_i\end{pmatrix},\qquad c_i^2+s_i^2=1.
$$
Es la misma rotación que la del apunte (Definición 3.16, $\begin{pmatrix}c&-s\\s&c\end{pmatrix}$) con $s$ cambiado de signo. Las cuentas son idénticas, solo cambian los signos de $s$.

### Paso 1: triangularizar, $G_{n-1}\cdots G_1A=R$

Supongamos que ya se aplicaron $G_1,\dots,G_{i-1}$. Las filas $i$ e $i+1$ de la matriz en ese momento son, en las columnas $i,i+1,i+2$:
$$
\text{fila }i:\ (d_i,\ e_i,\ 0),\qquad\text{fila }i+1:\ (b_i,\ d_{i+1},\ e_{i+1}),
$$
donde $d_i,e_i$ ya fueron modificados por $G_{i-1}$, y la fila $i+1$ todavía es la original ($d_{i+1}=a_{i+1}$, $e_{i+1}=b_{i+1}$). Al principio, $d=a$ y $e=b$.

Se elige $G_i$ para anular la entrada $(i+1,i)$:
$$
\rho_i=\sqrt{d_i^2+b_i^2},\qquad c_i=\frac{d_i}{\rho_i},\qquad s_i=\frac{b_i}{\rho_i}.
$$
Multiplicando $G_i$ por esas dos filas:
$$
\begin{aligned}
\text{fila }i\text{ nueva}&=c_i\,(\text{fila }i)+s_i\,(\text{fila }i+1)=\big(\underbrace{\rho_i}_{r_{ii}},\ \underbrace{c_ie_i+s_id_{i+1}}_{r_{i,i+1}},\ \underbrace{s_ie_{i+1}}_{r_{i,i+2}}\big),\\
\text{fila }i+1\text{ nueva}&=-s_i\,(\text{fila }i)+c_i\,(\text{fila }i+1)=\big(0,\ \underbrace{-s_ie_i+c_id_{i+1}}_{\text{nuevo }d_{i+1}},\ \underbrace{c_ie_{i+1}}_{\text{nuevo }e_{i+1}}\big).
\end{aligned}
$$
(El $0$ es $-s_id_i+c_ib_i=\frac{-b_id_i+d_ib_i}{\rho_i}=0$, y $r_{ii}=c_id_i+s_ib_i=\frac{d_i^2+b_i^2}{\rho_i}=\rho_i$.)

La fila $i$ queda **definitiva** (es la fila $i$ de $R$), y la fila $i+1$ queda lista para el paso siguiente, con la misma forma. Al terminar, $R$ es triangular superior con **tres** diagonales no nulas:
$$
R=\begin{pmatrix}
r_{11}&r_{12}&r_{13}&&\\
&r_{22}&r_{23}&r_{24}&\\
&&\ddots&\ddots&\ddots\\
&&&r_{n-1,n-1}&r_{n-1,n}\\
&&&&r_{nn}
\end{pmatrix},
\qquad Q=G_1^TG_2^T\cdots G_{n-1}^T.
$$
La segunda superdiagonal ($r_{i,i+2}=s_ie_{i+1}$) es el "relleno" que produce cada rotación.

### Paso 2: armar $\tilde A=RQ=R\,G_1^TG_2^T\cdots G_{n-1}^T$

Multiplicar a **derecha** por $G_i^T=\begin{pmatrix}c_i&-s_i\\s_i&c_i\end{pmatrix}$ combina solo las **columnas** $i,i+1$: para cada fila, el par de entradas $(u_i,u_{i+1})$ se reemplaza por
$$
(u_i,u_{i+1})\,G_i^T=\big(c_iu_i+s_iu_{i+1},\ -s_iu_i+c_iu_{i+1}\big).
$$
Por (a), $\tilde A$ es simétrica y tridiagonal: alcanza con calcular su **diagonal** $a'_i$ y su **subdiagonal** $b'_i=\tilde A_{i+1,i}$.

- **Entrada $(i,i)$.** La columna $i$ la tocan solo $G_{i-1}^T$ (como segunda columna del par) y $G_i^T$ (como primera). En la fila $i$, antes de esas dos, las entradas $(i,i-1),(i,i),(i,i+1)$ son $(0,\,r_{ii},\,r_{i,i+1})$ ($R$ es triangular, y $G_1^T,\dots,G_{i-2}^T$ solo tocan columnas $<i$, donde la fila $i$ tiene ceros). Aplicando $G_{i-1}^T$ a las columnas $i-1,i$: $(0,r_{ii})\mapsto(s_{i-1}r_{ii},\ c_{i-1}r_{ii})$. Aplicando $G_i^T$ a las columnas $i,i+1$: la entrada $(i,i)$ queda $c_i\,(c_{i-1}r_{ii})+s_i\,r_{i,i+1}$.
- **Entrada $(i+1,i)$.** En la fila $i+1$, las entradas $(i+1,i),(i+1,i+1)$ son $(0,\,r_{i+1,i+1})$, y $G_{i-1}^T$ no las cambia (en las columnas $i-1,i$ la fila tiene ceros). $G_i^T$ las convierte en $(s_ir_{i+1,i+1},\ c_ir_{i+1,i+1})$, y después ninguna otra rotación toca la columna $i$.

Resultado:
$$
\boxed{\ a'_i=c_{i-1}c_i\,r_{ii}+s_i\,r_{i,i+1},\qquad b'_i=s_i\,r_{i+1,i+1}\ }\qquad(c_0=1;\ \text{para }i=n:\ a'_n=c_{n-1}r_{nn}).
$$
La segunda superdiagonal de $R$ **no hace falta**: solo afecta entradas por encima de la superdiagonal de $\tilde A$, que por (a) sabemos que dan $0$. Tampoco hace falta armar $Q$: alcanzan los $c_i,s_i$.

> [!algoritmo] Un paso QR en $O(n)$ para tridiagonal simétrica (diagonal `a`, subdiagonal `b`)
> ```julia
> function paso_qr_tridiag(a, b)
>     n = length(a)
>     d = copy(a)                       # diagonal de R (se va construyendo)
>     e = copy(b)                       # 1ra superdiagonal de R (al principio, la de A)
>     c = zeros(n-1)                    # cosenos de las rotaciones
>     s = zeros(n-1)                    # senos de las rotaciones
>
>     # 1) QR: la rotación G_i (filas i, i+1) anula el elemento (i+1, i)
>     for i in 1:n-1
>         ρ = hypot(d[i], b[i])         # sqrt(d[i]^2 + b[i]^2) sin overflow
>         c[i] = d[i] / ρ
>         s[i] = b[i] / ρ
>         d[i] = ρ                      # r_ii
>         t = e[i]
>         e[i]   =  c[i]*t + s[i]*d[i+1]   # r_{i,i+1}
>         d[i+1] = -s[i]*t + c[i]*d[i+1]   # fila i+1 actualizada
>         if i < n-1
>             e[i+1] = c[i]*e[i+1]      # la 2da superdiagonal s[i]*e[i+1] no se guarda
>         end
>     end
>
>     # 2) RQ: solo la diagonal y la subdiagonal del resultado
>     an = zeros(n)
>     bn = zeros(n-1)
>     c_ant = 1.0                       # c_0 = 1
>     for i in 1:n-1
>         an[i] = c_ant*c[i]*d[i] + s[i]*e[i]
>         bn[i] = s[i]*d[i+1]
>         c_ant = c[i]
>     end
>     an[n] = c_ant*d[n]                # último: a'_n = c_{n-1} r_nn
>     return an, bn
> end
> ```

**Verificación** contra la `qr` densa de Julia (usa `paso_qr_tridiag` del bloque de arriba):

```julia
using LinearAlgebra

a = [4.0, 3.0, 5.0, 2.0, 6.0]
b = [1.0, -2.0, 0.5, 1.5]
A = Matrix(SymTridiagonal(a, b))

F = qr(A)
A1 = F.R * Matrix(F.Q)                 # un paso QR denso

an, bn = paso_qr_tridiag(a, b)
maximum(abs.(an - diag(A1)))           # ≈ 1e-15: la diagonal coincide
maximum(abs.(abs.(bn) - abs.(diag(A1, -1))))   # ≈ 1e-15: la subdiagonal, salvo signos
```

La subdiagonal coincide **salvo el signo**: la QR es única solo salvo los signos de las columnas de $Q$ ([[7.12 - Unicidad de QR salvo fases|7.12]]), y `qr` de Julia (Householder) puede elegir $r_{ii}<0$ mientras que acá $r_{ii}=\rho_i>0$. Los autovalores no cambian. Iterado sobre la matriz del [[Parcial 2 2025 - Problema 4|Problema 4]] con $n=20$, `paso_qr_tridiag` necesita las mismas 550 iteraciones que la versión densa.

## (c) $O(n)$ operaciones por iteración: $\approx18n$ flops

Contando con las fórmulas de (b) (flop = una suma, resta, multiplicación o división), por cada $i=1,\dots,n-1$:

| Parte del paso | Cuentas | Flops por $i$ |
|---|---|---|
| $\rho_i=\sqrt{d_i^2+b_i^2}$ | 2 mult., 1 suma, 1 raíz | 3 + 1 raíz |
| $c_i=d_i/\rho_i$, $s_i=b_i/\rho_i$ | 2 div. | 2 |
| $r_{i,i+1}=c_ie_i+s_id_{i+1}$ | 2 mult., 1 suma | 3 |
| nuevo $d_{i+1}=-s_ie_i+c_id_{i+1}$ | 2 mult., 1 resta | 3 |
| nuevo $e_{i+1}=c_ie_{i+1}$ | 1 mult. | 1 |
| $a'_i=c_{i-1}c_ir_{ii}+s_ir_{i,i+1}$ | 3 mult., 1 suma | 4 |
| $b'_i=s_ir_{i+1,i+1}$ | 1 mult. | 1 |
| **Total por $i$** | | **17 + 1 raíz** |

Sumando sobre $i=1,\dots,n-1$ (más 1 multiplicación para $a'_n$): $\approx17n$ flops y $n-1$ raíces cuadradas, o sea **$\approx18n$ operaciones contando cada raíz como una**: $O(n)$. La entrada $(i,i)$ de $R$ es $\rho_i$ y la $(i+1,i)$ queda $0$: no se calculan.

Memoria: $O(n)$ (unos pocos vectores; nunca se arma una matriz $n\times n$). Verificado midiendo tiempos: $4.8\times10^{-5}$ s ($n=10^3$), $4.4\times10^{-4}$ s ($n=10^4$), $4.7\times10^{-3}$ s ($n=10^5$). Crece **linealmente**.

> [!comparacion] Costo de una iteración QR según la estructura
> | Matriz | Cómo | Costo por iteración |
> |---|---|---|
> | Densa | Householder ($QR$) + producto $RQ$ | $O(n^3)$ |
> | Upper Hessenberg | $n-1$ Givens + $RQ$ ([[3.7 - Conteo Givens en Hessenberg\|Problema 3.7]]) | $O(n^2)$ |
> | **Tridiagonal simétrica** | $n-1$ Givens, solo diagonal y subdiagonal | $O(n)$ ($\approx18n$) |
>
> Por eso el algoritmo práctico para simétricas es: reducir **una vez** a tridiagonal (Householder, $O(n^3)$; Hessenberg + simétrica = tridiagonal) y después iterar QR (con shifts y deflación) a $O(n)$ por paso. El costo total de los autovalores queda dominado por la reducción ([[Algoritmo QR - Hessenberg, shifts y deflacion]]).

## Si cambian los datos

| Variante | Qué cambia | Costo por paso |
|---|---|---|
| **Tridiagonal no simétrica** | (a) falla: $RQ$ sigue siendo Hessenberg, pero **no** tridiagonal. Verificado: tras un paso aparecen entradas $\sim1$ por encima de la superdiagonal, y debajo de la subdiagonal todo sigue en $0$ | después del primer paso es Hessenberg general: $O(n^2)$ ([[3.7 - Conteo Givens en Hessenberg\|3.7]]) |
| **Hessenberg** (no tridiagonal) | Sigue valiendo que se conserva la forma ([[7.14 - QR preserva Hessenberg\|7.14]]) y que alcanzan $n-1$ Givens; pero $R$ es triangular llena | $O(n^2)$ |
| **Con shift** $\mu$: $A_k-\mu I=QR$, $A_{k+1}=RQ+\mu I$ | Restar $\mu$ de la diagonal antes y sumarlo después; todo lo demás igual. Sigue siendo simétrica tridiagonal ($RQ+\mu I=Q^TA_kQ$) | $+2n$ flops: sigue siendo $O(n)$ |
| Piden hacerlo **con Householder** | Reflectores de $2\times2$ en las filas $i,i+1$: misma estructura, mismo orden | $O(n)$ |
| **Simétrica pentadiagonal** (banda de ancho 2) | Se conserva la banda (verificado: tras 50 pasos, fuera de la banda $\sim10^{-15}$). Hacen falta 2 rotaciones por columna | $O(n)$ para ancho de banda fijo |
| **Hermítica** (compleja) | (a) con $Q^H$ en lugar de $Q^T$ ([[7.15 - QR preserva hermiticidad\|7.15]]); Givens complejas | $O(n)$ |
| Piden **contar el producto $RQ$ sin explotar la simetría** | Hay que calcular también la superdiagonal y verificar que la segunda superdiagonal se anula | sigue siendo $O(n)$, con más flops |

## Ver también
- [[Algoritmo QR - Hessenberg, shifts y deflacion]]
- [[7.14 - QR preserva Hessenberg]], [[7.15 - QR preserva hermiticidad]]
- [[Rotaciones de Givens]], [[3.7 - Conteo Givens en Hessenberg]]
- [[Parcial 2 2025 - Indice|Parcial 2 (2025)]]
