---
tags: [moc, parcial]
---

# Parcial 2 (2025) - Segundo Parcial

Segundo parcial tomado en 2025 (Cálculo Numérico II (LCD) / Análisis Numérico (LMA)), con enunciado completo y resolución justificada y verificada por ejecución, con el mismo estándar que el [[Parcial Modelo - Indice|parcial modelo del primer parcial]]. Abarca los Capítulos 6 (sistemas no lineales) y 7 (autovalores).

Fuente del enunciado: `algebra-lineal-numerica/parciales/parcial-2-2025.pdf`. Todo resuelto acá (no había borrador propio).

**Cuaderno de Pluto para el parcial:** `algebra-lineal-numerica/parcial-2/base-parcial-2.jl`. Tiene los paquetes cargados, todos los algoritmos de los Capítulos 6 y 7 como funciones genéricas (con una prueba cada uno) y una plantilla por problema, con una celda "datos del problema" para cambiar en una variante.

## Problemas

- [[Parcial 2 2025 - Problema 1|Problema 1]] (25 pts) - iteración de **Newton-Jacobi**: convergencia local si $\left|\frac{f_yg_x}{f_xg_y}\right|<1$, y qué hacer si es $>1$.
- [[Parcial 2 2025 - Problema 2|Problema 2]] (25 pts) - un sistema concreto: **4 raíces** en $[-4,4]^2$, calculadas con Newton-Jacobi (eligiendo la variante en cada raíz).
- [[Parcial 2 2025 - Problema 3|Problema 3]] (25 pts) - QR en **tridiagonales simétricas**: se conserva la forma, se implementa con Givens, cuesta $O(n)$ por iteración.
- [[Parcial 2 2025 - Problema 4|Problema 4]] (25 pts) - autovalores de $D+\frac1{h^2}\text{tridiag}(-1,2,-1)$ con QR: 42, 149 y 550 iteraciones para $n=5,10,20$.

## Si el parcial viene igual pero con variaciones

Cada problema tiene la misma estructura, pensada para adaptarlo:
1. **Hoja de ruta:** los pasos en orden, con *por qué* se hace cada uno y qué teorema lo justifica. Es lo que hay que repetir aunque cambien los datos.
2. **Resolución** con las demostraciones abiertas y referencias a las notas de teoría.
3. **Código parametrizado:** un bloque "datos del problema" arriba de todo. Para una variante se cambia solo eso (otras funciones, otra matriz, otros $n$, otra tolerancia) y se vuelve a correr. El P2 trae además un chequeo automático de las derivadas escritas a mano.
4. **Si cambian los datos:** una tabla con las variantes probables, qué cambia en la resolución y el resultado esperado (verificado).

| Problema | Lo que más probablemente cambie | Dónde está |
|---|---|---|
| 1 | Otra variante del método (Gauss-Seidel, $n$ ecuaciones), pedir contracción en vez de Ostrowski, pedir la velocidad | [[Parcial 2 2025 - Problema 1#Si cambian los datos\|P1: Si cambian los datos]] |
| 2 | Otro sistema, otro dominio, otra tolerancia | [[Parcial 2 2025 - Problema 2#Si cambian los datos\|P2: Si cambian los datos]] |
| 3 | No simétrica, Hessenberg, con shift, banda más ancha | [[Parcial 2 2025 - Problema 3#Si cambian los datos\|P3: Si cambian los datos]] |
| 4 | Otros $n$, otra $D$, otra tolerancia, con shift, autovectores | [[Parcial 2 2025 - Problema 4#Si cambian los datos\|P4: Si cambian los datos]] |

## Qué conceptos puso en juego (y dónde ampliarlos)

| Problema | Conceptos centrales | Si hace falta repasar |
|---|---|---|
| 1 | Iteración de punto fijo, jacobiano de $G$, teorema de Ostrowski, analogía con Jacobi lineal | [[Iteracion de punto fijo y teorema de Ostrowski]], [[Teorema 6.8]], [[Metodo de Jacobi]], [[6.8 - Derivada de G en Newton es nula\|6.8]] |
| 2 | Curvas de nivel cero, búsqueda de todas las raíces, criterio de parada vs. error real (estimador a dos pasos), convergencia lineal | [[6.11 - Cuatro ceros y fminsearch\|6.11]], [[6.12 - Todas las raices de dos sistemas\|6.12]], [[Contracciones y teorema de punto fijo]] |
| 3 | QR preserva simetría y Hessenberg, Givens (cuenta completa del paso), conteo de operaciones | [[7.14 - QR preserva Hessenberg\|7.14]], [[7.15 - QR preserva hermiticidad\|7.15]], [[Rotaciones de Givens]], [[3.7 - Conteo Givens en Hessenberg\|3.7]] |
| 4 | QR sin shift, tasas $(\lambda_{i+1}/\lambda_i)^2$, criterio de parada garantizado, esquinas de QR | [[Algoritmo QR - definicion y convergencia]], [[Cota de error de la diagonal por la parte fuera de la diagonal]], [[7.8 - QR en la matriz A_N\|7.8]], [[Observacion 7.12]] |

## Lo que más conviene llevarse

> [!pendiente] Tres ideas que no estaban explícitas en el apunte
> - **Newton-Jacobi:** $G'(x_*)=\begin{pmatrix}0&-f_y/f_x\\-g_x/g_y&0\end{pmatrix}$, $\rho=\sqrt{|q|}$, y $G'(x_*)^2=qI$: el error se multiplica por $q$ cada **dos** pasos. Si $|q|>1$, intercambiar qué ecuación actualiza qué variable da $\rho=1/\sqrt{|q|}$. ([[Parcial 2 2025 - Problema 1|P1]])
> - **Paso QR para tridiagonal simétrica en $O(n)$:** $a'_i=c_{i-1}c_ir_{ii}+s_ir_{i,i+1}$, $b'_i=s_ir_{i+1,i+1}$. ([[Parcial 2 2025 - Problema 3|P3]])
> - **Criterio de parada garantizado para QR en simétricas:** $2\max_i|a_{i+1,i}^{(k)}|<\text{tol}$ ⟹ autovalores con error $<\text{tol}$ ([[Cota de error de la diagonal por la parte fuera de la diagonal|demostración con lo visto en el curso]]). El criterio "la diagonal no cambia más que tol" **para antes de tiempo**. ([[Parcial 2 2025 - Problema 4|P4]])
> - **Estimador del error de Newton-Jacobi:** como $G'(x_*)^2=qI$, vale $\|x_k-x_*\|\approx\frac{|q|}{|1-q|}\|x_k-x_{k-2}\|$. Coincide con el error real, y permite justificar "error $<10^{-6}$" sin conocer la raíz. ([[Parcial 2 2025 - Problema 2|P2]])

## Ver también
- [[Inicio]]
- [[Parcial Modelo - Indice]] (primer parcial)
- [[Capitulo 6 - MOC]], [[Capitulo 7 - MOC]]
- [[Demostraciones - Indice]]
