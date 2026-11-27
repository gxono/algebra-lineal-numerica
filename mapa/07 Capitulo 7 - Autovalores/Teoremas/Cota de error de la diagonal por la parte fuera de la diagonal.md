---
tags: [capitulo7, teorema]
---

# Cota de error de la diagonal por la parte fuera de la diagonal (Bauer-Fike, Weyl)

> [!idea]
> Si una matriz simétrica es "casi diagonal", sus entradas diagonales aproximan los autovalores con un error **no mayor que la norma de lo que queda fuera de la diagonal**. Sirve como criterio de parada **garantizado** para el algoritmo QR: no hace falta conocer los autovalores para saber cuánto error tiene la diagonal. Se usa en el [[Parcial 2 2025 - Problema 4|Parcial 2 (2025), Problema 4]].
>
> No está en el apunte. La demostración de abajo usa solo cosas del Capítulo 4 (normas inducidas y radio espectral).

## Enunciado

Sea $B\in\mathbb{R}^{n\times n}$ simétrica, y escribámosla como $B=\Lambda+E$, con $\Lambda=\text{diag}(b_{11},\dots,b_{nn})$ su diagonal y $E$ el resto (diagonal nula, también simétrica). Sea $\varepsilon=\|E\|_2$.

1. **(Bauer-Fike para $\Lambda$ diagonal.)** Todo autovalor $\lambda$ de $B$ está a distancia $\leq\varepsilon$ de alguna entrada diagonal: $\min_i|\lambda-b_{ii}|\leq\varepsilon$.
2. **(Emparejamiento.)** Si los intervalos $[b_{ii}-\varepsilon,\,b_{ii}+\varepsilon]$ son disjuntos dos a dos, cada uno contiene **exactamente un** autovalor de $B$.
3. **(Cota práctica.)** $\varepsilon=\|E\|_2\leq\|E\|_\infty$. Si $B$ es **tridiagonal** con subdiagonal $\beta_1,\dots,\beta_{n-1}$, entonces $\|E\|_\infty\leq2\max_i|\beta_i|$.

Consecuencia para QR: si $2\max_i|a^{(k)}_{i+1,i}|<\text{tol}$ (y las entradas diagonales están separadas por más de $2\,\text{tol}$), cada entrada diagonal de $A_k$ aproxima "su" autovalor con error $<\text{tol}$.

> [!demostracion]+
> **1.** Si $\lambda=b_{ii}$ para algún $i$, no hay nada que probar. Si no, $\Lambda-\lambda I$ es diagonal e invertible, y
> $$B-\lambda I=(\Lambda-\lambda I)+E=(\Lambda-\lambda I)\big(I+(\Lambda-\lambda I)^{-1}E\big).$$
> Como $\lambda$ es autovalor de $B$, el lado izquierdo es singular, así que $I+(\Lambda-\lambda I)^{-1}E$ es singular: $-1$ es autovalor de $(\Lambda-\lambda I)^{-1}E$. Entonces, usando que el radio espectral es menor o igual que cualquier norma inducida ([[Radio espectral acotado por norma inducida]]) y la submultiplicatividad:
> $$1\leq\rho\big((\Lambda-\lambda I)^{-1}E\big)\leq\|(\Lambda-\lambda I)^{-1}\|_2\,\|E\|_2=\frac{\varepsilon}{\min_i|b_{ii}-\lambda|}.$$
> (La norma 2 de una diagonal es el máximo módulo de sus entradas, y las de $(\Lambda-\lambda I)^{-1}$ son $1/(b_{ii}-\lambda)$.) Despejando, $\min_i|b_{ii}-\lambda|\leq\varepsilon$.
>
> **2.** Considerar $B(t)=\Lambda+tE$ para $t\in[0,1]$. Para cada $t$, la parte (1) aplicada a $B(t)$ (con $\|tE\|_2\leq\varepsilon$) dice que todos sus autovalores están en la unión de los intervalos. Los autovalores de $B(t)$ dependen en forma **continua** de $t$ (son las raíces de un polinomio cuyos coeficientes son continuos en $t$), y como los intervalos son disjuntos, un autovalor no puede saltar de un intervalo a otro. En $t=0$ los autovalores son exactamente los $b_{ii}$, uno en cada intervalo. Luego en $t=1$ sigue habiendo exactamente uno en cada intervalo.
>
> **3.** $E$ es simétrica, así que $\|E\|_2=\rho(E)$ ([[4.5(d) - Formula norma 2 matriz simetrica|Problema 4.5(d)]]) y $\rho(E)\leq\|E\|_\infty$ (otra vez [[Radio espectral acotado por norma inducida]]). Para una tridiagonal con diagonal nula, la fila $i$ de $E$ tiene a lo sumo las entradas $\beta_{i-1}$ y $\beta_i$, así que $\|E\|_\infty=\max_i(|\beta_{i-1}|+|\beta_i|)\leq2\max_i|\beta_i|$ ([[4.5(b) - Formula norma infinito|fórmula de la norma infinito]]).

## Relación con la desigualdad de Weyl

La **desigualdad de Weyl** dice algo un poco más fuerte: si $B$ y $\Lambda$ son simétricas y ordenamos sus autovalores de mayor a menor, $|\lambda_i(B)-\lambda_i(\Lambda)|\leq\|B-\Lambda\|_2$ para cada $i$, **sin** pedir que los intervalos sean disjuntos (Horn y Johnson, *Matrix Analysis*, Cor. 4.3.15). Se demuestra con la caracterización min-max de Courant-Fischer, que no está en el curso. Para el parcial alcanza con la versión de arriba, que se demuestra con lo que se vio.

## Dónde se usa
- [[Parcial 2 2025 - Problema 4]]: criterio de parada garantizado para QR sin shift.
- [[Algoritmo QR - Hessenberg, shifts y deflacion]]: la deflación acepta $a_{mm}$ como autovalor cuando $|a_{m,m-1}|$ es chico; esta cota dice cuánto error se comete.
- [[Demostraciones - Capitulo 7]]
