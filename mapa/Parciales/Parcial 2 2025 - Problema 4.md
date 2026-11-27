---
tags: [parcial, capitulo7]
---

# Parcial 2 (2025) - Problema 4 (25 pts): autovalores con el método QR

## Enunciado

> Consideremos, para $n\in\mathbb{N}$, la matriz de $n\times n$ dada por $A=D+\frac{1}{h^2}\,\text{tridiag}(-1,2,-1)$, donde $D$ es una matriz diagonal de $n\times n$ tal que $D_{ii}=5(ih)^2(1-ih)^3$, con $h=1/(n+1)$.
>
> **(a)** Considerando $n=5$, $10$ y $20$, calcule los autovalores con el método $QR$ con una precisión de $10^{-6}$ e informe cuántas iteraciones fueron necesarias para lograrlo en cada caso.
>
> **(b)** Para cada caso ($n=5$, $10$ y $20$) realice un gráfico donde se vea la evolución de todos los valores de la diagonal (aproximación de los autovalores) simultáneamente.

## Hoja de ruta

> [!algoritmo] Cómo encarar "calcular los autovalores con QR con precisión tol"
> 1. **Armar la matriz y mirar su estructura** (simétrica, tridiagonal, ...). *Por qué:* decide qué teoremas valen (convergencia a diagonal, [[7.15 - QR preserva hermiticidad|7.15]]), qué criterio de parada se puede justificar, y cuánto cuesta cada paso ([[Parcial 2 2025 - Problema 3|Problema 3]]).
> 2. **Estimar antes de calcular:** dónde están los autovalores y qué tan rápido va a converger QR ([[#Antes de calcular - qué esperar]]). *Por qué:* permite detectar errores (si da otra cosa, algo está mal) y explicar los resultados.
> 3. **Implementar QR básico** ($A_{k+1}=R_kQ_k$, [[7.7 - Implementar el algoritmo QR|Problema 7.7]]) guardando la diagonal en cada paso, que se necesita para (b).
> 4. **Elegir y justificar el criterio de parada** ("precisión $10^{-6}$" quiere decir error en los autovalores, no cambio de la diagonal): [[#El criterio de parada]].
> 5. **Informar** iteraciones y autovalores, y **verificar** contra `eigvals`.
> 6. **Graficar** la diagonal en función de $k$ y explicar lo que se ve con la teoría ([[Observacion 7.12]]).

## Antes de calcular - qué esperar

- $A$ es **real, simétrica y tridiagonal**: QR genera tridiagonales simétricas ([[Parcial 2 2025 - Problema 3|Problema 3]]) que convergen a $\text{diag}(\lambda_i)$ ([[7.15 - QR preserva hermiticidad|7.15]]), con los autovalores ordenados de mayor a menor. Esto requiere las hipótesis del [[Teorema 7.11]]: autovalores de módulos distintos (se ve en los resultados) y $X^{-1}$ con factorización LU (vale genéricamente; si fallara, QR convergería igual pero con los autovalores en otro orden).
- **Dónde están los autovalores.** $D$ es una perturbación chica: $\max_i D_{ii}\leq5\max_{x\in[0,1]}x^2(1-x)^3=5\cdot0.03456=0.173$ (máximo en $x=2/5$). Como $D$ es diagonal con entradas en $[0,0.173]$, cada autovalor de $A$ está entre el correspondiente de $\frac1{h^2}\text{tridiag}(-1,2,-1)$ y ese valor $+0.173$ (desigualdad de Weyl, ver [[Cota de error de la diagonal por la parte fuera de la diagonal]]). Los de la tridiagonal se conocen exactamente: $\frac{4}{h^2}\sin^2\frac{j\pi}{2(n+1)}$ ([[Autovalores de la matriz tridiagonal A_N]]). Por ejemplo, con $n=5$: $144\sin^2\frac{\pi}{12}=9.646$ contra $\lambda_{\min}=9.768$.
- **Qué tan rápido.** QR sin shift converge linealmente, y para simétricas la diagonal con tasa $r=\max_i(\lambda_{i+1}/\lambda_i)^2$ ([[Algoritmo QR - definicion y convergencia]]). El cuadrado aparece porque cada entrada diagonal es un **cociente de Rayleigh**, que en simétricas tiene error cuadrático ([[Cociente de Rayleigh y criterio de parada]]). El par más pegado es el de arriba ($\lambda_2/\lambda_1$), que se acerca a 1 al crecer $n$: hay que esperar muchas más iteraciones para $n=20$.
- **Predicción de iteraciones sin correr nada:** $k\approx\dfrac{\ln(\text{tol})}{\ln r}$, con $r\approx\left(\dfrac{\sin^2\frac{(n-1)\pi}{2(n+1)}}{\sin^2\frac{n\pi}{2(n+1)}}\right)^2$ (los dos autovalores más grandes de la tridiagonal; $D$ casi no los cambia). Da 32, 111 y 410 para $n=5,10,20$. Las iteraciones reales son sistemáticamente $\approx1.34$ veces eso, por la constante delante de $r^k$ (ver [[#Si cambian los datos]]).

## (a) Autovalores e iteraciones

### El criterio de parada

Se probaron tres criterios con el QR básico ([[7.7 - Implementar el algoritmo QR|7.7]]):
1. **$\max_i|\Delta(A_k)_{ii}|<10^{-6}$** (el del Problema 7.7, "la diagonal ya no cambia"): para **antes de tiempo**, y el error real en ese momento todavía es mayor que $10^{-6}$. *Por qué:* con convergencia lineal de tasa $r$, el cambio en un paso es $\approx(1-r)\times$ el error, y $1-r$ es chico cuando $r\approx1$.
2. **Error real** $\max_i|(A_k)_{ii}-\lambda_i|<10^{-6}$, comparando con `eigvals`: es exactamente lo que se pide, pero solo sirve para **verificar**, porque usa los autovalores exactos.
3. **Cota garantizada a posteriori:** $2\max_i|a^{(k)}_{i+1,i}|<10^{-6}$. *Por qué garantiza el error:* escribiendo $A_k=\Lambda_k+E_k$ ($\Lambda_k$ su diagonal, $E_k$ el resto), cada autovalor está a distancia $\leq\|E_k\|_2$ de "su" entrada diagonal, y para una tridiagonal simétrica $\|E_k\|_2\leq\|E_k\|_\infty\leq2\max_i|a^{(k)}_{i+1,i}|$. Demostración con lo visto en el curso: [[Cota de error de la diagonal por la parte fuera de la diagonal]]. Es **pesimista**: la diagonal converge como el **cuadrado** de la subdiagonal, así que este criterio hace el doble de iteraciones de las necesarias.

| $n$ | (1) $\Delta$diag $<10^{-6}$ | error real en ese $k$ | (2) error real $<10^{-6}$ | (3) garantizado | $\max_i\lambda_{i+1}/\lambda_i$ |
|---|---|---|---|---|---|
| 5 | 41 | $1.3\times10^{-6}$ (no alcanza) | **42** | 84 | 0.80376 |
| 10 | 133 | $6.7\times10^{-6}$ (no alcanza) | **149** | 298 | 0.93960 |
| 20 | 450 | $2.9\times10^{-5}$ (no alcanza) | **550** | 1100 | 0.98326 |

**Respuesta: 42, 149 y 550 iteraciones** (QR sin shift, error real $<10^{-6}$ en todos los autovalores). Con el criterio garantizado (3), exactamente el **doble**: 84, 298 y 1100. Es el factor 2 que predice la convergencia cuadrática de la diagonal respecto de la subdiagonal.

> [!idea] Qué escribir en el examen
> Decir **qué criterio se usó y por qué**. Lo más sólido: usar el (3), que garantiza la precisión sin conocer los autovalores, informar 84, 298 y 1100, y agregar que el error real ya era $<10^{-6}$ en 42, 149 y 550 (verificado con `eigvals`). Si se usa el (1), aclarar que no garantiza la precisión pedida.

### Autovalores (ordenados de mayor a menor, iguales a `eigvals` a 6 decimales)

- **$n=5$:** $134.475734,\ 108.085838,\ 72.084234,\ 36.085844,\ 9.767964$.
- **$n=10$:** $474.319180,\ 445.669088,\ 400.560104,\ 342.613925,\ 276.523610,\ 207.643231,\ 141.553066,\ 83.607524,\ 38.502395,\ 9.924482$.
- **$n=20$:** $1754.270667,\ 1724.900944,\ 1676.738341,\ 1610.826077,\ 1528.635143,\ 1432.001366,\ 1323.083349,\ 1204.314126,\ 1078.346804,\ 947.995282,\ 816.171397,\ 685.819877,\ 559.852561,\ 441.083352,\ 332.165361,\ 235.531648,\ 153.340891,\ 87.429276,\ 39.270535,\ 9.972994$.

### Código

Para una variante del enunciado alcanza con cambiar la función `d` (las entradas de $D$), los `n` y la `tol`.

```julia
using LinearAlgebra

# ---------- datos del problema (para una variante, cambiar solo esto) ----------
d(x) = 5 * x^2 * (1 - x)^3       # D_ii = d(i h)
ns = (5, 10, 20)
tol = 1e-6
# --------------------------------------------------------------------------------

function matrizA(n)
    h = 1 / (n + 1)
    D = Diagonal([d(i*h) for i in 1:n])
    T = SymTridiagonal(fill(2.0, n), fill(-1.0, n-1))
    return Matrix(D + T/h^2)
end

# criterio = :garantizado  → para cuando 2 max|a_{i+1,i}| < tol (error < tol asegurado)
# criterio = :diagonal     → para cuando la diagonal cambia menos que tol (puede parar antes de tiempo)
function qr_autovalores(A; tol=1e-6, criterio=:garantizado, kmax=100_000)
    Ak = copy(A)
    hist = [diag(Ak)]                       # evolución de la diagonal (para la parte (b))
    for k in 1:kmax
        F = qr(Ak)
        Ak = F.R * Matrix(F.Q)              # A_{k+1} = R_k Q_k
        push!(hist, diag(Ak))
        if criterio == :garantizado
            listo = 2 * maximum(abs.(diag(Ak, -1))) < tol
        else
            listo = maximum(abs.(hist[end] - hist[end-1])) < tol
        end
        if listo
            return diag(Ak), k, hist
        end
    end
    @warn "no convergió en $kmax iteraciones"
    return diag(Ak), kmax, hist
end

for n in ns
    A = matrizA(n)
    λ, k, hist = qr_autovalores(A; tol=tol)

    # verificación: primera iteración con error real < tol, comparando con eigvals
    exactos = sort(eigvals(Symmetric(A)), rev=true)
    errores = [maximum(abs.(dk - exactos)) for dk in hist]
    k_real = findfirst(<(tol), errores) - 1

    println("n = $n: criterio garantizado $k iteraciones; error real < tol desde k = $k_real")
    println("    autovalores: ", round.(λ, digits=6))
end
```

> [!idea] Con shift y deflación es otra historia
> Con shift de Wilkinson y deflación ([[Algoritmo QR - Hessenberg, shifts y deflacion]], código en la nota de teoría), la misma precisión se alcanza en **9, 20 y 40** iteraciones totales para $n=5,10,20$: unas 2 por autovalor, contra 42, 149 y 550. El enunciado pide "el método QR" a secas; si se usa la versión con shifts conviene aclararlo. Y si se implementa con Givens en $O(n)$ por paso ([[Parcial 2 2025 - Problema 3|Problema 3]]), el costo total es ínfimo.

## (b) Evolución de la diagonal

Izquierda: las $n$ entradas $(A_k)_{ii}$ en función de $k$, con los autovalores exactos en gris punteado. Derecha: el error de cada entrada en escala logarítmica, la línea punteada en $10^{-6}$ y la línea roja vertical en la iteración en que **todas** quedan por debajo.

### Código del gráfico

Usa `matrizA` y `qr_autovalores` del bloque de (a).

```julia
using LinearAlgebra, CairoMakie

# matrizA y qr_autovalores: del bloque anterior
function grafico_diagonal(n)
    A = matrizA(n)
    λ = sort(eigvals(Symmetric(A)), rev=true)       # exactos, de mayor a menor
    autovalores, iteraciones, hist = qr_autovalores(A)

    # primera iteración con todos los errores < 1e-6
    errores = [maximum(abs.(dk - λ)) for dk in hist]
    k_preciso = findfirst(<(1e-6), errores) - 1

    pasos = 0:length(hist)-1
    fig = Figure(size=(820, 380))

    # izquierda: las n entradas de la diagonal de A_k
    ax1 = Axis(fig[1, 1], xlabel="k", ylabel="(A_k)ᵢᵢ", title="n = $n: diagonal de A_k")
    for i in 1:n
        lines!(ax1, pasos, [dk[i] for dk in hist])
    end
    hlines!(ax1, λ, color=(:gray, 0.4), linestyle=:dash)   # autovalores exactos

    # derecha: el error de cada entrada, en escala log
    ax2 = Axis(fig[1, 2], xlabel="k", ylabel="|(A_k)ᵢᵢ − λᵢ|", yscale=log10,
               title="error de cada entrada diagonal")
    for i in 1:n
        lines!(ax2, pasos, [max(abs(dk[i] - λ[i]), 1e-16) for dk in hist])
    end
    hlines!(ax2, [1e-6], color=:black, linestyle=:dot)
    vlines!(ax2, [k_preciso], color=:red, linestyle=:dash)

    return fig
end

# un gráfico por caso (en Pluto, cada uno en su celda)
grafico_diagonal(5)
grafico_diagonal(10)
grafico_diagonal(20)
```

**$n=5$**

![[parcial2-p4-diagonal-n5.png]]

**$n=10$**

![[parcial2-p4-diagonal-n10.png]]

**$n=20$**

![[parcial2-p4-diagonal-n20.png]]

Lo que se ve, y por qué:
- Arranca con toda la diagonal igual a $\approx2/h^2$ (más $D_{ii}$), y en pocas iteraciones las entradas **se separan** y se ordenan de mayor a menor. *Por qué:* $A_k$ converge a $\text{diag}(\lambda_1,\dots,\lambda_n)$ con $\lambda_1>\cdots>\lambda_n$ ([[Teorema 7.11]] y [[7.15 - QR preserva hermiticidad|7.15]]).
- Las entradas de **abajo** (autovalores chicos) convergen primero y rapidísimo. *Por qué:* la esquina $(n,n)$ hace de "potencias inversas", con tasa $(\lambda_n/\lambda_{n-1})^2\approx\frac1{16}$ ([[Observacion 7.12]]); los autovalores chicos de la tridiagonal están bien separados en términos relativos ($\lambda_{n-1}\approx4\lambda_n$).
- Las de **arriba** (autovalores grandes, muy juntos en términos relativos) son las últimas. Las dos primeras curvas de error bajan juntas y paralelas: su tasa común $(\lambda_2/\lambda_1)^2$ es la que determina el total de iteraciones. *Por qué:* la esquina $(1,1)$ es el método de las potencias, con tasa $\lambda_2/\lambda_1$ ([[Observacion 7.12]]).
- Algunas entradas tienen un **sobrepico** transitorio (suben por encima de su valor final y bajan) antes de converger.

## Si cambian los datos

Todos los números de esta tabla se calcularon con el código de (a).

**Otros $n$ y otra tolerancia** (QR sin shift; iteraciones):

| $n$ | tol | (1) $\Delta$diag | (2) error real | (3) garantizado | predicción $\ln(\text{tol})/\ln r$ |
|---|---|---|---|---|---|
| 5 | $10^{-6}$ | 41 | 42 | 84 | 31.6 |
| 10 | $10^{-6}$ | 133 | 149 | 298 | 110.9 |
| 15 | $10^{-6}$ | 270 | 318 | 636 | 236.7 |
| 20 | $10^{-6}$ | 450 | 550 | 1100 | 409.1 |
| 25 | $10^{-6}$ | 672 | 845 | 1690 | 628.2 |
| 30 | $10^{-6}$ | 933 | 1202 | 2405 | 893.8 |
| 5 | $10^{-8}$ | 51 | 53 | 105 | 42.2 |
| 10 | $10^{-8}$ | 169 | 186 | 372 | 147.8 |
| 20 | $10^{-8}$ | 587 | 686 | 1373 | 545.5 |

El cociente "error real / predicción" es $\approx1.33$ en todos los casos, y "garantizado / error real" es siempre $\approx2$.

**Otras variantes:**

| Variante | Qué hacer | Qué esperar |
|---|---|---|
| **Otra $D$** | Cambiar `d(x)` | Casi no cambia nada si $D$ es chica frente a $1/h^2$: con $D=0$, 42/149/551; con $D_{ii}=10\,ih$, 44/151/556 (error real) |
| Piden **con shift** | Usar `qr_shift_deflacion` de [[Algoritmo QR - Hessenberg, shifts y deflacion]] (Rayleigh o Wilkinson) | Wilkinson: 9/20/40 iteraciones totales |
| Piden **solo el mayor** o **solo el menor** autovalor | Potencias ([[7.2 - Potencias en la matriz A_N\|7.2]]) o potencias inversas ([[7.4 - Potencias inversas en la matriz A_N\|7.4]]) | Potencias: muy lento (tasa $\lambda_2/\lambda_1\to1$). Inversas: rápido (tasa $\approx\frac14$) |
| Piden también los **autovectores** | Acumular $P_k=Q_0Q_1\cdots Q_k$ ([[7.15 - QR preserva hermiticidad\|7.15]], código de verificación) | Las columnas de $P_k$ convergen a los autovectores, salvo signo |
| Matriz **no simétrica** | El criterio (3) ya no vale (la cota usa simetría). QR converge a triangular superior ([[Teorema 7.11]]); parar cuando la subdiagonal es chica y verificar con `eigvals` | Puede no converger si hay autovalores complejos o de igual módulo ([[Algoritmo QR - definicion y convergencia|Observación 7.13]]) |
| Piden el **criterio del 7.7** (cambio de la diagonal) | `criterio=:diagonal` | 41/133/450, pero decir que el error real todavía no es $<10^{-6}$ |

## Ver también
- [[Algoritmo QR - definicion y convergencia]]
- [[Cota de error de la diagonal por la parte fuera de la diagonal]]
- [[7.8 - QR en la matriz A_N]] (la misma matriz sin $D$)
- [[7.9 - QR con shift y deflacion]]
- [[Parcial 2 2025 - Indice|Parcial 2 (2025)]]
