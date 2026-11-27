---
tags: [parcial, capitulo6]
---

# Parcial 2 (2025) - Problema 2 (25 pts): cuatro raíces con Newton-Jacobi

## Enunciado

> Consideremos el sistema no lineal siguiente:
> $$x^3+\log y^2+xy=0.5,\qquad xy^2-x^4e^y=-1.5$$
> **(a)** ¿Cuántas soluciones tiene en el cuadrado $[-4,4]\times[-4,4]$? Describa el procedimiento utilizado para responder.
>
> **(b)** Utilizar el método del ejercicio anterior para hallarlas con un error menor a $10^{-6}$. Describa cómo lo hizo.

Escribimos el sistema como $f=0$, $g=0$ **pasando todo a un lado**:
$$
f(x,y)=x^3+\log(y^2)+xy-0.5,\qquad g(x,y)=xy^2-x^4e^y+1.5
$$
($\log$ natural; $f$ no está definida en $y=0$). Derivadas:
$$
f_x=3x^2+y,\quad f_y=\frac2y+x,\qquad g_x=y^2-4x^3e^y,\quad g_y=2xy-x^4e^y.
$$
(Para $f_y$: $\frac{\partial}{\partial y}\log(y^2)=\frac{2y}{y^2}=\frac2y$, válido para $y$ positivo y negativo.)

## Hoja de ruta

> [!algoritmo] Cómo encarar "¿cuántas soluciones hay? Hallarlas con error $<\text{tol}$"
> 1. **Pasar el sistema a la forma $f=0$, $g=0$** y anotar dónde **no** está definido (acá $y=0$, por el $\log$). *Por qué:* el método y los gráficos necesitan $f$ y $g$, y las zonas donde no están definidas son las que esconden sorpresas.
> 2. **Derivar a mano y chequear las derivadas numéricamente** (diferencias centradas, en el código de abajo). *Por qué:* una derivada mal escrita hace que el método converja lento o a ninguna parte, y es el error más común bajo presión.
> 3. **Graficar las curvas de nivel cero** de $f$ y $g$ en el dominio pedido: cada cruce es una solución. *Por qué:* es la forma estándar de contar raíces y de conseguir valores iniciales ([[6.11 - Cuatro ceros y fminsearch|Problema 6.11]], [[6.12 - Todas las raices de dos sistemas|Problema 6.12]]).
> 4. **Confirmar la cuenta** con una búsqueda desde muchos puntos iniciales y mirando con cuidado las zonas delicadas del gráfico. *Por qué:* un gráfico puede esconder raíces (cruces casi tangentes, o más chicos que la resolución de la grilla).
> 5. **Para cada raíz, elegir la variante de Newton-Jacobi** según $|q|$ evaluado en el valor inicial ([[Parcial 2 2025 - Problema 1|Problema 1]]).
> 6. **Iterar con un criterio de parada que garantice el error pedido**, y justificar por qué lo garantiza ([[#Criterio de parada]]).
> 7. **Verificar**: residuo $\|F\|$ chico y comparación con una raíz calculada por otro método (Newton completo).

## (a) Hay **4** soluciones

### Procedimiento

1. **Gráfico** de las curvas de nivel cero de $f$ y $g$ en $[-4,4]^2$ (grilla de $1601\times1601$, excluyendo $y=0$): se ven 4 cruces.
2. **Búsqueda exhaustiva con Newton completo** ([[Metodo de Newton - definicion y buena definicion|Newton]] converge rápido desde cerca de cualquier raíz con jacobiano invertible, Teorema 6.23) desde los $81\times81$ puntos de una grilla en el cuadrado (descartando $y=0$), quedándose con los límites que cumplen $\|F\|<10^{-10}$, que caen en el cuadrado y que distan más de $10^{-7}$ entre sí. Resultado: **exactamente 4 raíces distintas**, las mismas del gráfico.
3. **Chequeo de la zona delicada $y\approx0$.** $\log y^2\to-\infty$, así que la curva $f=0$ tiene dos ramas que se pegan al eje $y=0$ para $x\gtrsim2.2$ (en el gráfico parecen un "pico"). Pero ahí no puede haber raíces: para $|y|$ chico y $x\geq2$, $g(x,y)\approx-x^4+1.5<0$. La curva $g=0$ cruza $y=0$ en $x=1.5^{1/4}\approx1.107$, donde $f=0$ exige $\log y^2\approx-0.86$, o sea $|y|\approx0.65$: son justamente dos de las raíces encontradas.

![[parcial2-p2-curvas.png]]

### Código del gráfico

Autocontenido. Incluye la búsqueda exhaustiva de raíces con Newton completo desde una grilla.

```julia
using LinearAlgebra, CairoMakie

f(x, y) = x^3 + log(y^2) + x*y - 0.5
g(x, y) = x*y^2 - x^4*exp(y) + 1.5

# derivadas parciales
fx(x, y) = 3x^2 + y
fy(x, y) = 2/y + x
gx(x, y) = y^2 - 4x^3*exp(y)
gy(x, y) = 2x*y - x^4*exp(y)

# sistema y jacobiano en forma vectorial, para Newton completo
F(v) = [f(v...), g(v...)]
J(v) = [fx(v...) fy(v...)
        gx(v...) gy(v...)]

# Búsqueda exhaustiva: Newton completo desde una grilla de 81 x 81 puntos
raices = Vector{Vector{Float64}}()
for a in range(-4, 4, length=81)
    for b in range(-4, 4, length=81)
        if b == 0                        # f no está definida en y = 0
            continue
        end
        v = [a, b]
        convergio = false
        for k in 1:60
            Jv = J(v)
            if any(!isfinite, Jv) || abs(det(Jv)) < 1e-14
                break
            end
            h = Jv \ F(v)
            v = v - h
            if !all(isfinite, v) || v[2] == 0
                break
            end
            if norm(h) < 1e-13
                convergio = true
                break
            end
        end
        dentro = all(abs.(v) .<= 4)
        nueva = all(norm(v - r) > 1e-7 for r in raices)
        if convergio && dentro && norm(F(v)) < 1e-10 && nueva
            push!(raices, v)
        end
    end
end
println(length(raices), " raíces: ", raices)        # 4

# Gráfico de las curvas de nivel cero y las raíces
# f no está definida en y = 0: ahí devolvemos NaN (contour lo saltea)
function f_o_nan(a, b)
    if abs(b) < 1e-12
        return NaN
    end
    return f(a, b)
end

r = range(-4, 4, length=1601)
zf = [f_o_nan(a, b) for a in r, b in r]
zg = [g(a, b) for a in r, b in r]

fig = Figure(size=(560, 520))
ax = Axis(fig[1, 1], aspect=DataAspect(), xlabel="x", ylabel="y",
          title="f = 0 (rojo), g = 0 (azul)")
contour!(ax, r, r, zf, levels=[0], color=:firebrick, linewidth=2)
contour!(ax, r, r, zg, levels=[0], color=:steelblue, linewidth=2)
scatter!(ax, [Point2f(p...) for p in raices], color=:black, markersize=10)
hlines!(ax, [0], color=:gray, linestyle=:dot)
limits!(ax, -4, 4, -4, 4)

fig
```

(Por qué no hay `meshgrid`: en Julia la grilla se arma con una comprensión, y `zf[i, j]` es $f$ en $(r_i,r_j)$, que es lo que espera `contour!`. Ver [[Julia vs MATLAB-Octave#Las trampas - código que corre pero hace otra cosa|trampa 14]].)

### Las raíces

| | $(x_*,y_*)$ | $q=\dfrac{f_yg_x}{f_xg_y}$ | ¿qué variante converge? |
|---|---|---|---|
| $r_1$ | $(-0.9489083980,\ -1.1439295158)$ | $-2.1708$ | intercambiada ($\rho=0.679$) |
| $r_2$ | $(-0.3804568617,\ \ \ 1.8914467799)$ | $-0.9292$ | original ($\rho=0.964$) |
| $r_3$ | $(\ \ 1.0077091405,\ \ \ 0.5758992463)$ | $12.7616$ | intercambiada ($\rho=0.280$) |
| $r_4$ | $(\ \ 1.3467686664,\ -0.5472362646)$ | $-0.7475$ | original ($\rho=0.865$) |

(Las raíces de referencia se calcularon con Newton completo hasta precisión de máquina, $\|F\|\sim10^{-16}$.)

## (b) Con Newton-Jacobi

### Elegir la variante en cada raíz

Según el [[Parcial 2 2025 - Problema 1|Problema 1]]: con $|q|<1$, la **original** ($x$ desde $f$, $y$ desde $g$), con factor $\rho=\sqrt{|q|}$ por paso; con $|q|>1$, la **intercambiada** ($x$ desde $g$, $y$ desde $f$), con factor $\rho=1/\sqrt{|q|}$.

En la práctica $q$ se evalúa en la aproximación leída del gráfico ($x_0$), porque la raíz no se conoce. Ojo que eso puede quedar justo: en $r_4$, $q(x_0)=-0.990$ (en la raíz, $-0.748$). Elige bien, pero por poco. Si da $|q|\approx1$, conviene acercarse un poco más (por ejemplo con unos pasos de Newton completo) antes de decidir, o probar las dos variantes y quedarse con la que achica los pasos.

### Criterio de parada

El enunciado pide **error** $<10^{-6}$, no paso $<10^{-6}$: hay que justificar que el criterio de parada garantiza el error. El [[Parcial 2 2025 - Problema 1|Problema 1]] da la herramienta: $G'(x_*)^2=qI$, así que **cada dos pasos el error se multiplica por el escalar $q$**:
$$
x_k-x_*\approx q\,(x_{k-2}-x_*).
$$
Despejando $x_*$ de esa relación:
$$
x_{k-2}-x_*\approx\frac{x_{k-2}-x_k}{1-q}\qquad\Longrightarrow\qquad\|x_k-x_*\|\approx\frac{|q|}{|1-q|}\,\|x_k-x_{k-2}\|.
$$
Este **estimador a posteriori** usa solo iterados ya calculados y $q$ evaluado en el iterado actual (para la variante intercambiada, $q$ se reemplaza por $1/q$). Se para cuando el estimador es $<10^{-6}$.

*Por qué es confiable:* la relación $x_k-x_*\approx q(x_{k-2}-x_*)$ es exacta salvo términos de orden $\|x_{k-2}-x_*\|^2$, que ya son despreciables cuando el error es $\sim10^{-6}$. Verificado: en las cuatro raíces el estimador coincide con el error real en las 3 cifras que se muestran (tabla de abajo). Es la versión "de dos pasos" de la cota a posteriori $\frac{\gamma}{1-\gamma}\|x_k-x_{k-1}\|$ de las [[Contracciones y teorema de punto fijo|contracciones]]. Hace falta la de dos pasos porque en un solo paso el error **gira** cuando $q<0$ (los autovalores de $G'$ son imaginarios), y el cociente de un paso no es una constante.

### Código

Para una variante del enunciado alcanza con cambiar las seis funciones del bloque "datos del problema" y los valores iniciales.

```julia
using LinearAlgebra

# ---------- datos del problema (para una variante, cambiar solo esto) ----------
f(x, y) = x^3 + log(y^2) + x*y - 0.5
g(x, y) = x*y^2 - x^4*exp(y) + 1.5

fx(x, y) = 3x^2 + y
fy(x, y) = 2/y + x
gx(x, y) = y^2 - 4x^3*exp(y)
gy(x, y) = 2x*y - x^4*exp(y)

iniciales = [(-0.9, -1.1), (-0.4, 1.9), (1.0, 0.6), (1.3, -0.5)]   # leídos del gráfico
# --------------------------------------------------------------------------------

# Chequeo de las derivadas a mano contra diferencias centradas.
# Si alguna está mal, la diferencia da del orden de 1 (no de 1e-9).
function chequear_derivadas(x, y; δ=1e-6)
    nfx = (f(x + δ, y) - f(x - δ, y)) / (2δ)
    nfy = (f(x, y + δ) - f(x, y - δ)) / (2δ)
    ngx = (g(x + δ, y) - g(x - δ, y)) / (2δ)
    ngy = (g(x, y + δ) - g(x, y - δ)) / (2δ)
    return maximum(abs.([nfx - fx(x, y), nfy - fy(x, y), ngx - gx(x, y), ngy - gy(x, y)]))
end
chequear_derivadas(0.7, 1.3)          # ≈ 1e-10: las derivadas están bien

q(x, y) = fy(x, y) * gx(x, y) / (fx(x, y) * gy(x, y))

# swap = false: x se actualiza con f, y con g   (sirve si |q| < 1)
# swap = true:  x se actualiza con g, y con f   (sirve si |q| > 1)
# Para cuando el error estimado (cada dos pasos) es menor que tol.
function newton_jacobi(x, y; swap=false, tol=1e-6, kmax=10_000)
    xs = [x]
    ys = [y]
    for k in 1:kmax
        if swap
            xn = x - g(x, y) / gx(x, y)
            yn = y - f(x, y) / fy(x, y)
        else
            xn = x - f(x, y) / fx(x, y)
            yn = y - g(x, y) / gy(x, y)
        end
        x = xn
        y = yn
        push!(xs, x)
        push!(ys, y)
        if k >= 2
            factor = q(x, y)                # el error se multiplica por esto cada 2 pasos
            if swap
                factor = 1 / factor
            end
            paso2 = max(abs(x - xs[end-2]), abs(y - ys[end-2]))
            error_estimado = abs(factor) / abs(1 - factor) * paso2
            if error_estimado < tol
                return x, y, k, error_estimado
            end
        end
    end
    @warn "no convergió en $kmax iteraciones"
    return x, y, kmax, NaN
end

for (x0, y0) in iniciales
    usar_swap = abs(q(x0, y0)) > 1
    x, y, k, est = newton_jacobi(x0, y0; swap=usar_swap)
    residuo = max(abs(f(x, y)), abs(g(x, y)))
    println("x0 = ($x0, $y0), swap = $usar_swap  →  ($x, $y)")
    println("    $k iteraciones, error estimado $est, residuo $residuo")
end
```

### Resultados

| raíz | $x_0$ | variante | $\rho$ teórico | iteraciones | error estimado | error real (vs. Newton completo) | $e_{k+2}/e_k$ medido vs. $\vert q\vert ^{\pm1}$ |
|---|---|---|---|---|---|---|---|
| $r_1$ | $(-0.9,-1.1)$ | intercambiada | 0.679 | **28** | $9.51\times10^{-7}$ | $9.51\times10^{-7}$ | $0.4607$ vs. $1/2.1708=0.4607$ |
| $r_2$ | $(-0.4,\ \ 1.9)$ | original | 0.964 | **270** | $9.57\times10^{-7}$ | $9.57\times10^{-7}$ | $0.9292$ vs. $0.9292$ |
| $r_3$ | $(\ \ 1.0,\ \ 0.6)$ | intercambiada | 0.280 | **8** | $8.63\times10^{-7}$ | $8.63\times10^{-7}$ | $0.0784$ vs. $1/12.76=0.0784$ |
| $r_4$ | $(\ \ 1.3,-0.5)$ | original | 0.865 | **76** | $7.90\times10^{-7}$ | $7.90\times10^{-7}$ | $0.7475$ vs. $0.7475$ |

Las cuatro raíces quedan con error $<10^{-6}$, y la iteración en que para el estimador es **exactamente** la primera con error real $<10^{-6}$. El cociente cada dos pasos reproduce $|q|$ (o $1/|q|$), como predice $G'(x_*)^2=qI$.

Un criterio más simple, "parar cuando el paso es $<10^{-9}$", también deja el error por debajo de $10^{-6}$ (comprobado: errores finales $<10^{-9}$), pero es menos justificable, porque no dice cuánto error queda, y hace unas 1.8 veces más iteraciones: 48, 488, 14 y 127.

**Con la variante equivocada no funciona**, confirmando el Problema 1:
- En $r_1$ y $r_3$ ($|q|>1$), la original arrancando a $0.05$ de la raíz se aleja y termina en **otra** raíz ($r_4$, en los dos casos).
- En $r_2$ y $r_4$, la intercambiada tiene $\rho=1.037$ y $1.157$: desde cerca de $r_2$ diverge (NaN), y desde cerca de $r_4$ se va a $r_3$.

> [!pendiente] Newton-Jacobi es lineal y puede ser muy lento
> En $r_2$ hacen falta 270 iteraciones para $10^{-6}$, porque $\sqrt{|q|}=0.964$ está cerca de 1. Newton completo, desde el mismo $x_0=(-0.4,1.9)$, da pasos $2\times10^{-2},\ 7\times10^{-4},\ 6\times10^{-7},\ 4\times10^{-13}$: precisión de máquina en 5 pasos. La ventaja de Newton-Jacobi es que solo usa derivadas "diagonales" y no resuelve sistemas, pero eso se paga en velocidad.

## Si cambian los datos

| Cambio | Qué hacer | Qué esperar |
|---|---|---|
| **Otro sistema** | Cambiar `f`, `g` y sus cuatro derivadas en el bloque de datos; correr `chequear_derivadas`; rehacer el gráfico para leer los `iniciales` | Lo mismo: elegir la variante por $\vert q(x_0)\vert$ en cada raíz |
| **Otro dominio** (por ejemplo $[-2,2]^2$) | Cambiar los `range(-4, 4, ...)` del gráfico y de la búsqueda, y el `abs.(v) .<= 4` | La búsqueda cuenta solo las raíces del nuevo dominio |
| **$f$ o $g$ no definidas en algún lugar** (logaritmos, raíces, divisiones) | Excluir esa zona en la búsqueda (como `b == 0`) y en el gráfico (devolver `NaN`); argumentar a mano qué pasa cerca | Ver el paso 3 del procedimiento de (a) |
| **Otra tolerancia** (por ejemplo $10^{-8}$) | Cambiar `tol` | Cada dos pasos se gana un factor $\vert q\vert$: para dos dígitos más hacen falta $\approx\frac{4\ln10}{\ln(1/\vert q\vert)}$ pasos más (≈125 en $r_2$, ≈4 en $r_3$) |
| **Alguna raíz con $\vert q\vert\approx1$** | Las dos variantes son lentas o inseguras: decirlo, y usar Newton completo ([[6.9 - Programar Newton\|Problema 6.9]]) o acercarse antes de elegir | Si $\vert q\vert=1$ en la raíz, no hay garantía ([[6.1 - Rho igual a 1 no decide\|Problema 6.1]]) |
| Piden **Newton completo** | `newton` del [[6.9 - Programar Newton\|Problema 6.9]] con `F` y `J` del bloque del gráfico | Cuadrática: 4 a 6 pasos por raíz |
| Piden **Gauss-Seidel no lineal** | En el código, calcular `yn` con `xn` en lugar de `x` | Factor $\vert q\vert$ por paso (en vez de $\sqrt{\vert q\vert}$): la mitad de iteraciones. No arregla $\vert q\vert>1$ ([[Parcial 2 2025 - Problema 1#Si cambian los datos]]) |
| Piden **estimar la velocidad** | Medir $e_{k+2}/e_k$ (o $\Vert x_{k+2}-x_k\Vert/\Vert x_k-x_{k-2}\Vert$ si no se conoce la raíz) | Tiende a $\vert q\vert$ (o $1/\vert q\vert$): convergencia lineal |

## Ver también
- [[Parcial 2 2025 - Problema 1]] (la teoría)
- [[6.11 - Cuatro ceros y fminsearch]], [[6.12 - Todas las raices de dos sistemas]] (mismo procedimiento gráfico + Newton)
- [[Tablas Comparativas - Punto fijo vs Newton]]
- [[Parcial 2 2025 - Indice|Parcial 2 (2025)]]
