### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ c24acfb9-36fa-5c42-8f7e-636bb2953226
begin
	import Pkg
	Pkg.activate()          # entorno global: paquetes ya instalados, funciona sin internet
	using LinearAlgebra
	using Printf
	using CairoMakie
	using Optim
	using Symbolics
end

# ╔═╡ f1f4eaec-fb8b-5026-8d14-3c462b78e0bd
md"""
# Parcial 2 — cuaderno base

Herramientas para el **Capítulo 6** (sistemas no lineales) y el **Capítulo 7** (autovalores), y plantillas de los cuatro problemas del **Parcial 2 (2025)**. Las resoluciones explicadas, con teoría y referencias, están en el mapa: `mapa/Parciales/Parcial 2 2025 - Indice.md`.

**Cómo usarlo**

1. Las secciones **Herramientas** no se tocan: son funciones genéricas que reciben todo por argumento (funciones, matrices, tolerancias). Cada una trae una celda de prueba con un ejemplo de resultado conocido.
2. Cada **Plantilla** empieza con una celda **"datos del problema"**. Para una variante del enunciado se cambia solo esa celda, y Pluto recalcula todo lo que depende de ella.
3. Todo el código fue probado: los resultados que se muestran coinciden con los del mapa.

**Contenido:** Paquetes · Herramientas Cap. 6 · Herramientas Cap. 7 · Plantilla P1 · Plantilla P2 · Plantilla P3 · Plantilla P4
"""

# ╔═╡ 82d24a9d-3fe1-5250-856e-1e92707242df
md"""
## Paquetes

Este cuaderno usa el **entorno global de Julia** (`Pkg.activate()`), donde ya están instalados todos los paquetes: así funciona **sin internet**. Pluto lo detecta y desactiva su gestor de paquetes propio.

| Paquete | Para qué |
|---|---|
| `LinearAlgebra` | `norm`, `opnorm`, `qr`, `lu`, `eigvals`, `Diagonal`, `I`, ... |
| `Printf` | `@printf` para tablas prolijas |
| `CairoMakie` | gráficos (curvas de nivel, evolución de la diagonal) |
| `Optim` | `optimize(h, x0, NelderMead())`, el equivalente de `fminsearch` |
| `Symbolics` | derivadas simbólicas, para no equivocarse derivando a mano |

Si alguno faltara: en el REPL, `] add NombreDelPaquete`.
"""

# ╔═╡ d34f226d-a083-51bc-8545-87f55ddee1f2
md"""
# Herramientas del Capítulo 6 — sistemas no lineales

Convención: ``F(x)`` y el jacobiano ``J(x)`` reciben y devuelven **vectores** (`x = [x1, x2]`). Para sistemas de 2×2 escritos con dos funciones ``f(x,y)``, ``g(x,y)`` está `newton_jacobi`, que recibe las funciones por separado.
"""

# ╔═╡ 901f1ad5-0a74-5b07-a1c2-ef284a39b1d6
md"""
### Derivadas: chequeo numérico y cálculo simbólico

`chequear_jacobiano(F, J, x)` compara el jacobiano escrito a mano con diferencias centradas: si da del orden de ``10^{-9}`` está bien; si da del orden de 1, **hay una derivada mal escrita**.
"""

# ╔═╡ e851003c-5664-5c90-a0cc-79b96fde0531
# Jacobiano aproximado con diferencias centradas
function jacobiano_numerico(F, x; δ=1e-6)
	n = length(x)
	Jn = zeros(n, n)
	for j in 1:n
		e = zeros(n)
		e[j] = δ
		Jn[:, j] = (F(x + e) - F(x - e)) / (2δ)
	end
	return Jn
end

# ╔═╡ 4aa09ff2-3e14-5420-86f7-41028cfef56c
# Diferencia máxima entre el jacobiano a mano y el numérico
chequear_jacobiano(F, J, x) = maximum(abs.(J(x) - jacobiano_numerico(F, x)))

# ╔═╡ ff92b489-67c2-5162-a835-3eb0ed888fdc
# variables simbólicas (con otro nombre, para no chocar con x, y de las funciones)
@variables xsim ysim

# ╔═╡ 17c91c99-120c-5dcd-8c01-5dd468a904c0
# Derivadas parciales simbólicas de f(x, y).
# Devuelve las expresiones (para compararlas con las escritas a mano) y las funciones numéricas.
function derivadas_simbolicas(f)
	ex = f(xsim, ysim)
	dx = Symbolics.simplify(Symbolics.derivative(ex, xsim))
	dy = Symbolics.simplify(Symbolics.derivative(ex, ysim))
	fx = build_function(dx, xsim, ysim; expression=Val(false))
	fy = build_function(dy, xsim, ysim; expression=Val(false))
	return (expr_x = dx, expr_y = dy, fx = fx, fy = fy)
end

# ╔═╡ 4a30f297-94c9-5363-8d95-cc7c4cbeaf32
md"""
### Newton

`newton(F, J, x0)` devuelve la solución, la cantidad de iteraciones y la lista de iterados (la "matriz `X`" del Problema 6.9). Para cuando el paso es ``< \text{tol}``. Converge **cuadráticamente** cerca de una raíz con jacobiano invertible (Teoremas 6.23 y 6.24).
"""

# ╔═╡ f263ae92-96d3-52f6-9488-b2aeb065cbbf
function newton(F, J, x0; tol=1e-10, kmax=100)
	x = float.(x0)
	X = [x]
	for k in 1:kmax
		h = J(x) \ F(x)              # paso de Newton: resolver, nunca invertir
		x = x - h
		push!(X, x)
		if norm(h) < tol
			return x, k, X
		end
	end
	@warn "newton: no convergió en $kmax iteraciones"
	return x, kmax, X
end

# ╔═╡ 95b39dc5-9fc2-5a1c-989c-02dc9c97650b
# Newton simplificado: factoriza J(x0) una sola vez (convergencia lineal)
function newton_simplificado(F, J, x0; tol=1e-10, kmax=1000)
	x = float.(x0)
	J0 = lu(J(x))
	X = [x]
	for k in 1:kmax
		h = J0 \ F(x)
		x = x - h
		push!(X, x)
		if norm(h) < tol
			return x, k, X
		end
	end
	@warn "newton_simplificado: no convergió en $kmax iteraciones"
	return x, kmax, X
end

# ╔═╡ 24f78e81-94a7-59ef-91b8-b1801fec493b
md"""
### Punto fijo, radio espectral y orden de convergencia

Ostrowski (Teorema 6.8): si ``\rho(G'(x_*))<1``, la iteración ``x_{k+1}=G(x_k)`` converge cerca de ``x_*``, con factor ``\approx\rho(G'(x_*))`` por paso. `radio_espectral(jacobiano_numerico(G, xstar))` lo calcula sin derivar a mano.
"""

# ╔═╡ 04faa07d-9ab0-5915-a170-cb8862573240
function punto_fijo(G, x0; tol=1e-10, kmax=10_000)
	x = float.(x0)
	X = [x]
	for k in 1:kmax
		xn = G(x)
		push!(X, xn)
		if norm(xn - x) < tol
			return xn, k, X
		end
		x = xn
	end
	@warn "punto_fijo: no convergió en $kmax iteraciones"
	return x, kmax, X
end

# ╔═╡ 1bee8716-671f-50ab-9800-52148acece97
radio_espectral(M) = maximum(abs.(eigvals(M)))

# ╔═╡ 18647ad5-752a-5847-b709-9e724f5868f4
# Orden experimental a partir de los errores e_k = ‖x_k - x*‖:  p ≈ log(e_{k+1}/e_k) / log(e_k/e_{k-1})
orden_experimental(e) = [log(e[k+1] / e[k]) / log(e[k] / e[k-1]) for k in 2:length(e)-1]

# ╔═╡ c8bbba40-29af-569b-873f-f23651666088
md"""
### Newton-Jacobi (Parcial 2, Problemas 1 y 2)

Para ``f(x,y)=0``, ``g(x,y)=0``, con ``q=\dfrac{f_y\,g_x}{f_x\,g_y}`` en la raíz:

| `variante` | actualiza | converge si | factor por paso |
|---|---|---|---|
| `:original` | ``x`` con ``f``, ``y`` con ``g`` | ``\vert q\vert<1`` | ``\sqrt{\vert q\vert}`` |
| `:intercambiada` | ``x`` con ``g``, ``y`` con ``f`` | ``\vert q\vert>1`` | ``1/\sqrt{\vert q\vert}`` |
| `:gauss_seidel` | como la original, pero ``y`` usa el ``x`` nuevo | ``\vert q\vert<1`` | ``\vert q\vert`` |

**Criterio de parada:** error **estimado** ``<\text{tol}``. Para Jacobi, como ``G'(x_*)^2=qI``, vale ``\|x_k-x_*\|\approx\frac{|q|}{|1-q|}\|x_k-x_{k-2}\|`` (estimador a dos pasos; para la intercambiada, ``q\to1/q``). Para Gauss-Seidel, ``\|x_k-x_*\|\approx\frac{|q|}{1-|q|}\|x_k-x_{k-1}\|``. Verificado: coincide con el error real.
"""

# ╔═╡ ed9f931a-c384-573e-8bbf-18645d6f5d9e
cociente_q(fx, fy, gx, gy, x, y) = fy(x, y) * gx(x, y) / (fx(x, y) * gy(x, y))

# ╔═╡ 1b239af2-16e0-53fc-a4b5-625164640c17
function newton_jacobi(f, g, fx, fy, gx, gy, x0, y0; variante=:original, tol=1e-6, kmax=100_000)
	x = float(x0)
	y = float(y0)
	xs = [x]
	ys = [y]
	for k in 1:kmax
		if variante == :intercambiada
			xn = x - g(x, y) / gx(x, y)
			yn = y - f(x, y) / fy(x, y)
		elseif variante == :gauss_seidel
			xn = x - f(x, y) / fx(x, y)
			yn = y - g(xn, y) / gy(xn, y)     # usa el x ya actualizado
		else
			xn = x - f(x, y) / fx(x, y)
			yn = y - g(x, y) / gy(x, y)
		end
		x = xn
		y = yn
		push!(xs, x)
		push!(ys, y)
		if !isfinite(x) || !isfinite(y)
			@warn "newton_jacobi: diverge (NaN o Inf) en la iteración $k"
			return x, y, k, NaN
		end

		q = cociente_q(fx, fy, gx, gy, x, y)
		if variante == :gauss_seidel
			paso = max(abs(x - xs[end-1]), abs(y - ys[end-1]))
			error_estimado = abs(q) / (1 - abs(q)) * paso
		elseif k >= 2
			factor = variante == :intercambiada ? 1 / q : q
			paso2 = max(abs(x - xs[end-2]), abs(y - ys[end-2]))
			error_estimado = abs(factor) / abs(1 - factor) * paso2
		else
			error_estimado = Inf
		end
		if error_estimado < tol
			return x, y, k, error_estimado
		end
	end
	@warn "newton_jacobi: no convergió en $kmax iteraciones"
	return x, y, kmax, NaN
end

# ╔═╡ a43ff489-e325-5d71-b1b5-f50b9ffec6ea
md"""
### Buscar todas las raíces y graficar las curvas de nivel cero

`buscar_raices` corre Newton desde cada punto de una grilla y se queda con los límites distintos, dentro del dominio y con residuo chico. `definida(x, y)` permite excluir zonas donde ``F`` no está definida (por ejemplo ``y=0`` si hay un ``\log y``).

`grafico_curvas_cero` dibuja ``f=0`` (rojo) y ``g=0`` (azul). Donde ``f`` o ``g`` no están definidas o no son finitas, se saltean.
"""

# ╔═╡ a32f290c-6b65-5884-83bc-406dad34d668
function buscar_raices(F, J, xs, ys; definida=(x, y) -> true, kmax=60, separacion=1e-7)
	raices = Vector{Vector{Float64}}()
	for a in xs
		for b in ys
			if !definida(a, b)
				continue
			end
			v = [a, b]
			convergio = false
			for k in 1:kmax
				Jv = J(v)
				if any(!isfinite, Jv) || abs(det(Jv)) < 1e-14
					break
				end
				h = Jv \ F(v)
				v = v - h
				if !all(isfinite, v) || !definida(v...)
					break
				end
				if norm(h) < 1e-13
					convergio = true
					break
				end
			end
			dentro = first(xs) <= v[1] <= last(xs) && first(ys) <= v[2] <= last(ys)
			nueva = all(norm(v - r) > separacion for r in raices)
			if convergio && dentro && norm(F(v)) < 1e-10 && nueva
				push!(raices, v)
			end
		end
	end
	return raices
end

# ╔═╡ 580f3ff4-c2b4-5ef7-a63b-389d7d6bd80d
# valor de f, o NaN donde no está definida o no es finita (contour lo saltea)
function valor_o_nan(f, x, y)
	v = try
		f(x, y)
	catch
		NaN
	end
	if isfinite(v)
		return v
	else
		return NaN
	end
end

# ╔═╡ fa09c981-a349-5b2d-81be-1303f544e1ae
function grafico_curvas_cero(f, g, xs, ys; raices=Vector{Vector{Float64}}(), titulo="f = 0 (rojo), g = 0 (azul)")
	zf = [valor_o_nan(f, a, b) for a in xs, b in ys]
	zg = [valor_o_nan(g, a, b) for a in xs, b in ys]
	fig = Figure(size=(560, 520))
	ax = Axis(fig[1, 1], aspect=DataAspect(), xlabel="x", ylabel="y", title=titulo)
	contour!(ax, xs, ys, zf, levels=[0], color=:firebrick, linewidth=2)
	contour!(ax, xs, ys, zg, levels=[0], color=:steelblue, linewidth=2)
	if !isempty(raices)
		scatter!(ax, [Point2f(r...) for r in raices], color=:black, markersize=10)
	end
	limits!(ax, first(xs), last(xs), first(ys), last(ys))
	return fig
end

# ╔═╡ 755a2e84-ad8b-5b59-8c67-fda6eeedaced
md"""
### Minimizar sin derivadas (equivalente de `fminsearch`)

`h` recibe **un** vector. El símplex inicial y las tolerancias por defecto de Optim no son los de `fminsearch`: puede terminar en otro mínimo si ``x_0`` está lejos (Problema 6.11).
"""

# ╔═╡ 9a4e041a-7a54-504b-bdd4-510a5445aa15
function fminsearch(h, x0; g_tol=1e-14)
	r = optimize(h, float.(x0), NelderMead(), Optim.Options(g_tol=g_tol))
	return Optim.minimizer(r), Optim.minimum(r), Optim.f_calls(r)
end

# ╔═╡ d066ae21-e59e-57ac-8f28-89d88acaf294
md"""
### Prueba de las herramientas del Capítulo 6

Sistema del Problema 6.10: ``x^2+y^2=4``, ``x^2-y^2=1``, con solución ``(\sqrt{5/2},\sqrt{3/2})``. Newton converge en pocas iteraciones con orden ``\approx2``; el jacobiano a mano coincide con el numérico.
"""

# ╔═╡ 249d9a4f-28c8-56eb-86a2-f5213702a989
let
	F(v) = [v[1]^2 + v[2]^2 - 4, v[1]^2 - v[2]^2 - 1]
	J(v) = [2v[1] 2v[2]; 2v[1] -2v[2]]
	xstar = [sqrt(2.5), sqrt(1.5)]
	x, k, X = newton(F, J, [1.6, 1.2]; tol=1e-14)
	e = [norm(xk - xstar) for xk in X]
	(solucion = x, iteraciones = k, chequeo_jacobiano = chequear_jacobiano(F, J, [1.6, 1.2]),
	 orden = orden_experimental(e[1:4]))
end

# ╔═╡ 76f7ab6d-3907-58eb-b757-dde4a2b8b5c1
md"""
# Herramientas del Capítulo 7 — autovalores

`AN(n)` es ``\text{tridiag}(-1,2,-1)``, la matriz de los problemas, con autovalores ``4\sin^2\frac{j\pi}{2(n+1)}``.
"""

# ╔═╡ 46d90099-ef22-57d8-92c5-86293d751e6d
AN(n) = Matrix(SymTridiagonal(fill(2.0, n), fill(-1.0, n-1)))

# ╔═╡ f4280be1-6c59-55f4-876e-48d69937ee88
md"""
### Potencias, potencias inversas, cociente de Rayleigh

- `potencias`: el autovalor de **mayor módulo**, tasa ``|\lambda_2/\lambda_1|``.
- `potencias_inversas`: el autovalor **más cercano a** ``\mu``, factorizando ``A-\mu I`` una sola vez, tasa ``|\lambda-\mu|/|\lambda'-\mu|``.
- `rayleigh_iter`: shift actualizado con el cociente de Rayleigh, convergencia cúbica en simétricas, pero **no se elige** a qué autovalor converge.

Todas paran cuando el residuo relativo ``\|Au-\mu u\|\leq\text{tol}\,|\mu|``.
"""

# ╔═╡ da74eb31-6ea8-5e04-bb57-8c5c8346707e
function potencias(A, u0; tol=1e-10, kmax=100_000)
	u = u0 / norm(u0)
	μ = dot(u, A*u)
	for k in 1:kmax
		v = A*u
		u = v / norm(v)
		μ = dot(u, A*u)              # cociente de Rayleigh
		if norm(A*u - μ*u) <= tol*abs(μ)
			return μ, u, k
		end
	end
	@warn "potencias: no convergió en $kmax iteraciones"
	return μ, u, kmax
end

# ╔═╡ 08b0998f-8346-54e7-8cae-d70ef1a41efc
function potencias_inversas(A, u0, μ; tol=1e-10, kmax=100_000)
	Fμ = lu(A - μ*I)                  # una sola factorización
	u = u0 / norm(u0)
	λ = dot(u, A*u)
	for k in 1:kmax
		v = Fμ \ u                    # v = (A - μI)⁻¹ u
		u = v / norm(v)
		λ = dot(u, A*u)
		if norm(A*u - λ*u) <= tol*abs(λ)
			return λ, u, k
		end
	end
	@warn "potencias_inversas: no convergió en $kmax iteraciones"
	return λ, u, kmax
end

# ╔═╡ b8197b5c-8fcf-5544-a4b2-a32228bd842a
function rayleigh_iter(A, u0; μ0=0.0, tol=1e-10, kmax=100)
	u = u0 / norm(u0)
	μ = μ0
	for k in 1:kmax
		Fk = lu(A - μ*I; check=false)  # se refactoriza en cada paso
		if !issuccess(Fk)              # A - μI singular: μ ya ES un autovalor
			return μ, u, k
		end
		v = Fk \ u
		u = v / norm(v)
		μ = dot(u, A*u)
		if norm(A*u - μ*u) <= tol*abs(μ)
			return μ, u, k
		end
	end
	@warn "rayleigh_iter: no convergió en $kmax iteraciones"
	return μ, u, kmax
end

# ╔═╡ 2f5c04b2-4d7e-5bd6-a821-f8d116a78445
md"""
### Algoritmo QR

`qr_basico(A)`: ``A_{k+1}=R_kQ_k`` sin shift. Devuelve la diagonal final, las iteraciones y la **historia de la diagonal** (para graficar). Criterios de parada:

- `:garantizado` (por defecto): ``2\max_i|a_{i+1,i}|<\text{tol}``. Para ``A`` **simétrica tridiagonal** garantiza error ``<\text{tol}`` en todos los autovalores (mapa: *Cota de error de la diagonal por la parte fuera de la diagonal*). Hace ``\approx2`` veces las iteraciones necesarias.
- `:subdiagonal`: ``\max_{i>j}|a_{ij}|<\text{tol}`` (para matrices no simétricas: converge a triangular).
- `:diagonal`: la diagonal cambia menos que tol entre dos pasos (el del Problema 7.7). **Para antes de tiempo.**
"""

# ╔═╡ 5d2ad7c0-37e2-5394-8b28-20a12fc081df
function qr_basico(A; tol=1e-6, criterio=:garantizado, kmax=200_000)
	Ak = float.(copy(A))
	n = size(Ak, 1)
	hist = [diag(Ak)]
	for k in 1:kmax
		Fk = qr(Ak)
		Ak = Fk.R * Matrix(Fk.Q)                 # A_{k+1} = R_k Q_k
		push!(hist, diag(Ak))
		if criterio == :garantizado
			listo = 2 * maximum(abs.(diag(Ak, -1))) < tol
		elseif criterio == :subdiagonal
			listo = maximum(abs(Ak[i, j]) for j in 1:n for i in j+1:n) < tol
		else
			listo = maximum(abs.(hist[end] - hist[end-1])) < tol
		end
		if listo
			return diag(Ak), k, hist
		end
	end
	@warn "qr_basico: no convergió en $kmax iteraciones"
	return diag(Ak), kmax, hist
end

# ╔═╡ 4852e839-7f89-54a6-88b1-e5c4f0469d8d
# Primera iteración de la historia con error real < tol (comparando con los exactos ordenados)
function iteracion_con_error_real(hist, exactos, tol)
	errores = [maximum(abs.(dk - exactos)) for dk in hist]
	k = findfirst(<(tol), errores)
	if k === nothing
		return nothing
	end
	return k - 1
end

# ╔═╡ 7b861c87-0a9d-50e6-88c8-253006ecada6
md"""
### QR en tridiagonal simétrica con Givens: ``O(n)`` por paso (Parcial 2, Problema 3)

`paso_qr_tridiag(a, b)`: un paso QR con ``n-1`` rotaciones de Givens, para la tridiagonal simétrica de diagonal `a` y subdiagonal `b`. Fórmulas (deducidas en el mapa):

```math
\rho_i=\sqrt{d_i^2+b_i^2},\quad c_i=\frac{d_i}{\rho_i},\quad s_i=\frac{b_i}{\rho_i},\qquad a'_i=c_{i-1}c_i\,r_{ii}+s_i\,r_{i,i+1},\quad b'_i=s_i\,r_{i+1,i+1}.
```

Unos ``18n`` flops por paso. `qr_tridiag(a, b)` lo itera con el criterio garantizado.
"""

# ╔═╡ da4d42dc-c9de-57bc-945b-852a81dac08b
function paso_qr_tridiag(a, b)
	n = length(a)
	d = copy(a)                       # diagonal de R (se va construyendo)
	e = copy(b)                       # 1ra superdiagonal de R (al principio, la de A)
	c = zeros(n-1)                    # cosenos
	s = zeros(n-1)                    # senos

	# 1) QR: la rotación G_i (filas i, i+1) anula el elemento (i+1, i)
	for i in 1:n-1
		ρ = hypot(d[i], b[i])
		c[i] = d[i] / ρ
		s[i] = b[i] / ρ
		d[i] = ρ                      # r_ii
		t = e[i]
		e[i] = c[i]*t + s[i]*d[i+1]   # r_{i,i+1}
		d[i+1] = -s[i]*t + c[i]*d[i+1]
		if i < n-1
			e[i+1] = c[i]*e[i+1]
		end
	end

	# 2) RQ: solo la diagonal y la subdiagonal del resultado
	an = zeros(n)
	bn = zeros(n-1)
	c_ant = 1.0                       # c_0 = 1
	for i in 1:n-1
		an[i] = c_ant*c[i]*d[i] + s[i]*e[i]
		bn[i] = s[i]*d[i+1]
		c_ant = c[i]
	end
	an[n] = c_ant*d[n]                # a'_n = c_{n-1} r_nn
	return an, bn
end

# ╔═╡ 879d37c3-0f04-561b-a9d0-4e7812a77662
function qr_tridiag(a, b; tol=1e-6, kmax=200_000)
	a = float.(copy(a))
	b = float.(copy(b))
	hist = [copy(a)]
	for k in 1:kmax
		a, b = paso_qr_tridiag(a, b)
		push!(hist, copy(a))
		if 2 * maximum(abs.(b)) < tol
			return a, k, hist
		end
	end
	@warn "qr_tridiag: no convergió en $kmax iteraciones"
	return a, kmax, hist
end

# ╔═╡ 05a0d99c-56a8-5583-be5f-4c2076ed5b07
md"""
### QR con shift y deflación

Shift de **Rayleigh** (``\mu=a_{mm}``) o de **Wilkinson** (autovalor del bloque 2×2 final más cercano a ``a_{mm}``). Cuando ``|a_{m,m-1}|<\text{tol}`` se acepta ``a_{mm}`` y se sigue con el bloque de ``(m-1)\times(m-1)``. Devuelve los autovalores (sin ordenar) y las iteraciones de cada uno.

Ojo: con ``A_N`` el shift de Rayleigh se estanca (diagonal constante, espectro simétrico): usar Wilkinson.
"""

# ╔═╡ 34622927-2ded-5f51-aa2f-523bbdcaf05f
function wilkinson(B)
	a = B[1, 1]
	b = B[1, 2]
	c = B[2, 1]
	d = B[2, 2]
	t = (a + d) / 2
	disc = sqrt(complex(t^2 - (a*d - b*c)))     # puede ser complejo
	e1 = t + disc
	e2 = t - disc
	if abs(e1 - d) <= abs(e2 - d)
		return real(e1)
	else
		return real(e2)
	end
end

# ╔═╡ c3e8f2e0-d501-50a3-996f-d440155bc571
function qr_shift_deflacion(A; tol=1e-12, kmax=1000, shift=:wilkinson)
	Ak = float.(copy(A))
	n = size(A, 1)
	λ = zeros(n)
	its = Int[]                   # iteraciones usadas para cada autovalor
	m = n                         # tamaño del bloque activo
	while m > 1
		B = Ak[1:m, 1:m]
		it = 0
		while abs(B[m, m-1]) >= tol && it < kmax
			it += 1
			if shift == :rayleigh
				μ = B[m, m]
			else
				μ = wilkinson(B[m-1:m, m-1:m])
			end
			Fk = qr(B - μ*I)
			B = Fk.R * Matrix(Fk.Q) + μ*I
		end
		λ[m] = B[m, m]            # a_{m,m-1} ≈ 0: aceptar el autovalor
		push!(its, it)
		Ak[1:m, 1:m] = B
		m -= 1                    # deflación
	end
	λ[1] = Ak[1, 1]
	return λ, its
end

# ╔═╡ c03bd906-9b1c-53e2-b4bb-b5be3045a77f
md"""
### Gráfico de la evolución de la diagonal

Izquierda: cada entrada ``(A_k)_{ii}`` en función de ``k`` (autovalores exactos en gris). Derecha: el error de cada entrada en escala log, la tolerancia punteada y, en rojo, la primera iteración con todas por debajo.
"""

# ╔═╡ 49a6413a-68e4-59c5-a233-865effcd9e4b
function grafico_diagonal(hist, exactos; tol=1e-6, titulo="diagonal de A_k")
	n = length(exactos)
	pasos = 0:length(hist)-1
	k_preciso = iteracion_con_error_real(hist, exactos, tol)
	fig = Figure(size=(820, 380))

	ax1 = Axis(fig[1, 1], xlabel="k", ylabel="(A_k)ᵢᵢ", title=titulo)
	for i in 1:n
		lines!(ax1, pasos, [dk[i] for dk in hist])
	end
	hlines!(ax1, exactos, color=(:gray, 0.4), linestyle=:dash)

	ax2 = Axis(fig[1, 2], xlabel="k", ylabel="|(A_k)ᵢᵢ − λᵢ|", yscale=log10,
	           title="error de cada entrada diagonal")
	for i in 1:n
		lines!(ax2, pasos, [max(abs(dk[i] - exactos[i]), 1e-16) for dk in hist])
	end
	hlines!(ax2, [tol], color=:black, linestyle=:dot)
	if k_preciso !== nothing
		vlines!(ax2, [k_preciso], color=:red, linestyle=:dash)
	end
	return fig
end

# ╔═╡ bdc4a885-a76f-5475-b83a-0c0ebe63b925
md"""
### Prueba de las herramientas del Capítulo 7

Con ``A_5``: autovalores exactos ``4\sin^2\frac{j\pi}{12}``. Las cinco formas tienen que dar lo mismo que `eigvals`.
"""

# ╔═╡ 953536e3-8a13-597e-839d-1d5ea1aec1a2
let
	A = AN(5)
	exactos = sort([4 * sin(j*π/12)^2 for j in 1:5], rev=true)
	μmax, _, _ = potencias(A, ones(5) + [0.1, 0, 0, 0, 0])
	μmin, _, _ = potencias_inversas(A, ones(5), 0.0)
	dq, kq, _ = qr_basico(A)
	dt, kt, _ = qr_tridiag(diag(A), diag(A, -1))
	λw, itw = qr_shift_deflacion(A)
	(error_potencias = abs(μmax - exactos[1]),
	 error_inversas = abs(μmin - exactos[end]),
	 error_qr_basico = maximum(abs.(dq - exactos)), iteraciones_qr = kq,
	 error_qr_tridiag = maximum(abs.(dt - exactos)), iteraciones_tridiag = kt,
	 error_wilkinson = maximum(abs.(sort(λw, rev=true) - exactos)), iteraciones_wilkinson = sum(itw))
end

# ╔═╡ 9b18251e-e738-53f5-9bf8-e4462d2f8eb8
md"""
# Plantilla — Problema 2: raíces de un sistema con Newton-Jacobi

**Datos del problema:** el sistema pasado a la forma ``f=0``, ``g=0``, sus derivadas, el dominio, la tolerancia y (después de mirar el gráfico) los valores iniciales. Para una variante, **cambiar solo esta celda**.
"""

# ╔═╡ 9833d4ff-55ee-562e-9f25-0b3dff0fe6aa
begin
	# ---------- datos del problema ----------
	f(x, y) = x^3 + log(y^2) + x*y - 0.5
	g(x, y) = x*y^2 - x^4*exp(y) + 1.5

	fx(x, y) = 3x^2 + y
	fy(x, y) = 2/y + x
	gx(x, y) = y^2 - 4x^3*exp(y)
	gy(x, y) = 2x*y - x^4*exp(y)

	definida(x, y) = y != 0                 # dónde están definidas f y g
	dominio_x = range(-4, 4, length=401)
	dominio_y = range(-4, 4, length=401)
	tol_P2 = 1e-6
	# -----------------------------------------
end

# ╔═╡ 3886bea5-bd34-510b-a4ff-af5b22bcf089
begin
	# el sistema en forma vectorial, para Newton completo y para chequear derivadas
	F2(v) = [f(v...), g(v...)]
	J2(v) = [fx(v...) fy(v...)
	         gx(v...) gy(v...)]
end

# ╔═╡ e4453eab-2523-5eac-b939-92f514badea8
md"""
**1. Chequeo de las derivadas** (tiene que dar ``\sim10^{-9}`` o menos). Y las derivadas simbólicas, para comparar con las escritas a mano.
"""

# ╔═╡ 40698c25-ecb0-5e90-97b4-18804ab9b6fb
chequear_jacobiano(F2, J2, [0.7, 1.3])

# ╔═╡ ef495738-eacd-57d4-b807-304bb2e1eace
let
	df = derivadas_simbolicas(f)
	dg = derivadas_simbolicas(g)
	(f_x = df.expr_x, f_y = df.expr_y, g_x = dg.expr_x, g_y = dg.expr_y)
end

# ╔═╡ ce926406-48dd-585c-affb-20cbad9b8c0c
md"""
**2. Cuántas soluciones hay:** búsqueda con Newton completo desde una grilla de 81×81 y gráfico de las curvas de nivel cero. Mirar el gráfico para leer los valores iniciales, y revisar a mano las zonas donde ``f`` o ``g`` no están definidas.
"""

# ╔═╡ 9cef43c7-1904-5145-a5a6-249456281826
raices_P2 = buscar_raices(F2, J2, range(-4, 4, length=81), range(-4, 4, length=81); definida=definida)

# ╔═╡ 62b8d0e5-4567-5304-89bf-50513b25797b
grafico_curvas_cero(f, g, dominio_x, dominio_y; raices=raices_P2)

# ╔═╡ 448a99ad-e01b-5797-a953-e43802e5d8ce
md"""
**3. Valores iniciales leídos del gráfico** (con un decimal alcanza), y la variante que corresponde a cada uno según ``|q(x_0)|``. Si ``|q(x_0)|\approx1``, acercarse más antes de decidir o probar las dos.
"""

# ╔═╡ 0c2ff18a-43ac-55d4-bae2-e9f53b034afc
iniciales_P2 = [(-0.9, -1.1), (-0.4, 1.9), (1.0, 0.6), (1.3, -0.5)]

# ╔═╡ 86f79248-e36d-50ff-a043-b18bcda53998
md"""
**4. Newton-Jacobi en cada raíz.** La tabla compara el error estimado con el real (contra Newton completo desde el mismo punto).
"""

# ╔═╡ 7fa93611-c849-5db6-984a-542516c94c17
resultados_P2 = map(iniciales_P2) do (x0, y0)
	q0 = cociente_q(fx, fy, gx, gy, x0, y0)
	variante = abs(q0) > 1 ? :intercambiada : :original
	x, y, k, est = newton_jacobi(f, g, fx, fy, gx, gy, x0, y0; variante=variante, tol=tol_P2)
	ref, _, _ = newton(F2, J2, [x0, y0]; tol=1e-15)
	qref = cociente_q(fx, fy, gx, gy, ref...)
	(x0 = (x0, y0), q_en_x0 = round(q0, digits=4), q_en_raiz = round(qref, digits=4),
	 variante = variante, raiz = (x, y), iteraciones = k,
	 error_estimado = est, error_real = maximum(abs.([x, y] - ref)))
end

# ╔═╡ 9a45bb1b-60c7-54a2-8e3e-cc19527f064a
md"""
### Chequeo numérico del Problema 1

En cada raíz, para la variante **original** ``G(x,y)=\big(x-\frac{f}{f_x},\ y-\frac{g}{g_y}\big)``: ``\rho(G'(x_*))`` calculado con el jacobiano numérico (sin derivar a mano) tiene que coincidir con ``\sqrt{|q|}``, y ``G'(x_*)^2`` tiene que ser ``qI``. Donde ``\rho>1`` (``|q|>1``) la original no converge: por eso ahí se usa la intercambiada, con ``\rho=1/\sqrt{|q|}``.
"""

# ╔═╡ af69db0e-4ec7-5f8f-af15-4be6839ba2ae
map(resultados_P2) do r
	G_orig(v) = [v[1] - f(v...) / fx(v...), v[2] - g(v...) / gy(v...)]
	xstar, _, _ = newton(F2, J2, collect(r.raiz); tol=1e-15)
	Gp = jacobiano_numerico(G_orig, xstar)
	q = cociente_q(fx, fy, gx, gy, xstar...)
	(raiz = round.(xstar, digits=6), q = round(q, digits=4),
	 rho_numerico = round(radio_espectral(Gp), digits=4), raiz_de_abs_q = round(sqrt(abs(q)), digits=4),
	 Gp_cuadrado = round.(Gp^2, digits=4))
end

# ╔═╡ a79f3ace-8e37-54f8-951f-2421d7592f5c
md"""
# Plantilla — Problema 1: recordatorio

Newton-Jacobi es ``x_{i+1}=G(x_i)`` con ``G(x,y)=\big(x-\frac{f}{f_x},\ y-\frac{g}{g_y}\big)``. En la raíz (los términos con ``f`` o ``g`` como factor se anulan):

```math
G'(x_*)=\begin{pmatrix}0&-f_y/f_x\\-g_x/g_y&0\end{pmatrix},\qquad \lambda^2=q=\frac{f_yg_x}{f_xg_y},\qquad \rho=\sqrt{|q|},\qquad G'(x_*)^2=qI.
```

``|q|<1`` ⟹ Ostrowski (Teorema 6.8) ⟹ converge localmente. ``|q|>1`` ⟹ intercambiar qué ecuación actualiza qué variable, ``\rho=1/\sqrt{|q|}``. Gauss-Seidel: ``\rho=|q|``, no arregla ``|q|>1``. Demostración completa y variantes: `mapa/Parciales/Parcial 2 2025 - Problema 1.md`. El chequeo numérico está al final de la plantilla del Problema 2.
"""

# ╔═╡ 1d8daccb-c339-588f-af3e-9f204047ea7e
md"""
# Plantilla — Problema 3: QR en tridiagonal simétrica con Givens

(a) ``RQ=Q^TAQ`` es simétrica, y QR conserva la forma Hessenberg; simétrica + Hessenberg = tridiagonal. (b) ``n-1`` rotaciones de Givens por paso (`paso_qr_tridiag`). (c) ``\approx18n`` flops por paso: ``O(n)``. Demostraciones y la cuenta completa: `mapa/Parciales/Parcial 2 2025 - Problema 3.md`.

**Verificación:** un paso de `paso_qr_tridiag` contra la QR densa (la subdiagonal coincide salvo signos), y que una tridiagonal simétrica sigue siendo tridiagonal simétrica tras muchos pasos densos.
"""

# ╔═╡ a21c0bbf-27ee-5198-b5c7-cda25325c9dd
let
	a = [4.0, 3.0, 5.0, 2.0, 6.0]
	b = [1.0, -2.0, 0.5, 1.5]
	A = Matrix(SymTridiagonal(a, b))
	Fd = qr(A)
	A1 = Fd.R * Matrix(Fd.Q)
	an, bn = paso_qr_tridiag(a, b)

	Ak = copy(A)
	for k in 1:200
		Fk = qr(Ak)
		Ak = Fk.R * Matrix(Fk.Q)
	end
	fuera_de_banda = maximum(abs(Ak[i, j]) for i in 1:5 for j in 1:5 if abs(i - j) > 1)

	(diferencia_diagonal = maximum(abs.(an - diag(A1))),
	 diferencia_subdiagonal_salvo_signo = maximum(abs.(abs.(bn) - abs.(diag(A1, -1)))),
	 fuera_de_banda_tras_200_pasos = fuera_de_banda,
	 asimetria_tras_200_pasos = norm(Ak - Ak'))
end

# ╔═╡ 1d8228a4-a559-5b9a-a77a-9aa7bf7896da
md"""
**Costo lineal, medido:** tiempo de un paso para ``n=10^3,10^4,10^5`` (cada vez ×10: el tiempo también tiene que crecer ≈×10).
"""

# ╔═╡ b182f415-e27c-5792-8b70-5e13bc49ad18
map((10^3, 10^4, 10^5)) do n
	a = 2.0 .+ rand(n)
	b = -ones(n-1)
	paso_qr_tridiag(a, b)                       # la primera corrida compila
	t = minimum(@elapsed(paso_qr_tridiag(a, b)) for rep in 1:20)
	(n = n, segundos = t)
end

# ╔═╡ fb8d3c38-5bfd-5d45-9a4e-bef3fdb16b4c
md"""
# Plantilla — Problema 4: autovalores con QR

**Datos del problema:** las entradas de ``D`` como función de ``x=ih``, los ``n`` y la tolerancia. Para una variante, **cambiar solo esta celda**.
"""

# ╔═╡ 31fe57ac-727f-5e60-9c1d-7aebf49ba23c
begin
	# ---------- datos del problema ----------
	Dii(x) = 5 * x^2 * (1 - x)^3          # D_ii = Dii(i h)
	ns_P4 = (5, 10, 20)
	tol_P4 = 1e-6
	# -----------------------------------------
end

# ╔═╡ 6f9d5036-6258-53e6-a501-e216ea2d5070
function matrizA(n)
	h = 1 / (n + 1)
	D = Diagonal([Dii(i*h) for i in 1:n])
	return Matrix(D + SymTridiagonal(fill(2.0, n), fill(-1.0, n-1)) / h^2)
end

# ╔═╡ cc79e16c-8b27-53e5-b3e3-d951e547b6b3
md"""
**Predicción antes de calcular:** ``k\approx\ln(\text{tol})/\ln r`` con ``r=\max_i(\lambda_{i+1}/\lambda_i)^2`` (las reales salen ``\approx1.34`` veces eso).
"""

# ╔═╡ 54856ace-75f9-5222-bd51-b605952f2725
map(ns_P4) do n
	λ = sort(eigvals(Symmetric(matrizA(n))), rev=true)
	r = maximum(λ[i+1] / λ[i] for i in 1:n-1)^2
	(n = n, r = round(r, digits=5), prediccion = round(log(tol_P4) / log(r), digits=1))
end

# ╔═╡ 16942873-ad52-5a07-a587-46bd74f907b9
md"""
**(a) Iteraciones y autovalores** con los tres criterios. Lo que se informa: el criterio **garantizado** (justificable sin conocer los autovalores) y la iteración en que el error **real** ya era ``<\text{tol}``.
"""

# ╔═╡ 126605e8-8750-5d53-a1dd-a4413a82f79c
resultados_P4 = map(ns_P4) do n
	A = matrizA(n)
	exactos = sort(eigvals(Symmetric(A)), rev=true)
	λ, k_garantizado, hist = qr_basico(A; tol=tol_P4)
	_, k_diagonal, hist_d = qr_basico(A; tol=tol_P4, criterio=:diagonal)
	error_al_parar_diagonal = maximum(abs.(hist_d[end] - exactos))
	λw, itw = qr_shift_deflacion(A; tol=tol_P4 / 10)
	(n = n,
	 k_garantizado = k_garantizado,
	 k_error_real = iteracion_con_error_real(hist, exactos, tol_P4),
	 k_criterio_diagonal = k_diagonal,
	 error_real_con_criterio_diagonal = error_al_parar_diagonal,
	 k_con_shift_wilkinson = sum(itw),
	 autovalores = round.(λ, digits=6),
	 hist = hist, exactos = exactos)
end

# ╔═╡ d47dfa62-d15e-5cd2-9c61-be16be39c673
md"""
**(b) Evolución de la diagonal**, un gráfico por cada ``n``.
"""

# ╔═╡ 6733dd8c-a32a-5a50-a570-03e2e19db429
grafico_diagonal(resultados_P4[1].hist, resultados_P4[1].exactos; tol=tol_P4, titulo="n = $(resultados_P4[1].n)")

# ╔═╡ 004de296-98ab-53a0-96d6-37953cac6111
grafico_diagonal(resultados_P4[2].hist, resultados_P4[2].exactos; tol=tol_P4, titulo="n = $(resultados_P4[2].n)")

# ╔═╡ 58dbaf37-d749-5bfc-92ba-6ce63259de76
grafico_diagonal(resultados_P4[3].hist, resultados_P4[3].exactos; tol=tol_P4, titulo="n = $(resultados_P4[3].n)")

# ╔═╡ 1c58d59f-9798-585c-9ad7-637af2ea85ec
md"""
Lo que se ve: las entradas de abajo (autovalores chicos) convergen primero (esquina ``(n,n)`` = potencias inversas, tasa ``(\lambda_n/\lambda_{n-1})^2``); las de arriba son las últimas (esquina ``(1,1)`` = potencias, tasa ``(\lambda_2/\lambda_1)^2\to1``), y esas determinan el total de iteraciones. Explicación completa: `mapa/Parciales/Parcial 2 2025 - Problema 4.md`.
"""

# ╔═╡ Cell order:
# ╟─f1f4eaec-fb8b-5026-8d14-3c462b78e0bd
# ╟─82d24a9d-3fe1-5250-856e-1e92707242df
# ╠═c24acfb9-36fa-5c42-8f7e-636bb2953226
# ╟─d34f226d-a083-51bc-8545-87f55ddee1f2
# ╟─901f1ad5-0a74-5b07-a1c2-ef284a39b1d6
# ╠═e851003c-5664-5c90-a0cc-79b96fde0531
# ╠═4aa09ff2-3e14-5420-86f7-41028cfef56c
# ╠═ff92b489-67c2-5162-a835-3eb0ed888fdc
# ╠═17c91c99-120c-5dcd-8c01-5dd468a904c0
# ╟─4a30f297-94c9-5363-8d95-cc7c4cbeaf32
# ╠═f263ae92-96d3-52f6-9488-b2aeb065cbbf
# ╠═95b39dc5-9fc2-5a1c-989c-02dc9c97650b
# ╟─24f78e81-94a7-59ef-91b8-b1801fec493b
# ╠═04faa07d-9ab0-5915-a170-cb8862573240
# ╠═1bee8716-671f-50ab-9800-52148acece97
# ╠═18647ad5-752a-5847-b709-9e724f5868f4
# ╟─c8bbba40-29af-569b-873f-f23651666088
# ╠═ed9f931a-c384-573e-8bbf-18645d6f5d9e
# ╠═1b239af2-16e0-53fc-a4b5-625164640c17
# ╟─a43ff489-e325-5d71-b1b5-f50b9ffec6ea
# ╠═a32f290c-6b65-5884-83bc-406dad34d668
# ╠═580f3ff4-c2b4-5ef7-a63b-389d7d6bd80d
# ╠═fa09c981-a349-5b2d-81be-1303f544e1ae
# ╟─755a2e84-ad8b-5b59-8c67-fda6eeedaced
# ╠═9a4e041a-7a54-504b-bdd4-510a5445aa15
# ╟─d066ae21-e59e-57ac-8f28-89d88acaf294
# ╠═249d9a4f-28c8-56eb-86a2-f5213702a989
# ╟─76f7ab6d-3907-58eb-b757-dde4a2b8b5c1
# ╠═46d90099-ef22-57d8-92c5-86293d751e6d
# ╟─f4280be1-6c59-55f4-876e-48d69937ee88
# ╠═da74eb31-6ea8-5e04-bb57-8c5c8346707e
# ╠═08b0998f-8346-54e7-8cae-d70ef1a41efc
# ╠═b8197b5c-8fcf-5544-a4b2-a32228bd842a
# ╟─2f5c04b2-4d7e-5bd6-a821-f8d116a78445
# ╠═5d2ad7c0-37e2-5394-8b28-20a12fc081df
# ╠═4852e839-7f89-54a6-88b1-e5c4f0469d8d
# ╟─7b861c87-0a9d-50e6-88c8-253006ecada6
# ╠═da4d42dc-c9de-57bc-945b-852a81dac08b
# ╠═879d37c3-0f04-561b-a9d0-4e7812a77662
# ╟─05a0d99c-56a8-5583-be5f-4c2076ed5b07
# ╠═34622927-2ded-5f51-aa2f-523bbdcaf05f
# ╠═c3e8f2e0-d501-50a3-996f-d440155bc571
# ╟─c03bd906-9b1c-53e2-b4bb-b5be3045a77f
# ╠═49a6413a-68e4-59c5-a233-865effcd9e4b
# ╟─bdc4a885-a76f-5475-b83a-0c0ebe63b925
# ╠═953536e3-8a13-597e-839d-1d5ea1aec1a2
# ╟─9b18251e-e738-53f5-9bf8-e4462d2f8eb8
# ╠═9833d4ff-55ee-562e-9f25-0b3dff0fe6aa
# ╠═3886bea5-bd34-510b-a4ff-af5b22bcf089
# ╟─e4453eab-2523-5eac-b939-92f514badea8
# ╠═40698c25-ecb0-5e90-97b4-18804ab9b6fb
# ╠═ef495738-eacd-57d4-b807-304bb2e1eace
# ╟─ce926406-48dd-585c-affb-20cbad9b8c0c
# ╠═9cef43c7-1904-5145-a5a6-249456281826
# ╠═62b8d0e5-4567-5304-89bf-50513b25797b
# ╟─448a99ad-e01b-5797-a953-e43802e5d8ce
# ╠═0c2ff18a-43ac-55d4-bae2-e9f53b034afc
# ╟─86f79248-e36d-50ff-a043-b18bcda53998
# ╠═7fa93611-c849-5db6-984a-542516c94c17
# ╟─9a45bb1b-60c7-54a2-8e3e-cc19527f064a
# ╠═af69db0e-4ec7-5f8f-af15-4be6839ba2ae
# ╟─a79f3ace-8e37-54f8-951f-2421d7592f5c
# ╟─1d8daccb-c339-588f-af3e-9f204047ea7e
# ╠═a21c0bbf-27ee-5198-b5c7-cda25325c9dd
# ╟─1d8228a4-a559-5b9a-a77a-9aa7bf7896da
# ╠═b182f415-e27c-5792-8b70-5e13bc49ad18
# ╟─fb8d3c38-5bfd-5d45-9a4e-bef3fdb16b4c
# ╠═31fe57ac-727f-5e60-9c1d-7aebf49ba23c
# ╠═6f9d5036-6258-53e6-a501-e216ea2d5070
# ╟─cc79e16c-8b27-53e5-b3e3-d951e547b6b3
# ╠═54856ace-75f9-5222-bd51-b605952f2725
# ╟─16942873-ad52-5a07-a587-46bd74f907b9
# ╠═126605e8-8750-5d53-a1dd-a4413a82f79c
# ╟─d47dfa62-d15e-5cd2-9c61-be16be39c673
# ╠═6733dd8c-a32a-5a50-a570-03e2e19db429
# ╠═004de296-98ab-53a0-96d6-37953cac6111
# ╠═58dbaf37-d749-5bfc-92ba-6ce63259de76
# ╟─1c58d59f-9798-585c-9ad7-637af2ea85ec
