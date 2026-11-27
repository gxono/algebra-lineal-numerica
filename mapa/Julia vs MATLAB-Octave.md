---
tags: [referencia, julia]
---

# Julia vs. MATLAB/Octave: los comandos del apunte

> [!idea]
> El apunte está escrito para **MATLAB/Octave** ("Utilizaremos para la implementación y verificación experimental el matlab/octave", p. 2), y el mapa usa **Julia**. Casi todo se traduce directo, pero hay dos tipos de diferencias:
> - comandos que **no existen** en Julia (`eye`, `linspace`, `chol`, `full`, `rcond`, `spdiags`, `fminsearch`, ...) o que **necesitan un paquete**: dan error enseguida, así que son fáciles de detectar;
> - comandos que **existen pero hacen otra cosa** (`norm(A)`, `exp(A)`, `diag`, `qr`, `lu`, `A\b` con rango deficiente, ...): **no dan error**, dan otro resultado. Son las [[#Las trampas - código que corre pero hace otra cosa|trampas]] de abajo.
>
> Cada nota del mapa donde el apunte nombra un comando tiene un recuadro **"En Julia"** con lo justo para esa nota y un enlace a esta.

## Paquetes - qué viene con Julia y qué hay que instalar

| Paquete | Reemplaza (apunte) | ¿Viene con Julia? | En tu entorno global |
|---|---|---|---|
| `LinearAlgebra` | `lu`, `qr`, `chol`, `inv`, `det`, `norm`, `cond`, `svd`, `pinv`, `eye`, `diag`, `triu`, `tril` | sí (biblioteca estándar), pero hay que escribir `using LinearAlgebra` | ✅ |
| `SparseArrays` | `sparse`, `spdiags`, `full`, `nnz` | sí (estándar), `using SparseArrays` | ✅ |
| `Random` | `rand('seed',...)` (`Random.seed!`) | sí (estándar) | ✅ |
| `CairoMakie` | `plot`, `hold on`, `contour`, `semilogy`, ... | no | ✅ |
| `BenchmarkTools` | `tic`/`toc` (medición confiable) | no | ✅ |
| `IterativeSolvers` | `pcg`, `gmres` | no | ✅ |
| `Preconditioners` | `cholinc` / `ichol` | no | ✅ |
| `Polynomials` | `roots` | no | ✅ |
| `Optim` | `fminsearch` | no | ✅ (v2.3.2) |

`rand`, `randn`, `zeros`, `ones`, `sqrt`, `exp`, `abs`, `maximum`, `findmax`, `size`, `length` y `\` son de `Base`: no necesitan `using`. `Random` solo hace falta para fijar la semilla.

Para instalar un paquete que falte: en el REPL, modo paquetes (`]`), `add NombreDelPaquete`. En un cuaderno de **Pluto** no hace falta: Pluto instala solo los paquetes que aparecen en un `using`.

## Las trampas - código que corre pero hace otra cosa

Todas verificadas con el [[#Verificación|código del final]].

| # | MATLAB/Octave | Julia: lo que parece igual | Julia: lo correcto |
|---|---|---|---|
| 1 | `norm(A)`: norma 2 de la **matriz** | `norm(A)` es la norma de **Frobenius** | `opnorm(A)` (2), `opnorm(A, 1)`, `opnorm(A, Inf)`. `norm(v)` de un vector sí es igual |
| 2 | `exp(A)`, `log(A)`, `sqrt(A)`, `cos(A)`: entrada por entrada | con $A$ cuadrada son funciones **matriciales** ($e^A=\sum A^k/k!$); con $A$ rectangular dan error | `exp.(A)`, `log.(A)`, `sqrt.(A)`, `cos.(A)` (con punto) |
| 3 | `A + 2`, `2/F`: escalar con matriz, entrada por entrada | `A + 2` y `2 / F` dan error | `A .+ 2`, `2 ./ F` |
| 4 | todo número es `double` | `A = [1 2; 3 4]` es una matriz de **enteros**: `A[2,:] = A[2,:] / 2` da `InexactError` | escribir `A = [1.0 2; 3 4]` o `A = float(A)` antes de eliminar o factorizar a mano |
| 5 | `L(i,1:i-1)` es un vector **fila** | `L[i, 1:i-1]` es un vector **columna**: `L[i, 1:i-1] * x[1:i-1]` da error | `dot(L[i, 1:i-1], x[1:i-1])` o `L[i, 1:i-1]' * x[1:i-1]` |
| 6 | `diag(v)` arma una matriz diagonal; `diag(v, -1)`, la subdiagonal | `diag(v)` con `v` vector da error: `diag` solo **extrae** | `Diagonal(v)` o `diagm(v)`; `diagm(-1 => v)` |
| 7 | `[m, k] = max(v)` | `max(v)` con un vector da error (`max(a, b)` compara dos números) | `maximum(v)`; `m, k = findmax(v)`; `k = argmax(v)` |
| 8 | `[L, U] = lu(A)`: $L$ **permutada** ($P^TL$, no triangular) | `F = lu(A)`: `F.L` sí es triangular y vale $L U = A[p,:]$ | `F.L`, `F.U`, `F.p` (vector), `F.P` (matriz); `lu(A, NoPivot())` sin pivoteo |
| 9 | `[Q, R] = qr(A)` con $A\in\mathbb R^{m\times n}$: $Q$ de $m\times m$, $R$ de $m\times n$ | `Matrix(qr(A).Q)` es de $m\times n$ (reducida) y `qr(A).R` de $n\times n$ | completa: `qr(A).Q * Matrix(1.0I, m, m)`. La `Q` es un objeto compacto (reflectores de Householder) |
| 10 | `[U, S, V] = svd(A)`: completa, `S` matriz | `svd(A)`: reducida, `S` es un **vector** | `F = svd(A; full=true)`; `F.U`, `F.S`, `F.V`; `Diagonal(F.S)` |
| 11 | `A\b` con $A$ rectangular de **rango deficiente**: MATLAB da una solución "básica" (con muchos ceros) y una advertencia; Octave da la de norma mínima | `A\b` devuelve la de **norma mínima** (la misma que `pinv(A)*b`), sin advertencia, como Octave | nada que corregir: es otra solución de cuadrados mínimos, igual de válida. Con rango completo, las tres coinciden |
| 12 | `pcg(A, b, tol, maxit, M)`: el precondicionador $M\approx A$ | **igual**: en `cg(A, b; Pl=M)`, `Pl` también aproxima a $A$ (se aplica como $M^{-1}r$) | pasar `Pl = Diagonal(diag(A))`, **no** su inversa. El apunte, en cambio, escribe el algoritmo con $M\approx A^{-1}$ ([[Precondicionamiento y GCP]]) |
| 13 | `roots([1 -6 11 -6])`: coeficientes de **mayor a menor** grado | `Polynomial([1, -6, 11, -6])` los lee de **menor a mayor** | `roots(Polynomial([-6, 11, -6, 1]))` para $x^3-6x^2+11x-6$ |
| 14 | `[X, Y] = meshgrid(x, y); Z = f(X, Y)`: `Z(i,j)` $=f(x_j,y_i)$ (filas = $y$) | no hay `meshgrid` | `Z = [f(x, y) for x in xs, y in ys]` da `Z[i,j]` $=f(x_i,y_j)$, que es lo que espera `contour!(ax, xs, ys, Z)`: **no** transponer |
| 15 | `y = f(x)` con `x` vector funciona si `f` usa `.^`, `.*` | `f(x)` con `f(x) = x^2` y `x` vector da error | `f.(x)` (el punto aplica `f` a cada entrada) |
| 16 | conviene **vectorizar**: los `for` son lentos (Observación 2.3) | en Julia los `for` se compilan y son rápidos | escribir el bucle claro; para recortes dentro de bucles, `@views` evita copias ([[2.2 - Benchmark sustitucion\|Problema 2.2]]) |
| 17 | `zeros(n,1)`, `ones(n,1)`, `b = [8 4 2]'`: vectores columna | son **matrices** de $n\times1$, no vectores: las cuentas andan, pero `A \ b` devuelve una matriz y las funciones declaradas para `AbstractVector` dan `MethodError` | `zeros(n)`, `ones(n)`, `b = [8, 4, 2]` (con comas); `vec(b)` convierte |
| 18 | `I = eye(6)` (la identidad se llama `I` en el Ejercicio 4) | con `using LinearAlgebra`, `I` ya es la identidad "de cualquier tamaño": `I = Matrix(1.0I, 6, 6)` da `UndefVarError` | usar `I` directamente (`A - μ*I`) o llamar a la matriz de otra forma: `Id = Matrix(1.0I, 6, 6)` |

## Comando por comando, según el capítulo del apunte

### Capítulo 1 - Introducción a MATLAB-Octave

**Operaciones y matrices (Sección 1.1, Ejercicios 1-5).** Ver [[Sintaxis basica de Julia]].

| Apunte | Julia | Diferencia |
|---|---|---|
| `% comentario` | `# comentario` | |
| `a = a + 10;` (el `;` oculta el resultado) | `a = a + 10;` | igual en el REPL |
| `ans` | `ans` | igual en el REPL |
| `sqrt`, `log`, `exp`, `sin`, `cos`, `abs` | iguales sobre **números** | sobre matrices, trampa 2 |
| `A = [1 2 3; 4 5 6]` | `A = [1 2 3; 4 5 6]` | queda de enteros (trampa 4) |
| `u = [-8:5]`, `v = [-8:1.5:5]` | `u = -8:5`, `v = -8:1.5:5` | es un rango; `collect(u)` lo convierte en vector |
| `linspace(-8, 5, 10)` | `range(-8, 5, 10)` | `linspace` no existe |
| `length(v)`, `size(A)` | iguales | `size(A)` devuelve una tupla `(4, 3)` |
| `A(2,3)`, `A(3,:)`, `A([2 4],:)` | `A[2, 3]`, `A[3, :]`, `A[[2, 4], :]` | **corchetes** para indexar; `A[3, :]` es un vector columna |
| `A(2,:) = []` (borrar fila) | `A = A[setdiff(1:end, 2), :]` | no se puede borrar en el lugar |
| `u = u'`, `u(end:-1:1)` | `u = u'`, `u[end:-1:1]` o `reverse(u)` | `'` es la traspuesta **conjugada** en los dos |
| `C = [A b']`, `C = [A; b]` | iguales | |
| `rand(4, 6)`, enteros entre 0 y 10 | `rand(4, 6)`, `rand(0:10, 4, 6)` | |
| `zeros(4,6)`, `ones(6,1)` | `zeros(4, 6)`, `ones(6)` | `ones(6, 1)` sería una matriz (trampa 17) |
| `eye(6)`, "la matriz identidad I" | `I` (identidad "de cualquier tamaño") o `Id = Matrix(1.0I, 6, 6)` | `eye` no existe; necesita `LinearAlgebra`; no llamar `I` a una variable (trampa 18) |
| `diag`, `triu`, `tril` | `diagm`/`Diagonal`/`diag`, `triu`, `tril` | trampa 6; necesitan `LinearAlgebra` |
| `A.*B`, `A./B`, `A.^n` | iguales | |
| `F + 2`, `2/F`, `2./F` | `F .+ 2`, (error), `2 ./ F` | trampa 3 |
| `log(A)`, `exp(C)`, `sqrt(B)`, `cos(Z)` | `log.(A)`, `exp.(C)`, ... | trampa 2 |
| `inv(C)`, `det(C)` | `inv(C)`, `det(C)` | `det` necesita `LinearAlgebra` |

**Gráficos (Sección 1.2, Ejercicios 6-10).** Ver [[Graficos con CairoMakie]].

| Apunte | CairoMakie |
|---|---|
| `x = a:.1:b; y = f(x); plot(x, y)` | `x = a:0.1:b`, `lines(x, f.(x))` |
| `plot(x, y, 'r')`, `plot(x, y, 'g.')` | `lines!(ax, x, y, color=:red)`, `scatter!(ax, x, y, color=:green)` |
| `hold on` / `hold off` | no existe: `lines!(ax, ...)` (con `!`) agrega al mismo eje; `lines(...)` sin `!` crea una figura nueva |
| `grid` | la grilla viene activada por defecto |
| `title`, `xlabel`, `ylabel` | `Axis(fig[1, 1], title="...", xlabel="x", ylabel="y")` |
| `text(2, 3, 'y1=x+1')` | `text!(ax, 2, 3, text="y1=x+1")` |
| `gtext(...)` (ubicar con el mouse) | no hay en CairoMakie (no es interactivo); usar `text!` |
| `axis([xmin xmax ymin ymax])` | `limits!(ax, xmin, xmax, ymin, ymax)` |
| `plot3(x, y, z)` | `lines(x, y, z)` |
| `semilogy(k, err)` | `Axis(fig[1, 1], yscale=log10)` y `lines!` |
| `help plot` | `?lines` en el REPL |

**Sistemas, archivos `.m` y control (Secciones 1.3-1.5).** Ver [[Resolver sistemas lineales en Julia]] y [[Sentencias de control en Julia]].

| Apunte | Julia | Diferencia |
|---|---|---|
| `b = [8 4 2]'`; `x = A\b`, `inv(A)*b` | `b = [8, 4, 2]`; `x = A \ b`, `inv(A) * b` | con `[8 4 2]'`, `x` sale matriz de $3\times1$ (trampa 17) |
| archivo `suma.m` con una función, del mismo nombre | archivo `.jl` con **varias** funciones; se carga con `include("archivo.jl")` | el nombre del archivo no importa |
| `function [s] = suma(n) ... end` | `function suma(n) ... return s end` | sin `[s] =`: se devuelve con `return` |
| `function [x, e] = f(...)` (varias salidas) | `return x, e` y `x, e = f(...)` | se devuelve una tupla |
| `if nargout > 1` (calcular solo si se pide) | no existe | devolver siempre todo, o un argumento `calcular_error=true` |
| `for i=1:n,` | `for i in 1:n` | |
| `help nombre`, `type nombre` | `?nombre`; `@less nombre(args)` | |
| `f = @(x) x.^2` | `f = x -> x^2` o `f(x) = x^2` | |
| `fprintf('%d\n', k)` | `println(k)` o `@printf` (de `Printf`) | |

### Capítulo 2 - Métodos directos

| Apunte | Julia | Dónde | Diferencia |
|---|---|---|---|
| `x = zeros(size(b))` | `x = zeros(size(b))` o `similar(b)` | [[Matrices triangulares - sustitucion]] | igual |
| vectorizar `triinf` (Obs. 2.3) | bucles explícitos, `@views` | [[Matrices triangulares - sustitucion]] | trampas 5 y 16 |
| `L\b` más rápido que `triinf` | igual | [[Matrices triangulares - sustitucion]] | |
| `L = eye(n)` (en `eleu`) | `L = Matrix(1.0I, n, n)` | [[Factorizacion LU]] | |
| `[m, k] = max(abs(A(j:n,j)))` (en `eleupiv`) | `k = argmax(abs.(A[j:n, j]))` | [[Pivoteo y matrices de permutacion]] | trampa 7 |
| `chol(A)` | `cholesky(A).U` (o `.L`) | [[Factorizacion de Cholesky]] | devuelve un objeto; exige simetría **exacta** |
| `tic; ...; toc` | `@elapsed`, `@time`, `@btime` (BenchmarkTools) | [[2.2 - Benchmark sustitucion\|2.2]] | la 1ª corrida incluye compilar |
| `diag(dmenos(2:n), -1)` | `diagm(-1 => dmenos[2:n])` o `Tridiagonal(...)` | [[2.5 - Factorizacion LU tridiagonal\|2.5]] | trampa 6 |
| `[L, U] = lu(A)` | `F = lu(A)` | [[2.10 - Funcion lu de Julia\|2.10]] | trampa 8 |

### Capítulo 3 - Factorización QR

| Apunte | Julia | Dónde | Diferencia |
|---|---|---|---|
| `A\b`, $A$ rectangular | `A \ b` (QR con pivoteo) | [[3.2 - Funcion mincuad\|3.2]] | trampa 11 |
| `pinv(A)` | `pinv(A)` | [[3.2 - Funcion mincuad\|3.2]] | igual (vía SVD) |
| `help \`, `help pinv` | `?\`, `?pinv` | [[3.2 - Funcion mincuad\|3.2]] | |
| `a = linspace(1,5,n)'` | `a = range(1, 5, n)` | [[3.6 - Estabilidad experimental minimos cuadrados\|3.6]] | ya es columna, sin `'` |
| `A = [a.^3, a.^2, a, ones(n,1)]` | `A = [a.^3 a.^2 a ones(n)]` | [[3.6 - Estabilidad experimental minimos cuadrados\|3.6]] | sin comas (con comas arma un vector de vectores) |
| `[x, e] = qrsolve(U, R, b)` con `nargout` | `x, e = qrsolve(U, R, b)` | [[Matrices de Householder]] | siempre devuelve `e` |
| `[Q, R] = qr(A)` | `F = qr(A)` | [[Matrices de Householder]] | trampa 9 |

### Capítulo 4 - Métodos iterativos estacionarios

| Apunte | Julia | Dónde | Diferencia |
|---|---|---|---|
| `norm(A)`, `norm(A,1)`, `norm(A,inf)` | `opnorm(A)`, `opnorm(A, 1)`, `opnorm(A, Inf)` | [[Normas de vectores y matrices]] | trampa 1 |
| `cond(A)`, `cond(A, p)` | `cond(A)`, `cond(A, p)` | [[Numero de condicion y error relativo]] | igual, también para rectangulares |
| `rcond(A)` (estimación de $1/\kappa_1$) | no existe: `1 / cond(A, 1)` | [[Numero de condicion y error relativo]] | el de Julia es el valor exacto, no una estimación |
| `[U, S, V] = svd(A)` | `F = svd(A)`; `svdvals(A)` | [[Estabilidad y numero de condicion]] | trampa 10 |

### Capítulo 5 - Métodos de descenso

| Apunte | Julia | Dónde | Diferencia |
|---|---|---|---|
| `pcg(A, b, tol, maxit, M)` | `cg(A, b; Pl=M, reltol=tol, maxiter=maxit, log=true)` (IterativeSolvers) | [[Precondicionamiento y GCP]] | trampa 12 |
| `cholinc` (hoy `ichol`) | `CholeskyPreconditioner(A, memoria)` (Preconditioners) o la `icholesky` propia | [[Precondicionadores genericos]] | no hay Cholesky incompleta en la biblioteca estándar |
| `spdiags([-e 2*e -e], -1:1, n, n)` | `spdiagm(-1 => -e[1:n-1], 0 => 2e, 1 => -e[1:n-1])` (SparseArrays) | [[5.5 - Comparacion metodos sistema 1D\|5.5]] | cada diagonal con **su** largo; o `SymTridiagonal`, sin `SparseArrays` |
| `sparse(A)`, `full(S)`, `nnz(S)` | `sparse(A)`, `Matrix(S)`, `nnz(S)` | [[Sparse]] | `full` no existe |
| `[x, iter, X] = gradconj(A, ...)` con `A` matriz **o** rutina | `A isa Function ? A(v) : A*v` | [[5.3 - Programar descenso y GC\|5.3]] | la "rutina" es una función común de Julia |
| `rc = zeros(nc,1)` (en `restringir`, `vciclo`) | `rc = zeros(nc)` | [[Multigrid en 1D - transferencia e implementacion]] | trampa 17 |
| `x = A\b` como solución "exacta" | `A \ b` | [[5.5 - Comparacion metodos sistema 1D\|5.5]] | igual |

### Capítulo 6 - Sistemas no lineales

| Apunte | Julia | Dónde | Diferencia |
|---|---|---|---|
| `[x, iter, X] = newton(F, DF, x0, miter, tol)` | `x, iter, X = newton(F, DF, x0, miter, tol)` | [[6.9 - Programar Newton\|6.9]] | tupla |
| "referencia a la función" `F` (`@F` o `@(x) ...`) | se pasa la función por nombre: `newton(F, DF, ...)` | [[6.9 - Programar Newton\|6.9]] | |
| `DF(x)\F(x)` | `DF(x) \ F(x)` | [[6.9 - Programar Newton\|6.9]] | igual |
| `meshgrid` + `contour(X, Y, Z, [0 0])` | comprensión + `contour!(ax, xs, ys, Z, levels=[0])` | [[6.11 - Cuatro ceros y fminsearch\|6.11]] | trampa 14 |
| `fminsearch(h, x0)` (`h` de un vector) | `optimize(h, x0, NelderMead())` (Optim) | [[6.11 - Cuatro ceros y fminsearch\|6.11]] | símplex inicial y tolerancias por defecto distintos |

### Capítulo 7 - Autovalores

| Apunte | Julia | Dónde | Diferencia |
|---|---|---|---|
| `roots(c)` | `roots(Polynomial(reverse(c)))` (Polynomials) o `eigvals` de la compañera | [[Autovalores - repaso y por que los metodos son iterativos]] | trampa 13 |
| `[Q, R] = qr(A)` en el algoritmo QR | `F = qr(A)`; `F.R * Matrix(F.Q)` | [[7.7 - Implementar el algoritmo QR\|7.7]] | trampa 9 (cuadrada: sin diferencia de tamaños) |
| `eig(A)` (no aparece en el apunte) | `eigvals(A)`, `eigen(A)` | [[Referencia de Julia#Autovalores (Capítulo 7)]] | |

## Verificación

Cada trampa de la tabla, ejecutada. Los resultados están en los comentarios.

```julia
using LinearAlgebra, SparseArrays, Polynomials

M = [4.0 3 2; 6 3 1; 8 5 9]

# 1. norm de una matriz: Frobenius, no la norma 2
norm(M)                     # 15.652  (Frobenius)
opnorm(M)                   # 15.167  (norma 2 = mayor valor singular)

# 2. exp de una matriz cuadrada: exponencial matricial
B = [2.0 1; 1 3]
exp(B)                      # [13.18 14.88; 14.88 28.07]  (e^B)
exp.(B)                     # [7.389 2.718; 2.718 20.09]  (entrada por entrada)

# 3. escalar con matriz: hace falta el punto
B .+ 2                      # B + 2 da MethodError
2 ./ B                      # 2 / B da MethodError

# 4. una matriz de enteros no acepta fracciones
A = [1 2 3; 4 5 6]
A = float(A)                # sin esta línea, la siguiente da InexactError
A[2, :] = A[2, :] / 4

# 5. un recorte de fila es un vector columna
x = [1.0, 1.0]
dot(A[2, 1:2], x)           # A[2, 1:2] * x da MethodError

# 6. diag solo extrae; para construir, diagm
diagm(-1 => [1, 2])         # 3x3 con 1, 2 en la subdiagonal

# 7. máximo y su posición
m, k = findmax(abs.([3, -7, 5]))     # (7, 2)

# 8. lu: A[p, :] = L U, con L triangular
F = lu(M)
F.L * F.U ≈ M[F.p, :]       # true

# 9 y 10. qr y svd reducidas por defecto
R = rand(5, 3)
size(Matrix(qr(R).Q))       # (5, 3)
size(qr(R).R)               # (3, 3)
size(qr(R).Q * Matrix(1.0I, 5, 5))   # (5, 5): Q completa
size(svd(R).U)              # (5, 3)
size(svd(R; full=true).U)   # (5, 5)

# 11. rango deficiente: A\b da la solución de norma mínima
Rd = [1.0 2 3; 2 4 6; 1 1 1; 0 1 0]
b = [1.0, 2, 3, 4]
Rd \ b ≈ pinv(Rd) * b       # true

# 12. el precondicionador de cg aproxima a A: ver el bloque de abajo

# 13. roots: coeficientes de menor a mayor grado
roots(Polynomial([-6, 11, -6, 1]))   # [1.0, 2.0, 3.0] para x³ - 6x² + 11x - 6

# lo mismo sin paquete: autovalores de la matriz compañera
c = [1, -6, 11, -6]                  # orden de MATLAB: de mayor a menor grado
C = diagm(-1 => ones(2))
C[1, :] = -c[2:end] / c[1]
eigvals(C)                           # 1, 2, 3 (en algún orden)

# 14. grilla para contour: Z[i, j] = f(xs[i], ys[j])
xs = 1:3
ys = 10:10:20
Z = [x + y for x in xs, y in ys]
size(Z)                     # (3, 2): una fila por cada x

# 17. zeros(n, 1) es una matriz, zeros(n) un vector
size(zeros(3, 1))           # (3, 1)
size(zeros(3))              # (3,)
size([3.0 5 -1; 1 -6 1; 1 0 1] \ [8 4 2]')   # (3, 1): matriz
size([3.0 5 -1; 1 -6 1; 1 0 1] \ [8, 4, 2])  # (3,): vector

# 18. I ya es la identidad: la matriz explícita va con otro nombre
Id = Matrix(1.0I, 3, 3)

# spdiags -> spdiagm
n = 5
e = ones(n)
S = spdiagm(-1 => -e[1:n-1], 0 => 2e, 1 => -e[1:n-1])
Matrix(S)                   # full(S) no existe
nnz(S)                      # 13

# rcond -> 1 / cond(A, 1)
1 / cond(M, 1)              # 0.0285
```

Trampa 12, con `IterativeSolvers` (matriz sdp de $200\times200$ con la diagonal muy mal escalada):

```julia
using LinearAlgebra, IterativeSolvers, Random

Random.seed!(1)
n = 200
d = 10 .^ range(0, 4, n)
B = randn(n, n) / 30
A = Symmetric(Diagonal(d) + B * B' .* sqrt.(d * d'))
b = ones(n)
D = Diagonal(diag(A))

_, h0 = cg(A, b; reltol=1e-10, maxiter=5000, log=true)
_, h1 = cg(A, b; Pl=D, reltol=1e-10, maxiter=5000, log=true)
_, h2 = cg(A, b; Pl=inv(D), reltol=1e-10, maxiter=5000, log=true)

h0.iters        # 694   sin precondicionar
h1.iters        # 14    Pl = D ≈ A           (correcto)
h2.iters        # 5000  Pl = D⁻¹ ≈ A⁻¹       (no converge)
```

## Ver también
- [[Referencia de Julia]] (qué función usar para cada cuenta)
- [[Sintaxis basica de Julia]], [[Graficos con CairoMakie]], [[Sentencias de control en Julia]]
- [[Inicio]]
