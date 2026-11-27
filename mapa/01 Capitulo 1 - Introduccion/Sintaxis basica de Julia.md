---
tags: [capitulo1, definicion]
---

# Sintaxis básica de Julia

> [!idea]
> Vectores son columna por convención en todo el curso. $A[i,:]$ es fila $i$, $A[:,j]$ es columna $j$. `tril`/`triu`/`diag`/`Diagonal` se usan todo el tiempo desde el Capítulo 2.

> [!julia] En Julia: los comandos de los Ejercicios 1-5 del apunte (MATLAB/Octave)
> Lo que cambia respecto del apunte:
> - se indexa con **corchetes**: `A[2, 3]`, `A[3, :]`, `A[[2, 4], :]`;
> - `linspace(a, b, n)` → `range(a, b, n)`; `eye(n)` → `I` o `Matrix(1.0I, n, n)`; `diag(v)` → `diagm(v)`;
> - escalar con matriz lleva punto: `F .+ 2`, `2 ./ F` (`F + 2` y `2/F` dan error);
> - `log(A)`, `exp(C)`, `sqrt(B)`, `cos(Z)` sin punto son funciones **matriciales**: entrada por entrada es `log.(A)`, `exp.(C)`, ...;
> - `A = [1 2 3; 4 5 6]` es una matriz de **enteros**: no acepta asignar fracciones (`InexactError`);
> - no llamar `I` a una matriz (ya es la identidad de `LinearAlgebra`); `zeros(6, 1)` es una matriz, `zeros(6)` un vector.
>
> El Ejercicio 4(b) traducido está en [[#Ejercicios 4 y 5 del apunte]]. Tabla completa: [[Julia vs MATLAB-Octave#Capítulo 1 - Introducción a MATLAB-Octave]].

## Matrices y vectores

```julia
A = [1 2 3; 4 5 6; 7 8 9; 10 11 12]   # matriz 4x3, separador de filas ";"
v = -8:5                       # range (no vector denso)
w = range(-8, 5, 10)            # 10 puntos equiespaciados entre -8 y 5
collect(v)                      # materializa el range en un Vector

size(A)                         # (4,3)
A[2,3]                           # elemento fila 2, columna 3
A[3,:]                           # fila 3 (como vector)
A[:,3]                           # columna 3
A[[2,4], :]                      # filas 2 y 4
A[2:4, :]                        # filas 2 a 4
```

## Concatenar y operar

```julia
[A b]           # concatenación horizontal (hcat) - requiere b columna del mismo n° de filas
[A; b']         # concatenación vertical (vcat)
A .+ 1          # suma elemento a elemento (broadcasting)
A .^ 2          # potencia elemento a elemento (≠ A^2, que es producto matricial)
```

> [!pendiente]
> Ojo con la diferencia $A^2$ (producto matricial $A*A$) vs $A.^2$ (cada entrada al cuadrado). Es un error típico de parcial.

## Matrices especiales

```julia
I(4)               # identidad 4x4 (tipo UniformScaling/Diagonal)
Diagonal(v)        # matriz diagonal eficiente a partir de un vector
diagm(v)           # matriz diagonal densa
diagm(1 => v)      # v en la sobre-diagonal
triu(A), tril(A)   # parte triangular superior/inferior (incluye diagonal)
triu(A,1)          # estrictamente superior (sin diagonal)
tril(A,-1)         # estrictamente inferior (sin diagonal)
```

> [!pendiente]
> **Diferencia clave con Octave:** en Octave, `diag` tiene doble propósito (extrae la diagonal de una matriz, o construye una matriz diagonal a partir de un vector). En Julia, `diag` **solo extrae** la diagonal; para construir hay que usar `Diagonal(v)` o `diagm(v)`.

## Ejercicios 4 y 5 del apunte

Ejercicio 4(b), matriz por matriz, y las operaciones del Ejercicio 5 que cambian en Julia:

```julia
using LinearAlgebra

u = rand(-8:8, 1, 6)          # fila de 6 enteros aleatorios entre -8 y 8
v = fill(2.0, 6)              # columna de 6 elementos iguales a 2
A = rand(0:10, 4, 6)          # 4x6, enteros aleatorios entre 0 y 10
B = 20 * rand(4, 6) .- 10     # 4x6, aleatorios entre -10 y 10
C = triu(rand(6, 6))          # 6x6 triangular superior aleatoria
D = diagm(vec(u))             # diagonal con u en la diagonal (diag(u) en MATLAB)
E = rand(-9:9, 6, 6)          # 6x6, enteros aleatorios
F = rand(-7:5, 6, 8)          # 6x8, enteros entre -7 y 5
Id = Matrix(1.0I, 6, 6)       # identidad de orden 6 (no llamarla I)
Z = zeros(4, 6)               # nula 4x6

A + Z                         # igual que en MATLAB
F .+ 2                        # F + 2 da error
F / 2                         # igual que en MATLAB
2 ./ F                        # 2/F da error (y F tiene ceros: aparecen Inf)
v * u                         # 6x6 (columna por fila)
u * v                         # vector de 1 elemento (fila por columna)
D^3                           # potencia matricial
A .^ 2                        # cada entrada al cuadrado
log.(A)                       # entrada por entrada (log(A) da error: A no es cuadrada)
exp(C)                        # exponencial MATRICIAL de C
exp.(C)                       # exponencial de cada entrada
inv(C)
det(E)
```

## Funciones y despacho

```julia
factorial(n)                 # ya viene en Base
comb(n, k) = factorial(n) / (factorial(k) * factorial(n - k))   # función de una línea
```

Julia usa *despacho múltiple*: se pueden definir varios métodos para la misma función según el tipo de los argumentos (por ejemplo, `eleu(A::Tridiagonal)` vs `eleu(A::Bidiagonal)` en el [[Capitulo 2 - MOC|Capítulo 2]]), y Julia elige automáticamente la versión más específica y más eficiente según el tipo de la matriz.

## Ver también
- [[Resolver sistemas lineales en Julia]]
- [[Graficos con CairoMakie]]
- [[Referencia de Julia]] (qué función usar para cada cuenta, built-in vs. implementación propia, Symbolics.jl)
