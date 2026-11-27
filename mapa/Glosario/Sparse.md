---
tags: [glosario, capitulo2, capitulo5]
---

# Sparse (matriz)

## Definición

Matriz donde la gran mayoría de las entradas son cero (típicamente $O(n)$ no-nulos en vez de los $O(n^2)$ de una matriz densa) - por ejemplo la tridiagonal `tridiag(-1,2,-1)` que aparece en varios capítulos. Importa porque factorizar una matriz sparse puede generar [[Fill-in|fill-in]] y destruir esa estructura; por eso para sistemas grandes y sparse suele convenir un método iterativo (GC, GMRes) o uno que respete la estructura (tridiagonal, multigrid) antes que factorizar directo.

> [!julia] En Julia: `sparse`, `full`, `spdiags`
> Con `using SparseArrays` (viene con Julia): `sparse(A)` igual que en MATLAB/Octave; `full(S)` → `Matrix(S)`; `nnz(S)` igual; `spdiags` → `spdiagm(-1 => ..., 0 => ..., 1 => ...)`. Para tridiagonales alcanza con `Tridiagonal` o `SymTridiagonal`, sin `SparseArrays`. Ver [[Julia vs MATLAB-Octave#Capítulo 5 - Métodos de descenso]].

## Ver también
- [[Fill-in]]
- [[Resolver sistemas lineales en Julia]]
- [[Glosario - Indice|Glosario]]
