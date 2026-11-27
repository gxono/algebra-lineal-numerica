---
tags: [glosario, capitulo6]
aliases: [clase C1, clase C2, C1, C2, continuamente diferenciable, dos veces continuamente diferenciable, C infinito]
---

# Funciones de clase $\mathcal C^k$ ($\mathcal C^0$, $\mathcal C^1$, $\mathcal C^2$, $\mathcal C^\infty$)

## Definición

Sea $D\subset\mathbb{R}^n$ abierto y $F:D\to\mathbb{R}^m$, con componentes $f_1,\dots,f_m$. Se dice que $F$ es **de clase $\mathcal C^k$ en $D$** (se escribe $F\in\mathcal C^k(D)$) si **todas las derivadas parciales de $F$ hasta orden $k$ existen y son continuas** en $D$.

- **$\mathcal C^0$:** $F$ es continua.
- **$\mathcal C^1$** ("continuamente diferenciable", la [[Sistemas no lineales - planteo y jacobiano#Definición 6.4 (continuamente diferenciable)|Definición 6.4]]): existen todas las $\dfrac{\partial f_i}{\partial x_j}$ y son continuas. Entonces $F$ es diferenciable y su **jacobiano $F'(x)$ cambia en forma continua con $x$**.
- **$\mathcal C^2$** ("dos veces continuamente diferenciable"): además existen y son continuas todas las derivadas segundas $\dfrac{\partial^2f_i}{\partial x_j\,\partial x_k}$. O sea: **el jacobiano $F'$ es a su vez $\mathcal C^1$**.
- **$\mathcal C^\infty$:** existen y son continuas las derivadas de todos los órdenes.

Cada clase está contenida en la anterior: $\mathcal C^\infty\subset\cdots\subset\mathcal C^2\subset\mathcal C^1\subset\mathcal C^0$.

"De clase $\mathcal C^k$ **en un entorno de $x_*$**" significa que existe una bola $B(x_*,\delta)$ donde $F$ es $\mathcal C^k$. No hace falta que lo sea en todo el dominio.

## Ejemplos (para ver la diferencia entre clases)

| Función | Clase | Por qué |
|---|---|---|
| polinomios, $e^x$, $\sin x$, $\cos x$, $\arctan x$, y sus sumas, productos, cocientes (donde el denominador no se anula) y composiciones | $\mathcal C^\infty$ | todas las derivadas existen y son continuas |
| $\log(y^2)$ (Parcial 2, Problema 2) | $\mathcal C^\infty$ **en $y\neq0$** | en $y=0$ ni siquiera está definida |
| $\lvert x\rvert$ | $\mathcal C^0$, no $\mathcal C^1$ | no es derivable en $0$ |
| $x\lvert x\rvert$ | $\mathcal C^1$, no $\mathcal C^2$ | su derivada es $2\lvert x\rvert$: continua, pero no derivable en $0$ |
| $x+\lvert x\rvert^{\alpha}x$, $0<\alpha<1$ ([[6.15 - Newton para x mas x a la 1 mas alfa\|Problema 6.15]]) | $\mathcal C^1$, no $\mathcal C^2$ | $F'(x)=1+(1+\alpha)\lvert x\rvert^\alpha$ es continua, pero $F''$ explota en $0$ |

El último ejemplo muestra que la diferencia entre $\mathcal C^1$ y $\mathcal C^2$ **se nota en la práctica**: Newton converge, pero con orden $1+\alpha$ en vez de $2$.

## Para qué se piden en el curso

| Hipótesis | Qué garantiza | Dónde se usa |
|---|---|---|
| $G\in\mathcal C^1$ en un convexo | se puede acotar $\|G(x)-G(y)\|$ con $\max\|G'\|$ (valor medio vectorial) | [[Teorema 6.16]], [[Corolario 6.19]], [[6.2 - Contraccion local si rho menor que 1\|Problema 6.2]] |
| $F'$ continua en $x_*$ (algo menos que $\mathcal C^1$) | $F'(x)$ sigue invertible cerca de $x_*$: Newton está bien definido y converge superlinealmente | [[Corolario 6.22]], [[Teorema 6.23]] |
| $F\in\mathcal C^2$ cerca de $x_*$ | $F'$ es Lipschitz cerca de $x_*$: Newton converge **cuadráticamente** | [[Metodo de Newton - convergencia cuadratica#Observación 6.25 (cuándo vale (6.5))\|Observación 6.25]], [[Teorema 6.24]] |
| $F\in\mathcal C^1$ en todo $\mathbb{R}^n$ (+ convexidad) | convergencia global de Newton | [[Teorema 6.29]] (Newton-Baluev) |

**Regla práctica:** si el método **ya usa derivadas** de $F$ (como Newton, que usa $F'$) y se quiere aplicar un teorema que deriva **la función de iteración** $G$, hace falta una derivada más. Por ejemplo, en Newton-Jacobi $G$ contiene $\partial f/\partial x$; para que $G$ sea $\mathcal C^1$ hace falta que $f$ sea $\mathcal C^2$ ([[Parcial 2 2025 - Problema 1]]).

## Cómo verificarlo en un ejercicio

Casi siempre alcanza con mirar la fórmula: si $F$ se arma con funciones $\mathcal C^\infty$ (polinomios, exponenciales, trigonométricas, logaritmos) mediante sumas, productos, cocientes y composiciones, es $\mathcal C^\infty$ en todo punto donde esté definida (denominadores $\neq0$, argumentos de $\log$ positivos, etc.). Los puntos a mirar con cuidado son los de valores absolutos, raíces y potencias no enteras en $0$, y los bordes del dominio.

## Ver también
- [[Sistemas no lineales - planteo y jacobiano]] (Definiciones 6.3 y 6.4)
- [[Matriz jacobiana]]
- [[Glosario - Indice|Glosario]]
