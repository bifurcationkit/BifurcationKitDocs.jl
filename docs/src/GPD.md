# Generalized period-doubling point (GPD)

```@contents
Pages = ["GPD.md"]
Depth = 2
```

!!! warning
    Work in progress

At a generalized period-doubling (GPD) bifurcation of a periodic orbit $\gamma$ (with period $T$) for parameter value $p_0$ for the Cauchy problem

$$\frac{du}{dt}=F(u,p),\tag{E}$$

the eigenvalues (Floquet coefficients) of the monodromy operator $\mathcal M=Y(T)$ solution to

$$\frac{dY}{dt}=A(t)Y(t), Y(0)=I_n$$

contain the simple eigenvalue $\mu=-1$, in addition to the trivial multiplier $1$. The multipliers of the periodic orbit are thus $\{1,-1\}$. A GPD point is a period-doubling point at which the cubic coefficient of the period-doubling normal form vanishes, making the bifurcation degenerate.

GPD points of periodic orbits are detected during the two-parameter continuation of Period-doubling points, see [Continuation of Period-doubling (PD) bifurcations of periodic orbits](@ref).

## Which method to use?

- For periodic orbits based on orthogonal collocation, the GPD point is detected but the computation of the normal form coefficients is **not yet implemented**.
- For periodic orbits based on the shooting method, the GPD normal form is available, computed from the Poincaré return map (see below).
- For periodic orbits based on Trapezoidal rule, the computation of the normal form is **not yet implemented**.

!!! note "Branch switching"
    Automatic branch switching (`continuation(br, ind)`) is **not available** from a GPD point.

## Normal form based on Poincaré return map

The normal form of the Poincaré return map can be computed for a fixed point of a map

$$x_{n+1}=\mathbf F(x_n,p).$$

At a GPD point, the jacobian $\mathbf A=d\mathbf F(x_0,p_0)$ has the simple eigenvalue $-1$ and the cubic coefficient of the period-doubling normal form vanishes. The normal form reads

$$x_{n+1}=-x_n + b x_n^3 + c x_n^5 \tag{N}$$

where $b$ is the standard period-doubling coefficient and $c$ is the coefficient of the degenerate (generalized) period-doubling normal form. At a GPD point, one has $b\approx 0$ and the nondegeneracy condition is $c\neq 0$.

The computation of $c$ requires the fourth and fifth differentials of the map, which can be passed to the `BifurcationProblem`.

For a periodic orbit computed with the shooting method, the normal form is computed by applying the above to the Poincaré return map: `get_normal_form(br, ind)` returns a point of type `GPDPO` with `gpdp.prm == true`.

## Normal form based on Iooss method

On the two-dimensional critical center manifold of the periodic orbit, parameterized by $(\tau,\xi)$ with $\tau\in[0,2T]$ and $\xi\in\mathbb R$, the periodic normal form reads [^DeWitte]

$$\left\{\begin{aligned}
\frac{d\tau}{dt} &= 1 + \alpha_1\xi^2 + \alpha_2\xi^4, \\
\frac{d\xi}{dt} &= e\,\xi^5,
\end{aligned}\right.$$

where $\alpha_1,\alpha_2,e\in\mathbb R$. The $2T$-shift along the orbits of this system approximates the second iterate of the restricted Poincaré map. The nondegeneracy condition is $e\neq0$; if $e<0$ the limit point curve of the period-doubled cycles is tangent to the subcritical period-doubling branch, while $e>0$ corresponds to the opposite situation. The computation of these coefficients is **not yet implemented** in `BifurcationKit`.

## See also

- [Continuation of Period-doubling (PD) bifurcations of periodic orbits](@ref)
- [Period-doubling point](@ref)

## References

[^KuznetsovMeijer2005]:> Kuznetsov, Yuri A., and Hil G. E. Meijer. "Numerical Normal Forms for Codim 2 Bifurcations of Fixed Points with at Most Two Critical Eigenvalues." SIAM Journal on Scientific Computing 26, no. 6 (2005): 1932–54.

[^Govaerts2007]:> Govaerts, Willy, Yu. A. Kuznetsov, and R. Khoshsiar Ghaziani. "Numerical Methods for Two-Parameter Local Bifurcation Analysis of Maps." SIAM Journal on Scientific Computing 29, no. 6 (2007): 2644–67.

[^Kuznetsov]:> Kuznetsov, Yu. A. "Elements of Applied Bifurcation Theory," 3rd ed. Springer, 2023.

[^Dhooge]:> Dhooge, A., W. Govaerts, Yu. A. Kuznetsov, H. G. E. Meijer and B. Sautois. "New features of the software MatCont for bifurcation analysis of dynamical systems." Mathematical and Computer Modelling of Dynamical Systems 14, no. 2 (2008): 147–75.

[^DeWitte]:> De Witte, V., F. Della Rossa, W. Govaerts and Yu. A. Kuznetsov. "Numerical Periodic Normalization for Codim 2 Bifurcations of Limit Cycles: Computational Formulas, Numerical Implementation, and Examples." SIAM Journal on Applied Dynamical Systems 12, no. 2 (2013): 722–788.
