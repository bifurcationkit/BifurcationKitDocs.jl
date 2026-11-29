# Fold-Neimark-Sacker point (FoldNS)

```@contents
Pages = ["FoldNS.md"]
Depth = 2
```

!!! warning
    Work in progress

At a fold / Neimark-Sacker (FoldNS) bifurcation of a periodic orbit $\gamma$ (with period $T$) for parameter value $p_0$ for the Cauchy problem

$$\frac{du}{dt}=F(u,p),\tag{E}$$

the eigenvalues (Floquet coefficients) of the monodromy operator $\mathcal M=Y(T)$ solution to

$$\frac{dY}{dt}=A(t)Y(t), Y(0)=I_n$$

contain the double eigenvalue $\mu=1$ and the pair of complex conjugate eigenvalues $e^{\pm i\alpha}$ on the unit circle. The multipliers of the periodic orbit are thus $\{1,1,e^{\pm i\alpha}\}$ (the first $1$ is the trivial multiplier of any periodic orbit).

## Detection

FoldNS points of periodic orbits are detected during the two-parameter continuation of Fold points and of Neimark-Sacker points, see [Continuation of Fold of periodic orbits](@ref fold-po) and [Continuation of Neimark-Sacker (NS) bifurcations of periodic orbits](@ref).

## Which method to use?

- For periodic orbits based on the shooting method, the FoldNS normal form is available, computed from the Poincaré return map (see below).
- For periodic orbits based on orthogonal collocation and periodic orbits based on Trapezoidal rule, the computation of the normal form coefficients is **not yet implemented**.

You can call

```julia
fnpo = get_normal_form(br, ind)
```

which returns a point of type `FoldNSPO` from which you can access `fnpo.po`, `fnpo.T`, `fnpo.params`, `fnpo.ζ` and `fnpo.ζ★`. For collocation and Trapezoid, the field `fnpo.nf` is `nothing` until the coefficients are implemented.

!!! note "Branch switching"
    Automatic branch switching (`continuation(br, ind)`) is **not available** from a FoldNS point.

## Normal form based on Poincaré return map

The bifurcation can be studied through the Poincaré return map, for which the fixed point has the multipliers $1$ and $e^{\pm i\theta}$. On the three-dimensional center manifold, using a real coordinate $x$ and a complex coordinate $z$, the hypernormal form reads

$$\left\{\begin{aligned}
x' &= x +\beta_1+ a\,x^2 + b\,|z|^2 + c\,x^3+\cdots, \\
z' &= e^{i\theta} z\,(1+\beta_2 + \gamma\,x + \delta x^2) + \cdots.
\end{aligned}\right.$$

For a periodic orbit computed with the shooting method, the normal form is computed by applying the above to the Poincaré return map: `get_normal_form(br, ind)` returns a point of type `FoldNSPO` with `fnpo.prm == true`.

## Normal form based on Iooss method

This case is not covered by [^DeWitte]: a Fold-NS point has four Floquet multipliers on the unit circle (the trivial multiplier $1$, the double multiplier $1$ of the fold and the pair $e^{\pm i\alpha}$), whereas the paper treats cases with no more than three. On the four-dimensional center manifold of the periodic orbit, using a real coordinate $\xi_1$ transverse to the cycle and a complex coordinate $\xi_2$, the periodic normal form reads

$$\left\{\begin{aligned}
\frac{d\tau}{dt} &= 1 + \cdots, \\
\frac{d\xi_1}{dt} &= a\,\xi_1^2 + b\,|\xi_2|^2 + \cdots, \\
\frac{d\xi_2}{dt} &= i\omega\,\xi_2 + c\,\xi_1\xi_2 + d\,\xi_2|\xi_2|^2 + \cdots,
\end{aligned}\right.$$

where $\tau\in[0,T]$, $a,b\in\mathbb R$ and $c,d\in\mathbb C$. The nondegeneracy conditions are $a\neq0$ and $\Re(d)\neq0$. The paper does not provide computational formulas for these coefficients, and their computation is **not yet implemented** in `BifurcationKit`.

## See also

- [Continuation of Fold of periodic orbits](@ref fold-po)
- [Continuation of Neimark-Sacker (NS) bifurcations of periodic orbits](@ref)

## References

[^Kuznetsov]:> Kuznetsov, Yu. A. "Elements of Applied Bifurcation Theory," 3rd ed. Springer, 2023.

[^Govaerts]:> Govaerts, W. "Numerical Methods for Bifurcations of Dynamical Equilibria." SIAM, 2000.

[^Dhooge]:> Dhooge, A., W. Govaerts, Yu. A. Kuznetsov, H. G. E. Meijer and B. Sautois. "New features of the software MatCont for bifurcation analysis of dynamical systems." Mathematical and Computer Modelling of Dynamical Systems 14, no. 2 (2008): 147–75.

[^DeWitte]:> De Witte, V., F. Della Rossa, W. Govaerts and Yu. A. Kuznetsov. "Numerical Periodic Normalization for Codim 2 Bifurcations of Limit Cycles: Computational Formulas, Numerical Implementation, and Examples." SIAM Journal on Applied Dynamical Systems 12, no. 2 (2013): 722–788.
