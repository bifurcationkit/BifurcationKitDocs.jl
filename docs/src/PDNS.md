# Period-Doubling / Neimark-Sacker point (PD-NS)

```@contents
Pages = ["PDNS.md"]
Depth = 2
```

!!! warning
    Work in progress

At a period-doubling / Neimark-Sacker (PD-NS) bifurcation of a periodic orbit $\gamma$ (with period $T$) for parameter value $p_0$ for the Cauchy problem

$$\frac{du}{dt}=F(u,p),\tag{E}$$

the eigenvalues (Floquet coefficients) of the monodromy operator $\mathcal M=Y(T)$ solution to

$$\frac{dY}{dt}=A(t)Y(t), Y(0)=I_n$$

contain the simple eigenvalue $\mu=-1$ and the pair of complex conjugate eigenvalues $e^{\pm i\alpha}$ on the unit circle, with $\alpha\in(0,\pi)$ (away from the strong resonances), in addition to the trivial multiplier. The multipliers of the periodic orbit are thus $\{1,-1,e^{\pm i\alpha}\}$.

## Detection

PD-NS points of periodic orbits are detected during the two-parameter continuation of Period-doubling points and of Neimark-Sacker points, see [Continuation of Period-doubling (PD) bifurcations of periodic orbits](@ref) and [Continuation of Neimark-Sacker (NS) bifurcations of periodic orbits](@ref). The symbol used for this bifurcation is `:pdNS`.

## Which method to use?

The detection of PD-NS points is available for periodic orbits computed by orthogonal collocation and by the shooting method (with the minimally augmented formulation).

- For periodic orbits based on the shooting method, the PD-NS normal form is available, computed from the Poincaré return map (see below).
- For periodic orbits based on orthogonal collocation and periodic orbits based on Trapezoidal rule, the computation of the normal form coefficients is **not yet implemented**.

You can call

```julia
pdnpo = get_normal_form(br, ind)
```

which returns a point of type `PDNSPO` from which you can access `pdnpo.po`, `pdnpo.T`, `pdnpo.params`, `pdnpo.ζ` and `pdnpo.ζ★`. For collocation and Trapezoid, the field `pdnpo.nf` is `nothing` until the coefficients are implemented.

!!! note "Branch switching"
    Automatic branch switching (`continuation(br, ind)`) is **not available** from a PD-NS point.

## Normal form based on Poincaré return map

The Poincaré return map has the multipliers $-1$ and $e^{\pm i\theta}$. On the three-dimensional center manifold, using a real coordinate $x$ (the flip direction) and a complex coordinate $z$ (the rotation), its normal form reads

$$\left\{\begin{aligned}
x_{n+1} &= -x_n + a\,x_n^3 + b\,x_n|z_n|^2 + \cdots, \\
z_{n+1} &= e^{i\theta} z_n + c\,x_n^2 z_n + d\,z_n|z_n|^2 + \cdots,
\end{aligned}\right.$$

where $a,b\in\mathbb R$ and $c,d\in\mathbb C$. The nondegeneracy conditions involve $a$, $b$ and $\Re(d)$.

For a periodic orbit computed with the shooting method, the normal form is computed by applying the above to the Poincaré return map: `get_normal_form(br, ind)` returns a point of type `PDNSPO` with `pdnpo.prm == true`.

## Normal form based on Iooss method

The periodic normalization of a PD-NS point is not covered by [^DeWitte]: the paper treats all cases (except weak resonances) with no more than three Floquet multipliers on the unit circle, whereas a PD-NS point has four ($1$, $-1$ and $e^{\pm i\alpha}$). The computation of the periodic normal form coefficients of a PD-NS point is **not yet implemented** in `BifurcationKit`.

## See also

- [Continuation of Period-doubling (PD) bifurcations of periodic orbits](@ref)
- [Continuation of Neimark-Sacker (NS) bifurcations of periodic orbits](@ref)

## References

[^Kuznetsov]:> Kuznetsov, Yu. A. "Elements of Applied Bifurcation Theory," 3rd ed. Springer, 2023.

[^Govaerts]:> Govaerts, W. "Numerical Methods for Bifurcations of Dynamical Equilibria." SIAM, 2000.

[^Dhooge]:> Dhooge, A., W. Govaerts, Yu. A. Kuznetsov, H. G. E. Meijer and B. Sautois. "New features of the software MatCont for bifurcation analysis of dynamical systems." Mathematical and Computer Modelling of Dynamical Systems 14, no. 2 (2008): 147–75.

[^DeWitte]:> De Witte, V., F. Della Rossa, W. Govaerts and Yu. A. Kuznetsov. "Numerical Periodic Normalization for Codim 2 Bifurcations of Limit Cycles: Computational Formulas, Numerical Implementation, and Examples." SIAM Journal on Applied Dynamical Systems 12, no. 2 (2013): 722–788.

[^KuznetsovMeijerMaps]:> Kuznetsov, Yu. A. and H. G. E. Meijer. "Numerical Bifurcation Analysis of Maps."
