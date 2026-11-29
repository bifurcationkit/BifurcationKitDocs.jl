# Double Neimark-Sacker point (NS-NS)

```@contents
Pages = ["NSNS.md"]
Depth = 2
```

!!! warning
    Work in progress

At a double Neimark-Sacker (NS-NS) bifurcation of a periodic orbit $\gamma$ (with period $T$) for parameter value $p_0$ for the Cauchy problem

$$\frac{du}{dt}=F(u,p),\tag{E}$$

the eigenvalues (Floquet coefficients) of the monodromy operator $\mathcal M=Y(T)$ solution to

$$\frac{dY}{dt}=A(t)Y(t), Y(0)=I_n$$

contain two pairs of complex conjugate eigenvalues $e^{\pm i\alpha}$ and $e^{\pm i\beta}$ on the unit circle, with $\alpha,\beta\in(0,\pi)$. Together with the trivial multiplier, the multipliers of the periodic orbit are thus $\{1,e^{\pm i\alpha},e^{\pm i\beta}\}$.

## Detection

NS-NS points of periodic orbits are detected during the two-parameter continuation of Neimark-Sacker points, see [Continuation of Neimark-Sacker (NS) bifurcations of periodic orbits](@ref).

## Which method to use?

The computation of the normal form coefficients of an NS-NS point is **not yet implemented** in `BifurcationKit`, for any of the periodic orbit methods. However, you can call

```julia
nsnspo = get_normal_form(br, ind)
```

which returns a point of type `NSNSPO` from which you can access `nsnspo.po`, `nsnspo.T`, `nsnspo.params`, `nsnspo.ζ` and `nsnspo.ζ★`; the field `nsnspo.nf` is `nothing` until the coefficients are implemented.

!!! note "Branch switching"
    Automatic branch switching (`continuation(br, ind)`) is **not available** from an NS-NS point.

## Normal form based on Poincaré return map

The Poincaré return map has the multipliers $e^{\pm i\theta_1}$ and $e^{\pm i\theta_2}$. In complex coordinates $(z_1,z_2)$, its normal form (an amplitude map) reads

$$\left\{\begin{aligned}
z_1' &= e^{i\theta_1} z_1\left(1 + a_{11}|z_1|^2 + a_{12}|z_2|^2\right) + \cdots, \\
z_2' &= e^{i\theta_2} z_2\left(1 + a_{21}|z_1|^2 + a_{22}|z_2|^2\right) + \cdots,
\end{aligned}\right.$$

where the coefficients $a_{ij}$ are complex. The nondegeneracy conditions are $\Re(a_{11})\neq0$ and $\Re(a_{22})\neq0$.

## Normal form based on Iooss method

This case is not covered by [^DeWitte]: an NS-NS point has five Floquet multipliers on the unit circle (the trivial multiplier $1$ and the two pairs $e^{\pm i\alpha}$, $e^{\pm i\beta}$), whereas the paper treats cases with no more than three. On the five-dimensional center manifold of the periodic orbit, using two complex coordinates $(\xi_1,\xi_2)$, the periodic normal form reads

$$\left\{\begin{aligned}
\frac{d\tau}{dt} &= 1 + \cdots, \\
\frac{d\xi_1}{dt} &= i\omega_1\xi_1 + \xi_1\left(p_{11}|\xi_1|^2 + p_{12}|\xi_2|^2\right) + \cdots, \\
\frac{d\xi_2}{dt} &= i\omega_2\xi_2 + \xi_2\left(p_{21}|\xi_1|^2 + p_{22}|\xi_2|^2\right) + \cdots,
\end{aligned}\right.$$

where $\tau\in[0,T]$ and the coefficients $p_{ij}$ are complex. The nondegeneracy conditions are $\Re(p_{11})\neq0$ and $\Re(p_{22})\neq0$. The paper does not provide computational formulas for these coefficients, and their computation is **not yet implemented** in `BifurcationKit`.

## See also

- [Continuation of Neimark-Sacker (NS) bifurcations of periodic orbits](@ref)

## References

[^Kuznetsov]:> Kuznetsov, Yu. A. "Elements of Applied Bifurcation Theory," 3rd ed. Springer, 2023.

[^Govaerts]:> Govaerts, W. "Numerical Methods for Bifurcations of Dynamical Equilibria." SIAM, 2000.

[^Dhooge]:> Dhooge, A., W. Govaerts, Yu. A. Kuznetsov, H. G. E. Meijer and B. Sautois. "New features of the software MatCont for bifurcation analysis of dynamical systems." Mathematical and Computer Modelling of Dynamical Systems 14, no. 2 (2008): 147–75.

[^DeWitte]:> De Witte, V., F. Della Rossa, W. Govaerts and Yu. A. Kuznetsov. "Numerical Periodic Normalization for Codim 2 Bifurcations of Limit Cycles: Computational Formulas, Numerical Implementation, and Examples." SIAM Journal on Applied Dynamical Systems 12, no. 2 (2013): 722–788.
