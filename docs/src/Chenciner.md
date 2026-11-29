# Chenciner point (CH)

```@contents
Pages = ["Chenciner.md"]
Depth = 2
```

!!! warning
    Work in progress

At a Chenciner bifurcation of a periodic orbit $\gamma$ (with period $T$) for parameter value $p_0$ for the Cauchy problem

$$\frac{du}{dt}=F(u,p),\tag{E}$$

the eigenvalues (Floquet coefficients) of the monodromy operator $\mathcal M=Y(T)$ solution to

$$\frac{dY}{dt}=A(t)Y(t), Y(0)=I_n$$

contain a pair of complex conjugate eigenvalues $e^{\pm i\alpha}$ on the unit circle, with $\alpha\in(0,\pi)$ (away from the strong resonances), in addition to the trivial multiplier, and the first Lyapunov coefficient $l_1$ of the Neimark-Sacker normal form vanishes. The multipliers of the periodic orbit are thus $\{1,e^{\pm i\alpha}\}$. A Chenciner point is a degenerate Neimark-Sacker point: its unfolding describes the transition between the supercritical and subcritical cases and involves a saddle-node of invariant tori.

## Detection

Chenciner points of periodic orbits are detected during the two-parameter continuation of Neimark-Sacker points, see [Continuation of Neimark-Sacker (NS) bifurcations of periodic orbits](@ref). The detection is performed by computing the Neimark-Sacker normal form and monitoring the vanishing of its first Lyapunov coefficient $l_1$. The symbol used for this bifurcation is `:ch`.

## Which method to use?

The detection of Chenciner points is available for periodic orbits computed by orthogonal collocation and by the shooting method. You can obtain the bifurcation point using

```julia
ch = get_normal_form(br, ind)
```

where `br` is the result of the continuation of Neimark-Sacker points of periodic orbits and `ind` is the index of the Chenciner point on the branch `br`.

!!! note "Branch switching"
    Automatic branch switching (`continuation(br, ind)`) is **not available** from a Chenciner point.

## Normal form based on Poincaré return map

Given a transversal section $\Sigma$ to $\gamma$ at $\gamma(0)$, the Poincaré return map $\mathcal P$ associates to each point $x\in\Sigma$ close to $\gamma(0)$ the first point $\mathcal P(x,p)\in\Sigma$ where the orbit of (E) with initial condition $x$ intersects again $\Sigma$. In a complex coordinate $z$, its normal form reads

$$z_{n+1} = e^{i\theta} z_n\left(1 + d(\mu)\,|z_n|^2 + e\,|z_n|^4 + O(|z_n|^6)\right)$$

where $\mu$ denotes the parameters and $d(\mu),e\in\mathbb C$. At the Chenciner point, the first Lyapunov coefficient vanishes, that is $\Re(d(0))=0$, while the nondegeneracy condition is $\Re(e(0))\neq0$. In terms of the amplitude $\rho=|z|$, the normal form becomes

$$\rho_{n+1} = \rho_n\left(1 + \Re(d(\mu))\,\rho_n^2 + \Re(e)\,\rho_n^4 + \cdots\right).$$

## Normal form based on Iooss method

The three-dimensional critical center manifold of the periodic orbit at a Chenciner point can be parameterized by $(\tau,\xi)$ with $\tau\in[0,T]$ and $\xi\in\mathbb C$. Following [^DeWitte], the periodic normal form reads

$$\left\{\begin{aligned}
\frac{d\tau}{dt} &= 1 + \alpha_1|\xi|^2 + \alpha_2|\xi|^4, \\
\frac{d\xi}{dt} &= i\omega\xi + ic\,\xi|\xi|^2 + e\,\xi|\xi|^4,
\end{aligned}\right.$$

where $\omega=\theta/T$ with $\theta\neq 2\pi/j$, $j=1,\dots,6$, $\alpha_1,\alpha_2,c\in\mathbb R$ and $e\in\mathbb C$. The cubic term is purely imaginary because the first Lyapunov coefficient vanishes at a Chenciner point. The second Lyapunov coefficient is $L_2(0)=\Re(e)$; the nondegeneracy condition is $\Re(e)\neq0$, and its sign determines whether the critical cycle is stable ($\Re(e)<0$) or unstable ($\Re(e)>0$). The $T$-shift along the orbits of this system approximates the restricted Poincaré map. Dividing the $\xi$ equation by the $\tau$ equation gives the equivalent normal form

$$\frac{d\xi}{d\tau} = i\omega\xi + i(c-\alpha_1\omega)\xi|\xi|^2 + \left(e - i(\alpha_1 c - \alpha_1^2\omega + \alpha_2\omega)\right)\xi|\xi|^4 + \cdots.$$

The computation of these coefficients is **not yet implemented** in `BifurcationKit`.

## See also

- [Continuation of Neimark-Sacker (NS) bifurcations of periodic orbits](@ref)
- [Neimark-Sacker point](@ref)
- [Strong resonance 1:1 point (R1)](@ref)
- [Double Neimark-Sacker point (NS-NS)](@ref)
- [🟠 Steinmetz-Larter model](@ref steinmetz)

## References

[^Kuznetsov]:> Kuznetsov, Yu. A. "Elements of Applied Bifurcation Theory," 3rd ed. Springer, 2023.

[^KuznetsovMeijer2005]:> Kuznetsov, Yu. A. and H. G. E. Meijer. "Numerical Normal Forms for Codim 2 Bifurcations of Fixed Points with at Most Two Critical Eigenvalues." SIAM Journal on Scientific Computing 26, no. 6 (2005): 1932–54.

[^Govaerts2007]:> Govaerts, W., Yu. A. Kuznetsov and R. Khoshsiar Ghaziani. "Numerical Methods for Two-Parameter Local Bifurcation Analysis of Maps." SIAM Journal on Scientific Computing 29, no. 6 (2007): 2644–67.

[^DeWitte]:> De Witte, V., F. Della Rossa, W. Govaerts and Yu. A. Kuznetsov. "Numerical Periodic Normalization for Codim 2 Bifurcations of Limit Cycles: Computational Formulas, Numerical Implementation, and Examples." SIAM Journal on Applied Dynamical Systems 12, no. 2 (2013): 722–788.

[^Dhooge]:> Dhooge, A., W. Govaerts, Yu. A. Kuznetsov, H. G. E. Meijer and B. Sautois. "New features of the software MatCont for bifurcation analysis of dynamical systems." Mathematical and Computer Modelling of Dynamical Systems 14, no. 2 (2008): 147–75.

[^KuznetsovMeijerMaps]:> Kuznetsov, Yu. A. and H. G. E. Meijer. "Numerical Bifurcation Analysis of Maps."
