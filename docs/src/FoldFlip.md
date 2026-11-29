# Fold-Flip point (FoldFlip)

```@contents
Pages = ["FoldFlip.md"]
Depth = 2
```

!!! warning
    Work in progress

At a fold / flip (FoldFlip, also denoted foldPD) bifurcation of a periodic orbit $\gamma$ (with period $T$) for parameter value $p_0$ for the Cauchy problem

$$\frac{du}{dt}=F(u,p),\tag{E}$$

the eigenvalues (Floquet coefficients) of the monodromy operator $\mathcal M=Y(T)$ solution to

$$\frac{dY}{dt}=A(t)Y(t), Y(0)=I_n$$

contain the double eigenvalue $\mu=1$ and the simple eigenvalue $\mu=-1$. The multipliers of the periodic orbit are thus $\{1,1,-1\}$ (the first $1$ is the trivial multiplier of any periodic orbit).

## Detection

FoldFlip points of periodic orbits are detected during the two-parameter continuation of Fold points and of Period-doubling points, see [Continuation of Fold of periodic orbits](@ref fold-po) and [Continuation of Period-doubling (PD) bifurcations of periodic orbits](@ref).

## Which method to use?

- For periodic orbits based on orthogonal collocation, the computation of the normal form coefficients of a FoldFlip point is **not yet implemented**.
- For periodic orbits based on the shooting method, the FoldFlip normal form is available, computed from the Poincaré return map (see below).
- For periodic orbits based on Trapezoidal rule, the computation of the normal form is **not yet implemented**.

You can call

```julia
ffpo = get_normal_form(br, ind)
```

which returns a point of type `FoldPDPO` from which you can access `ffpo.po`, `ffpo.T`, `ffpo.params`, `ffpo.ζ` and `ffpo.ζ★`. For collocation, the field `ffpo.nf` is `nothing` until the coefficients are implemented.

!!! note "Branch switching"
    Automatic branch switching (`continuation(br, ind)`) is **not available** from a FoldFlip point.

## Normal form based on Poincaré return map

The Poincaré return map has the multipliers $+1$ and $-1$. Its hypernormal form reads

$$\begin{pmatrix} x \\ y \end{pmatrix} \mapsto
\begin{pmatrix}
\mu_1+(1+\mu_2)x + \tfrac12 a_0\,x^2 + \tfrac12 b_0\,y^2 + \tfrac16 c_0\,x^3 + \tfrac12 d_0\,x y^2 + \cdots \\
-y + x y + \cdots
\end{pmatrix}$$

with the nondegeneracy conditions $a_0\neq0$ and $b_0\neq0$.
The coefficient

$$\frac{b_0 c_0}{3}-a_0\left(\frac{a_0 b_0}{2}+3 b_0+d_0\right)$$

determines the stability of the bifurcating invariant curve of the second iterate.

For a periodic orbit computed with the shooting method, the normal form is computed by applying the above to the Poincaré return map: `get_normal_form(br, ind)` returns a point of type `FoldPDPO` with `ffpo.prm == true`.

## Normal form based on Iooss method

On the three-dimensional center manifold of the periodic orbit, using two real coordinates $(\xi_1,\xi_2)$ transverse to the cycle, the periodic normal form reads

$$\left\{\begin{aligned}
\frac{d\tau}{dt} &= 1 - \xi_1 + \alpha_{20}\xi_1^2 + \alpha_{02}\xi_2^2 + \cdots, \\
\frac{d\xi_1}{dt} &= a_{20}\xi_1^2 + a_{02}\xi_2^2 + \cdots, \\
\frac{d\xi_2}{dt} &= b_{11}\xi_1\xi_2 + \cdots,
\end{aligned}\right.$$

where $\tau\in[0,2T]$ and all the coefficients are real. The nondegeneracy conditions are $a_{20}\neq0$ and $b_{11}\neq0$.

## See also

- [Continuation of Fold of periodic orbits](@ref fold-po)
- [Continuation of Period-doubling (PD) bifurcations of periodic orbits](@ref)

## References

[^Kuznetsov]:> Kuznetsov, Yu. A. "Elements of Applied Bifurcation Theory," 3rd ed. Springer, 2023.

[^Govaerts]:> Govaerts, W. "Numerical Methods for Bifurcations of Dynamical Equilibria." SIAM, 2000.

[^Dhooge]:> Dhooge, A., W. Govaerts, Yu. A. Kuznetsov, H. G. E. Meijer and B. Sautois. "New features of the software MatCont for bifurcation analysis of dynamical systems." Mathematical and Computer Modelling of Dynamical Systems 14, no. 2 (2008): 147–75.
