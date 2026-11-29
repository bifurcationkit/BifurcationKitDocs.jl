# Periodic orbits based on orthogonal collocation

```@contents
Pages = ["periodicOrbitCollocation.md"]
Depth = 3
```

We compute `Ntst` time slices of a periodic orbit using orthogonal collocation. This is implemented in the structure `Collocation`.

!!! tip "Large scale"
    The current implementation is optimized for ODE and for large scale problems for which the jacobian is sparse.

!!! tip "small scale"
    The current implementation is very optimized for ODE, see inplace `BifurcationProblem` and `COPBLS()`.

The general method is very well exposed in [^Dankowicz],[^Doedel] and we adopt the notations of [^Dankowicz]. However our implementation is based on [^Doedel] because it is more economical (less equations) when it enforces the continuity of the solution.

We look for periodic orbits as solutions $(x(0), T)$ of

$$\dot x = T\cdot F(x),\ x(0)=x(1)\in\mathbb R^n.$$

We focus on the differential equality and consider a partition of the time domain

$$0=\tau_{1}<\cdots<\tau_{j}<\cdots<\tau_{N_{tst}+1}=1$$

where the points are referred to as **mesh points**. On each mesh interval $[\tau_j,\tau_{j+1}]$ for $j=1,\cdots,N_{tst}$, we define the affine transformation

$$\tau=\tau^{(j)}(\sigma):=\tau_{j}+\frac{(1+\sigma)}{2}\left(\tau_{j+1}-\tau_{j}\right), \sigma \in[-1,1].$$

The functions $x^{(j)}$ defined on $[-1,1]$ by $x^{(j)}(\sigma) \equiv x(\tau_j(\sigma))$ satisfies the following equation on $[-1,1]$:

$$\dot x^{(j)} = T\frac{\tau_{j+1}-\tau_j}{2}\cdot F(x^{(j)})\tag{$E_j$}$$

with the continuity equation $x^{(j+1)}(-1) = x^{(j)}(1)$.

We now aim at  solving $(E_j)$ by using an approximation with a polynomial of degree $m$. Following [^Dankowicz], we define a (uniform) partition:

$$-1=\sigma_{1}<\cdots<\sigma_{i}<\cdots<\sigma_{m+1}=1.$$

The points $\tau_{i,j} = \tau^{(i)}(\sigma_j)$ are called the **base points**: they serve as collocation points.

The associated $m+1$ Lagrange polynomials of degree $m$ are:

$$\mathcal{L}_{i}(\sigma):=\prod_{k=1, k \neq i}^{m+1} \frac{\sigma-\sigma_{k}}{\sigma_{i}-\sigma_{k}}, i=1, \ldots, m+1.$$

We then introduce the approximation $p_j$ of $x^{(j)}$:

$$\mathcal p_j(\sigma)\equiv \sum\limits_{k=1}^{m+1}\mathcal L_k(\sigma)x_{j,k}$$

and the problem to be solved at the **collocation nodes** $z_l$, $l=1,\cdots,m$:

$$\forall 1\leq l\leq m,\quad 1\leq j\leq N_{tst},\quad \dot p_j(z_l) = T\frac{\tau_{j+1}-\tau_j}{2}\cdot F(p_j(z_l))\tag{$E_j^2$}.$$

The **nodes** $(z_l)$ are associated with a Gauss–Legendre quadrature.

In order to have a unique solution, we need to remove the phase freedom. This is done by imposing a *phase* condition.

> We have $p_j(\sigma_k) = x_{j, k}$

### Number of unknowns

Putting the period unknown aside, we have to find the $x_{j,k}$ which gives $n\times N_{tst}\times (m+1)$ unknowns. 

The equations $E_j^2$ provides $n\times N_{tst}\times m$ plus the $(N_{tst}-1)\times n$ equations for the continuity equations. This makes a total of $(N_{tst}-1)\times m\times n+n\times N_{tst}\times m = n[N_{tst}(m+1)-1]$ equations to which we add the $n$ equations for the periodic boundary condition. In total, we have

$$n\times N_{tst}\times (m+1)$$

equations which matches the number of unknowns.

### Phase condition

To ensure uniqueness of the solution to the functional, we use the following phase condition

$$\frac{1}{T} \int_{0}^{T}\left\langle x(s), \dot x_0(s)\right\rangle d s =0$$

> During continuation at step $k$, we use $\frac{1}{T} \int_{0}^{T}\left\langle x(s), \dot x_{k-1}(s)\right\rangle d s$

## Precision of the scheme

It is known that the error between the true periodic orbit $\gamma^*$ and the approximated one $\gamma$ scales as

$$\sup\limits_i\|\gamma^*(t_i) - \gamma(t_i) \| = O(h^{2m+1}).$$

## Discretization of the BVP and jacobian

We only focus on the differential part. Summing up, we obtained the following equations for the $x_{j,l}\in\mathbb R^n$:

$$\sum\limits_{k=1}^{m+1}\mathcal L_k'(z_l)x_{j,k} = F\left(\sum\limits_{k=1}^{m+1}\mathcal L_k(z_l)x_{j,k}\right)$$

The jacobian in the case $m=2$ is given by: 

$$\begin{array}{llllllll}
x_{0,0} & x_{0,1} & x_{1,0} & x_{1,1} & x_{2,0} & x_{2,1} & x_{3,0} &\quad \mathbf{T}
\end{array}
\\
\left(\begin{array}{llllllll}
H_{0,0}^0 & H_{0,1}^0 & H_{1,0}^0 & & & & & * \\
H_{0,0}^1 & H_{0,1}^1 & H_{1,0}^1 & & & & & * \\
& & H_{1,0}^0 & H_{1,1}^0 & H_{2,0}^0 & & & * \\
& & H_{1,0}^1 & H_{1,1}^1 & H_{2,0}^1 & & & * \\
& & & & H_{2,0}^0 & H_{2,1}^0 & H_{3,0}^0 & * \\
& & & & H_{2,0}^1 & H_{2,1}^1 & H_{3,0}^1 & * \\
& & & & & & & * \\
-I & & & & & & I & * \\
* & * & * & * & * & * & * & *
\end{array}\right)$$


where

$$H_{k,l}^{l_2} = \mathcal L'_{l_2,l}\cdot I_n - T\frac{\tau_{j+1}-\tau_j}{2}\cdot\mathcal L_{l_2,l}\cdot dF\left(x_{k,l}\right)\in\mathbb R^n.$$

## Interpolation

```@docs
BifurcationKit.POSolution
```

## Mesh adaptation

The goal of this method[^Russell] is to adapt the mesh $\tau_i$ in order to minimize the error. It is particularly helpful near homoclinic solutions where the period diverges. It can also be useful in order to use a smaller $N_{tst}$.

Mesh adaptation is activated by setting `meshadapt = true`:

```julia
po_method = Collocation(Ntst, m; meshadapt = true)
```

During continuation, the mesh $\tau_i$ is then automatically redistributed along the orbit: the numbers `Ntst` (of mesh points) and `Ntst × m` (of collocation nodes) are kept constant but their location concentrates where the solution varies the most (sharp transitions, relaxation oscillations, large period...). This often allows to decrease `Ntst` drastically.

### When is the mesh updated?

The adaptation is performed during `continuation` **after a successful Newton convergence** (and not during bisection), every `update_section_every_step` steps (the same parameter as the one controlling the update of the phase condition). If the adaptation fails, the continuation stops. The following parameters control the adaptation:

- `meshadapt = true` activates the adaptation (`false` by default).
- `verbose_mesh_adapt = true` prints information about the new mesh and the monitor function.
- `K = 100` bounds the ratio of the time steps $h_i = T(\tau_{i+1}-\tau_i)$ (see below), the new mesh satisfies $\max_i h_i / \min_i h_i \le K$.

### Error estimate and monitor function

Let $p$ denote the piecewise polynomial approximation of degree $m$ of the orbit and $t_i = T\tau_i$ the (time) mesh points. Since $p^{(m+1)} = 0$, the $(m+1)$-th derivative of the true solution is estimated from the jumps of $p^{(m)}$ across mesh points[^Ascher]. In practice, $p^{(m)}$ is evaluated at the midpoints $v_{i-\frac12} := p^{(m)}\left(\frac{t_{i}+t_{i+1}}{2}\right)$ and a function $s^{(m+1)}$ is built from the differences of these values as in (2.13) of [^Russell]. The **monitor function** is then defined by $\phi_i := s_i^{1/(m+1)}$; if $\max_i \phi_i < 10^{-7}$, no adaptation is performed. To avoid too abrupt variations of the mesh, the monitor function is clamped as $\phi_i \mapsto \max(\phi_i, \max_j\phi_j/K)$ which enforces the bound on $\max_i h_i / \min_i h_i$.

### Equipartition of the mesh

The new mesh is computed by equipartition of the integral of the monitor function[^Ascher]:

$$\int_{0}^{\tilde t_i}\phi(s)\, ds = \frac{i-1}{N_{tst}}\underbrace{\int_{0}^{T}\phi(s)\, ds}_{=\;\theta},\quad i=2,\cdots,N_{tst},$$

with $\tilde t_1=0$, $\tilde t_{N_{tst}+1}=T$. Because $\phi$ is piecewise constant on the intervals, the primitive $\theta$ is piecewise linear and the equipartition is obtained analytically. The new (fraction of period) mesh is then $\tilde\tau_i := \tilde t_i / T$.

After a successful adaptation:

- the solution and the tangent are re-interpolated onto the new mesh and the predictor is updated;
- `getmesh(coll)` is modified in place. The mesh used to compute a given solution is stored along with it on the branch (see `POSavedSolutionAndState`) so that it can be restored, e.g. when starting a new branch from a bifurcation point.

## Encoding of the functional

The functional is encoded in the composite type [`Collocation`](@ref). See the link for more information, in particular on how to access the underlying functional, its jacobian...

## Jacobians

We provide many different jacobians to take advantage of the problem or the dimensionality. These jacobians are available through the argument `jacobian` in the constructor of `Collocation`. For example, you can pass `jacobian  = FullSparse()`. Note that all the internal linear solvers and jacobians are set up automatically so you don't need to do anything. However, for the sake of explanation, we detail how this works.	

1. `DenseAnalytical()`
The jacobian is computed with an analytical formula, it works for dense matrices. This is the default algorithm.
2. `DenseAnalyticalInplace()`
Same as 1. but caches more information to limit allocations. (Meant to become the default jacobian in the future).
3. `AutoDiffDense()`
The jacobian is computed with automatic differentiation, it works for dense matrices. Can be used for debugging.
4. `FullSparse()`
The jacobian is computed with an analytical formula, it works for sparse matrices.
5. `FullSparseInplace()`
The sparse jacobian is computed in place, limiting memory allocations, with an analytical formula when the sparsity of the jacobian of the vector field is constant. This is much faster than `FullSparse()`.

## Linear solvers

When the jacobian is dense and dimension is small ~O(10), you should use condensation of parameters `COPBLS` for performance.

1. `DefaultLS()` can be used for most jacobians
2. `COPLS()` or `COPBLS()` which is the method of **condensation of parameters** (COP) implemented in Auto-07p [^Govaerts]. For this to be most efficient, the vector field must be written in non-allocating form. In this case, this is almost 10x faster than using `DefaultLS()` for low dimensional ODEs (say dim = O(10)). The performances are closing on to that of Auto-07p. This is optimized for the ODE case.
3. You can use bordered linear solvers in large dimensions to take advantage of the specific shape of the jacobian. See also Trapezoid method for additional information.


## Floquet multipliers computation

We provide three methods to compute the Floquet coefficients.

1. The algorithm (Default) `FloquetColl` is based on the method of condensation of parameters (COP) described in [^Doedel]. It is the fastest method. It can also be used for sparse jacobians.
2. The algorithm `FloquetCollGEV` is a simplified version of the procedure described in [^Fairgrieve]. It boils down to solving a large generalized eigenvalue problem. There is clearly room for improvements here but this can be used to check the results of the previous method.  Note that you can select the eigensolver so that the GEV problem is solved efficiently, like using SI coupled with an iterative method.

These methods allow to detect bifurcations of periodic orbits. It seems to work reasonably well for the tutorials considered here. However they may be imprecise[^Lust].

3. The state of the art method is based on a Periodic Schur decomposition. It is available through the package [PeriodicSchurBifurcationKit.jl](https://github.com/bifurcationkit/PeriodicSchurBifurcationKit.jl). For more information, have a look at `FloquetPQZ`.


## Computation with `newton`

```@docs
newton(prob::Collocation, orbitguess, options::NewtonPar; kwargs...)
```

We provide a simplified call to `newton` to locate the periodic orbits. `newton` will look for `prob.jacobian` in order to select the requested way to compute the jacobian.

The docs for this specific `newton` are located at [`newton`](@ref).

## Continuation

We refer to [`continuation`](@ref) for more information regarding the arguments. `continuation` will look for `prob.jacobian` in order to select the requested way to compute the jacobian.

## Examples of optimized use

We show in this part how to optimize the use of collocation for small systems. We consider a small dynamical system which has a Hopf bifurcation and we compute the branch of periodic orbits from the Hopf bifurcation.

The basic code is as follows (see Tutorials).

```@example OptimColl
using BifurcationKit, BenchmarkTools

@inbounds function auto_cat!(dz, z, p, t = 0)
    (;κ, μ, σ, δ) = p
    a,b,c = z
    ab2 = a*b^2
    dz[1] = μ *(κ+c) - ab2 - a
    dz[2] = (ab2 + a - b)/σ
    dz[3] = (b-c)/δ
    dz
end

prob = ODEBifProblem(auto_cat!, [1.,0,1], (κ = 65., μ = 0.01, σ = 5e-3, δ = 2e-2 ) , (@optic _.μ);
        record_from_solution = (x, p; k...) -> (E = x[1], x = x[2], u = x[3]),
        )

opts_br = ContinuationPar(p_min = -0.0, p_max = .19, ds = 0.04, dsmax = 0.1, n_inversion = 8, detect_bifurcation = 3, max_bisection_steps = 25, nev = 3)
br = continuation(prob, PALC(tangent=Bordered()), opts_br; plot = false, normC = norminf, bothside = Val(true))
```

```@example OptimColl
# collocation method to discretize the periodic orbit
po_method = Collocation(80, 4,
                jacobian = BifurcationKit.DenseAnalyticalInplace(),
                );

opts_po_cont = ContinuationPar(dsmax = 0.03, 
                            ds= -0.001, 
                            dsmin = 1e-4,
                            p_max = 0.8, 
                            p_min=-5., 
                            max_steps = 280,


                            newton_options = NewtonPar(tol = 1e-9,  max_iterations = 4), 
                            tol_stability = 1e-3, 
                            detect_bifurcation = 3,
                            plot_every_step = 20,
                            detect_fold = false,
                            n_inversion = 6)

br_po = @benchmark continuation(
    br, 3, opts_po_cont,
    po_method,
    alg = PALC(),
    δp = 0.001,
    normC = norminf,
    # under-optimized Floquet computation. ~Slow but general.
    eigsolver = BifurcationKit.FloquetColl(small_n = false),
    )
```

The slow running time comes from `\` used to invert the collocation jacobian. 

### Inplace jacobian

The first optimization is to pass an inplace jacobian of the vector field. Right now, `ForwardDiff.jl` provides this in `BifurcationProblem` but it is not very optimized.

```@example OptimColl
@inbounds function auto_cat_jac!(J, z, p, t = 0)
    (;κ, μ, σ, δ) = p
    a,b,c = z
    ab = 2*a*b
    J[1,1] = -1-(b^2)
    J[1,2] = -ab
    J[1,3] = μ
    J[2,1] = (1+b^2) / σ
    J[2,2] = (-1+ab) / σ
    # J[2,3] = 0
    # J[3,1] = 0
    J[3,2] = 1 / δ 
    J[3,3] = -1 / δ
    J
end

prob = ODEBifProblem(auto_cat!, [1.,0,1], (κ = 65., μ = 0.01, σ = 5e-3, δ = 2e-2 ) , (@optic _.μ);
        record_from_solution = (x, p; k...) -> (E = x[1], x = x[2], u = x[3]),
        J! = auto_cat_jac!,
        )

br = continuation(prob, PALC(tangent=Bordered()), opts_br; plot = false, normC = norminf, bothside = Val(true))

br_po = @benchmark continuation(
    br, 3, opts_po_cont,
    po_method,
    alg = PALC(),
    δp = 0.001,
    normC = norminf,
    # under-optimized Floquet computation. ~Slow but general.
    eigsolver = BifurcationKit.FloquetColl(small_n = false),
    )
```

This is not a large gain.

### Optimized linear solver

The next optimization is to used the specific linear solver based on condensation of parameters:

```@example OptimColl
br_po = @benchmark continuation(
    br, 3, opts_po_cont,
    po_method,
    alg = PALC(),
    δp = 0.001,
    linear_algo = BifurcationKit.COPBLS(),
    eigsolver = BifurcationKit.FloquetColl(small_n = false),
    normC = norminf,
    )
```

This is massive gain, almost 10x faster!

### Optimized Floquet computation

```@example OptimColl
br_po = @benchmark continuation(
    br, 3, opts_po_cont,
    po_method,
    alg = PALC(),
    δp = 0.001,
    # verbosity = 3,
    linear_algo = BifurcationKit.COPBLS(),
    eigsolver = BifurcationKit.FloquetColl(small_n = true),
    normC = norminf,
    )
```

This is massive gain (typically from `4.6s` to `180ms` on Apple M2), almost 4x faster, overall 40x faster than basic version. The allocations are quite minimal.

## References

[^Dankowicz]:> Dankowicz, Harry, and Frank Schilder. Recipes for Continuation. Computational Science and Engineering Series. Philadelphia: Society for Industrial and Applied Mathematics, 2013.

[^Doedel]:> Doedel, Eusebius, Herbert B. Keller, and Jean Pierre Kernevez. “NUMERICAL ANALYSIS AND CONTROL OF BIFURCATION PROBLEMS (II): BIFURCATION IN INFINITE DIMENSIONS.” International Journal of Bifurcation and Chaos 01, no. 04 (December 1991): 745–72.

[^Fairgrieve]:> Fairgrieve, Thomas F., and Allan D. Jepson. “O. K. Floquet Multipliers.” SIAM Journal on Numerical Analysis 28, no. 5 (October 1991): 1446–62. https://doi.org/10.1137/0728075.

[^Russell]:> Russell, R. D., and J. Christiansen. “Adaptive Mesh Selection Strategies for Solving Boundary Value Problems.” SIAM Journal on Numerical Analysis 15, no. 1 (February 1978): 59–80. https://doi.org/10.1137/0715004.

[^Ascher]:> Ascher, Uri M., Robert M. M. Mattheij, and Robert D. Russell. Numerical Solution of Boundary Value Problems for Ordinary Differential Equations. Society for Industrial and Applied Mathematics, 1995. https://doi.org/10.1137/1.9781611971231.

[^Lust]:> Lust, Kurt. “Improved Numerical Floquet Multipliers.” International Journal of Bifurcation and Chaos 11, no. 09 (September 2001): 2389–2410. https://doi.org/10.1142/S0218127401003486.

[^Govaerts]:> Govaerts, Willy, Yuri A. Kuznetsov, and Annick Dhooge. “Auto94p.” SIAM Journal on Scientific Computing 27, no. 1 (January 1, 2005): 231–52. https://doi.org/10.1137/030600746.
