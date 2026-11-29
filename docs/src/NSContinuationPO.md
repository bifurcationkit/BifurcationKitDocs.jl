# Continuation of Neimark-Sacker (NS) bifurcations of periodic orbits

```@contents
Pages = ["NSContinuationPO.md"]
Depth = 2
```

In this page, we explain how to perform continuation of NS points of periodic orbits and detect the associated codim 2 bifurcations.

!!! danger "Large scale problems"
    The continuation of NS bifurcations is not optimized for Shooting Matrix-Free problems (e.g. Monodromy) yet.

### List of detected codim 2 bifurcation points
|Bifurcation|symbol used|Multipliers|
|---|---|---|
| Strong resonance 1:1 bifurcation | R1 | {1,1,1} |
| Strong resonance 1:2 bifurcation | R2 | {1,-1,-1} |
| Strong resonance 1:3 bifurcation | R3 | {1,$e^{\pm 2i\pi/3}$} |
| Strong resonance 1:4 bifurcation | R4 | {1,$e^{\pm i\pi/2}$} |
| Fold / Neimark-Sacker | foldNS | {1,1,$e^{\pm i\alpha}$} |
| Double Niemark-Sacker | nsns | {$e^{\pm i\alpha}$, $e^{\pm i\beta}$} |
| Chenciner | ch | {1,$e^{\pm i\alpha}$} |

In a nutshell, all you have to do (see below) is to call `continuation(br, ind_bif, lens2)` to continue the bifurcation point stored in `br.specialpoint[ind_bif]` and set proper options.

## Neimark-Sacker continuation

The continuation of Neimark-Sacker bifurcation points is based on a **Minimally Augmented**[^Govaerts] formulation which is an efficient way to detect singularities (see [Fold / Hopf Continuation](@ref)). All the methods (see [Periodic orbits computation](@ref)), except the Trapezoid one, for computing periodic orbits are compatible with this algorithm. In particular, you can perform these computations in large dimensions.

### Detection of codim 2 bifurcation points

You can detect the following codim 2 bifurcation points by using the keyword argument `detect_codim2_bifurcation>0` in the method `continuation` 

- the detection of Chenciner bifurcation is done by computating the NS normal form.
- the detection of R1 is performed using the test function $\psi_{R1}(p) = \omega$ where $\omega$ is the Neimark-Sacker frequency.
- the detection of R2 is performed using the test function $\psi_{R2}(p) = 1+\cos\omega$.
- the detection of R3 is performed using the test function $\psi_{R3}(p) = 1+2\cos\omega$.
- the detection of R4 is performed using the test function $\psi_{R4}(p) = \cos\omega$.
- the detection the other above bifurcation points is done by monitoring the number of eigenvalues $\lambda$ such that $\Re\lambda > \min\limits_{\nu\in\Sigma(dF)}|\Re\nu|$ and $\Im\lambda > \epsilon$ where $\epsilon$ is the Newton tolerance. Activated by passing `detect_codim2_bifurcation>0` and `detect_bifurcation >0` to trigger the computation of the Floquet exponents.

## Setting the jacobian

In order to apply the newton algorithm to the NS functional, one needs to invert the jacobian. This is not completely trivial as one must compute this jacobian and then invert it. You can select the following jacobians for your computations (see below):

- `jacobian_ma = AutoDiff()` [Default]: automatic differentiation is applied to the NS functional and the matrix is then inverted using the provided linear solver. In particular, the jacobian is formed. This is very well suited for small dimensions  (say < 100)
- `jacobian_ma = FiniteDifferences()`: same as `jacobian_ma = AutoDiff()` but the jacobian is computed using finite differences.
- `jacobian_ma = MinAug()`: a specific procedure for evaluating the jacobian and inverting it (without forming the jacobian!) is used. This is well suited for large dimensions and for matrix-free version.
- `jacobian_ma = MinAugMatrixBased()` the jacobian matrix is evaluated using analytical formula. This is faster than `AutoDiff()`.

## NS points continuation

To compute the codim 2 curve of NS points of periodic orbits, one can call [`continuation`](@ref) with the following options

```@docs
 continuation(br::BifurcationKit.AbstractBranchResult, ind_bif::Int64,
	lens2::AllOpticTypes, options_cont::ContinuationPar = br.contparams ;
	detect_codim2_bifurcation::Int = 0,
	update_minaug_every_step = 1,
	kwargs...) where {Tkind <: PeriodicOrbitCont, Tprob <: Union{PeriodicOrbitFunctionalColl, PeriodicOrbitFunctionalSh}}
```

where `br` is a branch of periodic orbits and the options are as above except that we have an additional parameter axis `lens2` which is used to locate the bifurcation points.

## Algorithmic details

The continuation of NS points is based on the formulation

$$G(u,p,\omega) = (F_{po}(u,p,\omega), \Re\sigma(u,p,\omega), \Im\sigma(u,p,\omega))\in\mathbb R^{n+2}\quad\quad (\mathcal F_{ns})$$

where $F_{po}$ is the functional for locating periodic orbits and the test function $\sigma$ is solution of

$$\left[\begin{array}{cc}
N(u,p,\omega) & a \\
b^{\top} & 0
\end{array}\right]\left[\begin{array}{c}
v \\
\sigma(u,\omega,p)
\end{array}\right]=\left[\begin{array}{c}
0_{n} \\
1
\end{array}\right].$$

The jacobian of the NS functional to use for the Newton algorithm

$$\left[\begin{array}{ccc}
\partial_{u}F_{po} & \partial_pF_{po} & 0 \\
\partial_u\sigma_r & \partial_p\sigma_r & \partial_\omega\sigma_r\\
\partial_u\sigma_i & \partial_p\sigma_i & \partial_\omega\sigma_i
\end{array}\right].$$

### Shooting
In the case of Multiple Standard Shooting, the matrix $N$ is based on the monodromy $M(x_i,T_i)$

$$N:=\left(\begin{array}{cccccc}
{M_1} & -I & {0} & {\cdots} & 0 \\
0 & {M_2} & -I & {\cdots} & {0} \\
{\vdots} &  & {\ddots} & {\ddots} & {\vdots} \\
{0} & {\cdots} & {\cdots} & {\ddots} & -I \\
e^{i\omega}I & {\cdots} & {\cdots} & 0 & {M_{m}} \\
\end{array}\right).$$

### Orthogonal collocation

In the case of orthogonal collocation, the matrix $N$ is the jacobian of the periodic orbit functional stripped of the phase condition ($m=2$):

$$\left(\begin{array}{lllllll}
H_{0,0}^0 & H_{0,1}^0 & H_{1,0}^0 & & & & \\
H_{0,0}^1 & H_{0,1}^1 & H_{1,0}^1 & & & & \\
& & H_{1,0}^0 & H_{1,1}^0 & H_{2,0}^0 & & \\
& & H_{1,0}^1 & H_{1,1}^1 & H_{2,0}^1 & & \\
& & & & H_{2,0}^0 & H_{2,1}^0 & H_{3,0}^0 \\
& & & & H_{2,0}^1 & H_{2,1}^1 & H_{3,0}^1 \\
& & & & & & \\
I & & & & & & e^{i\omega}I
\end{array}\right)$$

## See also

- [Strong resonance 1:1 point (R1)](@ref)
- [Strong resonance 1:2 point (R2)](@ref)
- [Strong resonance 1:3 point (R3)](@ref)
- [Strong resonance 1:4 point (R4)](@ref)
- [Fold-Neimark-Sacker point (FoldNS)](@ref)
- [Double Neimark-Sacker point (NS-NS)](@ref)
- [Chenciner point (CH)](@ref)
- [Period-Doubling / Neimark-Sacker point (PD-NS)](@ref)

## References

[^Govaerts]:> Govaerts, Willy J. F. Numerical Methods for Bifurcations of Dynamical Equilibria. Philadelphia, Pa: Society for Industrial and Applied Mathematics, 2000.