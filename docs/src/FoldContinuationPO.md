# [Continuation of Fold of periodic orbits](@id fold-po)

```@contents
Pages = ["FoldContinuationPO.md"]
Depth = 2
```

In this page, we explain how to perform continuation of Fold points and detect the associated codim 2 bifurcations.

!!! danger "Large scale problems"
    The continuation of Fold bifurcations is not optimized for Shooting Matrix-Free problems (e.g. Monodromy) yet.

### List of detected codim 2 bifurcation points
|Bifurcation|symbol used|Multipliers
|---|---|---|
| Cusp | cusp | {1,1} |
| Strong resonance 1:1 bifurcation | R1 | {1,1,1} |
| Fold / Flip| foldPD | {1,1,-1} |
| Fold / Neimark-Sacker | foldNS | {1,1,$e^{\pm i\alpha }$} |

In a nutshell, all you have to do (see below) is to call `continuation(br, ind_bif, lens2)` to continue the bifurcation point stored in `br.specialpoint[ind_bif]` and set proper options.

## Fold continuation

The continuation of Fold bifurcation points is based on a **Minimally Augmented**[^Govaerts] formulation which is an efficient way to detect singularities (see [Fold / Hopf Continuation](@ref)). All the methods (see [Periodic orbits computation](@ref)) for computing periodic orbits are compatible with this algorithm. In particular, you can perform these computations in large dimensions.

### Detection of codim 2 bifurcation points

You can detect the following codim 2 bifurcation points by using the keyword argument `detect_codim2_bifurcation>0` in the method `continuation` 

- the detection of Cusp (Cusp) is performed by the detection of Fold bifurcation points along the curve of Folds by monitoring the parameter component of the tangent.
- the detection of the R1 bifurcation point is performed using the test function[^Govaerts][^Meijer] $\psi_{R1}(p) = \langle\phi, v\rangle$.
- the detection the FoldNS/FoldFlip bifurcation points is done by monitoring the number of eigenvalues $\lambda$ such that $\Re\lambda > \min\limits_{\nu\in\Sigma(dF)}|\Re\nu|$ and $\Im\lambda > \epsilon$ where $\epsilon$ is the Newton tolerance. Activated by passing `detect_codim2_bifurcation>0` and `detect_bifurcation >0` to trigger the computation of the Floquet exponents.

## Setting the jacobian

In order to apply the newton algorithm to the Fold functional, one needs to invert the jacobian. This is not completely trivial as one must compute this jacobian and then invert it. You can select the following jacobian for your computations (see below):

- `jacobian_ma = AutoDiff()` [Default]: automatic differentiation is applied to the Fold functional and the matrix is then inverted using the provided linear solver. In particular, the jacobian is formed. This is very well suited for small dimensions  (say < 100)
- `jacobian_ma = FiniteDifferences()`: same as `jacobian_ma = AutoDiff()` but the jacobian is computed using finite differences.
- `jacobian_ma = MinAug()`: a specific procedure for evaluating the jacobian and inverting it (without forming the jacobian!) is used. This is well suited for large dimensions and for matrix-free version.
- `jacobian_ma = MinAugMatrixBased()` the jacobian matrix is evaluated using analytical formula. This is faster than `AutoDiff()`.

## Fold points continuation

To compute the codim 2 curve of Fold points of periodic orbits, one can call [`continuation`](@ref) with the following options

```@docs
 continuation(br::BifurcationKit.AbstractBranchResult, ind_bif::Int64,
	lens2::AllOpticTypes, options_cont::ContinuationPar = br.contparams;
	detect_codim2_bifurcation::Int = 0,
	update_minaug_every_step = 1,
	kwargs...) where {Tkind <: PeriodicOrbitCont, Tprob <: Union{PeriodicOrbitFunctionalColl, PeriodicOrbitFunctionalSh}}
```

where `br` is a branch of periodic orbits and the options are as above except that we have an additional parameter axis `lens2` which is used to locate the bifurcation points.

## See also

- [Strong resonance 1:1 point (R1)](@ref)
- [Fold-Neimark-Sacker point (FoldNS)](@ref)
- [Fold-Flip point (FoldFlip)](@ref)

## References

[^Govaerts]:> MATCONT: Continuation toolbox for ODEs in Matlab, Govaerts, W and Kuznetsov, Yu A and Meijer, H G E and Al-Hdaibat, B and De Witte, V and Dhooge, A and Mestrom, W and Neirynck, N and Riet, A M and Sautois, B, 2019

[^Meijer]:> Numerical Bifurcation Analysis, Meijer,Dercole,Oldeman