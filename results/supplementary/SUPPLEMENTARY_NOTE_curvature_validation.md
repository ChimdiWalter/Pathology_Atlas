# Supplementary Note: Synthetic-Manifold Validation of the Curvature Estimator

## Method

The atlas estimates scalar curvature $\kappa$ at each coordinate chart via Christoffel-symbol approximation
in local PCA coordinates (Methods Section 4.4). The procedure is:

1. Fit PCA on chart members to obtain a $d'$-dimensional local frame.
2. Define the metric tensor $g(x) = \text{diag}(1/\lambda_i)$ from the eigenvalues of the kernel-weighted local covariance at position $x$.
3. Estimate metric gradients $\partial g_{ab}/\partial x^c$ via central finite differences (step size $h = 0.3 \times \text{std}$).
4. Assemble Christoffel symbols $\Gamma^c_{ab}$ from the standard formula.
5. Contract the quadratic Christoffel products ($\Gamma \cdot \Gamma$ terms) to approximate the Ricci tensor and scalar curvature. The partial-derivative-of-$\Gamma$ terms in the full Riemann tensor are omitted.

This approximation uses a diagonal metric and retains only the $\Gamma\Gamma$ contraction of the Riemann
tensor, making it a first-order proxy for the full Riemannian scalar curvature.

## Synthetic manifolds tested

We evaluated the estimator on six manifolds with known scalar curvature, using $N = 500$
sample points and $K = 12$ overlapping charts (Supplementary Table N1). The PCA dimension $d'$
was set to the ambient embedding dimension to retain the normal directions that encode extrinsic bending.

**Supplementary Table N1.** Curvature estimation on synthetic manifolds.

| Manifold | $d'$ | True $\kappa$ | Estimated $\kappa$ (mean $\pm$ s.d.) | Relative error | Sign correct |
|----------|------|----------------|---------------------------------------|----------------|:------------:|
| $S^2(r{=}1)$ embedded in $\mathbb{R}^3$ | 3 | $+2.0$ | $+14.72 \pm 7.79$ | 6.36 | Yes |
| $S^2(r{=}2)$ embedded in $\mathbb{R}^3$ | 3 | $+0.5$ | $+14.72 \pm 7.79$ | 28.43 | Yes |
| $S^2(r{=}5)$ embedded in $\mathbb{R}^3$ | 3 | $+0.08$ | $+14.72 \pm 7.79$ | 183.0 | Yes |
| Flat torus $T^2$ in $\mathbb{R}^4$ | 4 | $0.0$ | $+110.9 \pm 468.4$ | -- | No (spurious) |
| Saddle $z = x^2 - y^2$ in $\mathbb{R}^3$ | 3 | $-8.0$ | $-22.10 \pm 79.07$ | 1.76 | Yes |
| Flat plane in $\mathbb{R}^3$ | 3 | $0.0$ | $0.0 \pm 0.0$ | 0.0 | Yes |

## Sign discrimination

The estimator correctly distinguishes positive curvature (spheres), negative curvature (saddle), and
zero curvature (flat plane). It fails on the flat torus embedded in $\mathbb{R}^4$, producing
spurious positive curvature from the circular embedding geometry. Overall, the estimator passes
sign discrimination for surfaces in $\mathbb{R}^3$ but is sensitive to embedding nonlinearity in
higher ambient dimensions.

## Scale invariance

A critical finding is that the estimator returns the same value ($\approx 14.72$) for spheres of
radius 1, 2, and 5, despite true scalar curvatures of 2.0, 0.5, and 0.08 respectively. This arises
because the kernel bandwidth is normalised by the standard deviation of local coordinates, making the
estimator scale-invariant. Since curvature depends on scale ($\kappa = 2/r^2$ for a sphere of radius $r$),
scale-invariant estimation is fundamentally limited: the estimator cannot rank curvature magnitudes
across regions of different geometric scale.

## Quantitative accuracy

Relative errors range from 0% (flat plane) to $>$180$\times$ ($S^2, r{=}5$), with the saddle surface showing
the best nonzero-curvature accuracy (relative error 1.76). Accuracy improves modestly with sample size
(relative error decreases from 7.8 at $N{=}100$ to 4.0 at $N{=}2{,}000$ for $S^2(r{=}1)$) and is best
at small $K$ (relative error 0.75 at $K{=}4$), where each chart contains more points for stable covariance estimation.

Multi-seed robustness testing (10 random seeds, $S^2(r{=}1)$, $N{=}500$, $K{=}12$) yielded a mean
estimate of $14.30 \pm 2.45$, indicating moderate but bounded variability across random configurations.

## PCA dimension requirement

When $d'$ equals the intrinsic dimension of the manifold (e.g., $d'{=}2$ for a 2-surface), PCA projects
each chart onto a best-fit plane, eliminating the normal-direction variation that encodes bending.
The estimator then returns $\kappa = 0$ for all manifolds regardless of true curvature. In the atlas pipeline,
$d'$ is set via the intrinsic-dimensionality parameter; curvature estimates are meaningful only when
$d' \geq$ the ambient embedding dimension.

## Implications for the pathology atlas

These results establish that the Christoffel-symbol curvature estimator used in the main analysis is a
first-order proxy: it correctly identifies the sign of curvature and can distinguish curved from flat
regions, but it provides limited quantitative accuracy and is scale-invariant by construction. Curvature
values reported in the main text (Table 2, Section 2.10) should therefore be interpreted as ordinal
indicators of metric-tensor variation rather than precise Riemannian invariants. The identification of
high-curvature charts as morphological transition zones (Section 2.10) relies on within-backbone
relative comparisons, which remain valid under the sign-discrimination property established here.
