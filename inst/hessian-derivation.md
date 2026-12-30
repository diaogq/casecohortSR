# Observed information for the case-cohort likelihoods

The package computes the Hessian of the **negative** summed log likelihood. Its inverse is the information-based covariance. In Pan's method, the kernel-donor adjustment is applied to that inverse with the first-stage hazard and bandwidth held fixed.

## Observed and missing exposures

For subject \(i\) and candidate exposure vector \(x_j\), let \(\ell_{ij}^c\) be the sum of the Cox and secondary-response log likelihood contributions. Write
\[
v_{ij}=\nu_j+x_j^\mathsf{T}B^\mathsf{T}w_i,
\qquad z_{ij}=\nabla v_{ij}.
\]
The last exposure logit is zero. The derivatives of \(v_{ij}\) are the indicators of the free logits and the coefficients of the tilt matrix. The function \(v_{ij}\) is affine in those parameters.

For the DRM, let \(q_{ij}\propto\exp(v_{ij})\). For a record with a missing exposure, let \(p_{ij}\propto q_{ij}\exp(\ell_{ij}^c)\). For a validated record, \(p_i\) is the point mass at its observed exposure. Both weight vectors sum to one. Let \(s_{ij}=\nabla\ell_{ij}^c+z_{ij}\). Differentiating the log-sum-exp terms gives
\[
\nabla\ell_i=E_{p_i}s_{ij}-E_{q_i}z_{ij},
\qquad
\nabla^2\ell_i=E_{p_i}\nabla^2\ell_{ij}^c
                 +\operatorname{Cov}_{p_i}(s_{ij})
                 -\operatorname{Cov}_{q_i}(z_{ij}).
\]
In particular, the posterior covariance is zero for a validated record. In Pan's method, \(q_i\) is the vector of fixed kernel weights for a missing exposure. Set \(z_{ij}=0\). The observed log likelihood then has the same expected complete-data Hessian and posterior covariance.

## Complete-record curvature

Put \(u_{ij}=(y_i,x_j,w_i,z_i)\), \(d_{ij}=(1,x_j,w_i,z_i)\), \(r_{ij}=\exp(u_{ij}^{\mathsf T}\gamma)\), and \(A_i=\Lambda(T_i)\). The survival log likelihood contains \(\Delta_i u_{ij}^{\mathsf T}\gamma-A_i r_{ij}\) and a failure-jump term. With \(A_i\) as a local coordinate, the survival Hessian has blocks
\[
H^c_{\gamma\gamma}=-A_i r_{ij}u_{ij}u_{ij}^{\mathsf T},
\qquad
H^c_{\gamma A}=-r_{ij}u_{ij},
\qquad
H^c_{AA}=0.
\]

Write \(m=\beta^\mathsf{T}d_{ij}\) and \(v=\log\sigma^2\) for Gaussian fits. The scalar derivatives of the response log likelihood are as follows.

| Family | First derivative in \(m\) | Second derivative in \(m\) |
|---|---|---|
| Gaussian | \((y-m)/\sigma^2\) | \(-1/\sigma^2\) |
| Bernoulli, logit link | \(y-\pi\) | \(-\pi(1-\pi)\), with \(\pi=\operatorname{logit}^{-1}(m)\) |
| Poisson, log link | \(y-\lambda\) | \(-\lambda\), with \(\lambda=\exp(m)\) |

For Gaussian fits,
\[
\partial_v\ell^Y=\tfrac12\{(y-m)^2/\sigma^2-1\},
\quad
\partial_{mv}\ell^Y=-(y-m)/\sigma^2,
\quad
\partial_{vv}\ell^Y=-\tfrac12(y-m)^2/\sigma^2.
\]
The \(\beta\beta\) block is the scalar curvature in \(m\) times \(d_{ij}d_{ij}^{\mathsf T}\). The Gaussian \(\beta v\) block multiplies the mixed derivative by \(d_{ij}\). The complete-record survival and response blocks have zero cross derivative. The missing-exposure covariance usually couples them.

## Log hazard jumps and the implementation

In the DRM, \(J_k=\exp(\alpha_k)\) and \(A_i=\sum_{k:t_k\le T_i}J_k\). Write \(J_{ik}=J_k I(t_k\le T_i)\). The chain rule maps the observed curvature in \(A_i\) to the estimated log jumps. For any other coordinate \(b\),
\[
H_{\alpha_k b}=J_{ik}H_{A_i b},
\qquad
H_{\alpha_k\alpha_l}
=J_{ik}J_{il}H_{A_iA_i}+I(k=l)J_{ik}\,\partial_{A_i}\ell_i.
\]
The failure-jump term is linear in the log jumps. Pan's second-stage Hessian omits the jump block because that stage holds the cumulative hazard fixed.

The C++ calculation accumulates the local hazard terms by risk endpoint and expands them with reverse cumulative sums. For a vector of exposure probabilities \(p\), its mass-logit covariance is \(\operatorname{diag}(p)-pp^\mathsf T\), with the reference coordinate removed. The implementation batches the outer products using R's BLAS. It negates the summed log-likelihood Hessian to obtain the observed information.

In version 0.1.3, use `information = TRUE, hessian = "analytic"` for this calculation, or `information = TRUE, hessian = "numerical"` for the finite-difference Hessian of the analytic score. Both options use the same BFGS fit and the same Pan donor adjustment.

