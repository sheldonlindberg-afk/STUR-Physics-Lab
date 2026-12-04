"""One-loop running of an arbitrary scalar quartic potential, from the potential's own function (jax, float64).

For real scalars phi_a with V(phi) a quartic polynomial, gauge generators theta_A (real, antisymmetric, the coupling
included) and fermion loops summarised by Y2 (the scalars' wave-function renormalization) and a box term, the one-loop
beta function of the potential itself is (Machacek-Vaughn, 1984; the form tools/review_idm_betas.py proves tensor by
tensor)
    16 pi^2 dV/dt = (1/2) Tr[(V'')^2] - 3 (S2 phi) . grad V + (Y2 phi) . grad V + (3/8) sum_AB (phi^T {th_A, th_B} phi)^2 + box
with S2 = -sum_A th_A th_A. No four-index tensor is ever stored: V'' comes from automatic differentiation, so fields in
the hundreds are fine. A beta function is read back as numbers by fitting onto the invariant quartics that the caller
gives (the residual says whether that list is complete).
"""
import jax
import jax.numpy as jnp
import numpy as np

jax.config.update("jax_enable_x64", True)


def make_beta(V, thetas, y2_diag, box=None):
    """beta_V(phi) = 16 pi^2 dV/dt as a function of phi (jax). V: callable(phi); thetas: (n_gen, n, n); y2_diag: (n,)."""
    th = jnp.asarray(thetas)
    s2 = -jnp.einsum("Aab,Abc->ac", th, th)
    anti = jnp.einsum("Aab,Bbc->ABac", th, th) + jnp.einsum("Bab,Abc->ABac", th, th)          # {th_A, th_B}
    hess = jax.hessian(V)
    grad = jax.grad(V)
    y2 = jnp.asarray(y2_diag)

    def beta(phi):
        h = hess(phi)
        g = grad(phi)
        mv = jnp.einsum("a,ABab,b->AB", phi, anti, phi)
        out = 0.5 * jnp.sum(h * h) - 3 * jnp.dot(s2 @ phi, g) + jnp.dot(y2 * phi, g) + 3.0 / 8.0 * jnp.sum(mv * mv)
        return out + (box(phi) if box else 0.0)
    return jax.jit(beta)


def fit(beta, invariants, n_samples, n_fields, seed=0, scale=1.0):
    """Coefficients c_i with beta(phi) = sum c_i I_i(phi), by least squares on random points; also the residual (max
    absolute, relative to the largest value of beta on the samples)."""
    rng = np.random.default_rng(seed)
    pts = jnp.asarray(rng.normal(size=(n_samples, n_fields)) * scale)
    b = np.asarray(jax.vmap(beta)(pts))
    cols = np.stack([np.asarray(jax.vmap(I)(pts)) for I in invariants], axis=1)
    c, *_ = np.linalg.lstsq(cols, b, rcond=None)
    res = np.abs(cols @ c - b).max() / max(np.abs(b).max(), 1e-300)
    return c, res
