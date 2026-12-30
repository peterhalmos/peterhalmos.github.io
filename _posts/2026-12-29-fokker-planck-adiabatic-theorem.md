---
layout: post
title: "An Adiabatic Theorem for the Fokker–Planck Equation"
subtitle: "Or, how fast can you move an equilibrium?"
description: "How the spectral gap controls a Langevin sampler’s lag behind a moving equilibrium."
---

<link rel="stylesheet" href="/assets/blog/fokker-planck-adiabatic-theorem/post.css">

<style>
@media (max-width: 360px) {
  .fp-post mjx-container[display="true"] { font-size: 90% !important; }
}
</style>

<div class="fp-post" markdown="1">

## Introduction

The Fokker–Planck equation is one of the most fundamental equations in statistical physics. Suppose we consider the motion of Brownian particles in a confining potential $$V$$. Their positions obey the Langevin dynamics

$$
dX_u = -\nabla V(X_u)\,du + \sqrt{2D}\,dW_u.
$$

The density $$p_u$$ of particle positions evolves in physical time $$u$$ according to the Fokker–Planck equation

$$
\partial_u p_u = \nabla\!\cdot(p_u\nabla V) + D\nabla^2 p_u.
$$

Here $$D$$ is the diffusion constant, which sets the strength of the noise or the diffusivity of the particles. Given enough time, the drift down the potential and the spread due to noise balance one another, and the particles sample the Boltzmann–Gibbs equilibrium density $$\rho\propto e^{-V/D}$$, for which the Fokker–Planck equation becomes stationary. Remarkably, the Fokker–Planck equation is as important to modern machine learning and sampling as it is to physics. In the Wasserstein metric, it describes steepest descent of the KL divergence $$\mathrm{KL}(p_u\|\rho)$$, scaled by the diffusion constant $$D$$. See the work of [Jordan, Kinderlehrer, and Otto (1998)](#ref-jko). This paper is a true tour de force unifying statistical physics and information theory!

An important variant of the Fokker–Planck equation arises when the potential $$V=V_t$$ and diffusivity $$D=D_t$$ change with time. Writing $$t=t(u)$$ for the schedule, the equation becomes

$$
\partial_u p_u = \nabla\!\cdot(p_u\nabla V_t) + D_t\nabla^2 p_u,
$$

giving a family of instantaneous equilibria $$\rho_t(x)\propto e^{-V_t(x)/D_t}$$ for $$0\leq t\leq T$$.

In physics, such _time-inhomogeneous_ Fokker–Planck equations describe any setting where the Brownian particles experience a time-varying potential well (time-varying energy landscape) or a time-varying diffusivity (as when the temperature changes). This occurs, for instance, in the manipulation of optically trapped particles ([Martínez et al., 2016](#ref-trap)) and the quasistatic operation of microscopic heat engines ([Blickle and Bechinger, 2012](#ref-engine)). They also appear in computational applications, including [simulated annealing](#ref-sa) and [annealed Langevin sampling](#ref-ald) in score-based generative models. For the background on score matching, see [Hyvärinen](#ref-score) and [Vincent](#ref-denoising). For generative diffusion, see [Sohl-Dickstein et al.](#ref-diffusion), [Ho et al.](#ref-ddpm), and [Song et al.](#ref-sde). In our work, we focus on this setting, motivated by applications of Langevin dynamics to sampling and optimization.

In the left column below, we directly dump a Gaussian cloud into the target landscape, a double well, but only on the left side. The particles settle into the left well fairly quickly. Getting half of them across the barrier is another matter! The particles mix too slowly over the barrier between the wells, and by the end the Fokker–Planck marginal does not match the double-well equilibrium. In the right column, we give the same cloud _the same amount of time_, but start with a single well and let the wells separate underneath it. By the end, both sides are populated.

<figure class="paper snapshots"><img src="/assets/blog/fokker-planck-adiabatic-theorem/annealed-langevin-snapshots.png" alt="Four snapshots in each of two protocols. Both start with the same Gaussian. In the fixed well the left peak dominates at the end; annealing populates both peaks."><figcaption><b>Fixed and annealed double wells.</b> On the left, most of the cloud stays in the well it started in. On the right, the two wells separate underneath it. The rust curve is the sampling density and the blue dashes show the equilibrium (Fig. 1).</figcaption></figure>

Remarkably, both approaches start with the same cloud and run for the same amount of time! This illustrates the power of a _time-varying annealing_ or an _adiabatic_ approach to the sampling problem. Start somewhere easy (say, a Gaussian) and anneal the energy slowly enough to track the instantaneous equilibrium all the way to the “hard” endpoint.

This is the core intuition behind annealed Langevin sampling. It also raises the question my co-author Boris Hanin and I set out to answer in [our paper](#ref-paper): **how slowly must the landscape change for the sampling density to track its instantaneous equilibrium?**

## Main results

Let $$t$$ label a path of potentials $$V_t$$ and spatially constant diffusivities $$D_t>0$$. At each point on the path we have a frozen equilibrium and its score,

$$
\begin{aligned}
\rho_t &= Z_t^{-1} e^{-V_t/D_t}, \\
S_t &= \nabla\log\rho_t = -\nabla V_t/D_t.
\end{aligned}
$$

Doubling both $$V_t$$ and $$D_t$$ preserves the equilibrium and doubles the relaxation rate. This is why we focus on a second, diffusion-scaled clock, $$d\tau=D_{t(u)}\,du$$, to measure how long the diffusion has run. The schedule $$t=t(\tau)$$, meanwhile, tells us which landscape the particles see at each time. We write $$\dot t=dt/d\tau$$ for its speed.

In this choice of clock, the Fokker–Planck equation for their actual density $$\mu_\tau$$ is

$$
\partial_\tau\mu_\tau=\nabla^2\mu_\tau-\nabla\!\cdot(\mu_\tau S_t).
$$

If we try substituting the equilibrium $$\mu_\tau=\rho_t$$ on the right, we see that the two terms cancel because $$\rho_t S_t=\nabla\rho_t$$. So at the very instant when our sampler matches its target perfectly, the sampler density has zero time derivative $$\partial_\tau\mu_\tau=0$$. The target equilibrium, meanwhile, moves and has derivative $$\dot t\,\partial_t\rho_t$$. Thus, the cloud $$\mu_\tau$$ has to fall behind in order to follow the moving equilibrium $$\rho_t$$!

### The Score Hamiltonian

Now, let’s take a brief aside for the connection to the Schrödinger equation that lets us give an _adiabatic_ treatment of the Fokker–Planck equation. Set $$r_t=\sqrt{\rho_t}$$ and divide the sampling density by this amplitude, $$\Psi=\mu/r_t$$.

You might ask, why the square root? For one, at equilibrium $$\mu=\rho_t$$, so we get $$\Psi=r_t$$. For two, the distance to equilibrium in these coordinates works out to

$$
\begin{aligned}
\|\Psi-r_t\|_2^2
  &= \int\!\left(\frac{\mu}{\rho_t}-1\right)^2\rho_t\,dx \\
  &= \chi^2(\mu\|\rho_t).
\end{aligned}
$$

So an ordinary squared distance between amplitudes measures a recognizable statistical error between densities, given by the classic $$\chi^2$$ divergence between the sampling density and the target equilibrium.

Finally, there’s a dynamical payoff. A classical transformation takes us from the Fokker–Planck equation to an imaginary-time Schrödinger equation, a heat flow generated by a self-adjoint operator on $$L^2$$. A direct calculation with $$t$$ frozen gives $$\partial_\tau\Psi=-\widehat{H}_t\Psi$$, where

$$
\begin{aligned}
\widehat{H}_t &= -\nabla^2 + \frac{\nabla^2 r_t}{r_t} \\
    &= -\nabla^2 + \tfrac12\nabla\!\cdot S_t
       + \tfrac14|S_t|^2.
\end{aligned}
$$

This classical ground-state transform gives the operator we call the **Score Hamiltonian**. For a positive equilibrium density $$\rho_t$$ with score $$S_t=\nabla\log\rho_t$$, this is the Fokker–Planck Hamiltonian, or Witten Laplacian on 0-forms, in the diffusion clock. You can check $$\widehat{H}_t r_t=0$$ from the first line. Also, if we take the inner product of the error with the ground state, we get

$$
\langle \Psi-r_t,r_t\rangle = \int(\mu-\rho_t)\,dx = 0.
$$

Thus the tracking error lives entirely above the ground state, where the heat flow damps it at a rate of at least $$\Delta_t$$, the frozen spectral gap.

The second line gives us a **Score Hamiltonian** even for a non-conservative vector field $$S_t$$. This generalizes the Fokker–Planck Hamiltonian. In the paper we also introduce the **Information Hamiltonian** as a generalization to signed or even nodal amplitudes.

There’s only so much I can do in a blog post, so hopefully I’ll talk about these in a follow-up. And if I don’t, you can certainly read the [paper](#ref-paper) for details! ;)

<figure class="paper"><img src="/assets/blog/fokker-planck-adiabatic-theorem/fig2-score-hamiltonian.png" alt="Ground and excited states along a Gaussian-to-two-moons interpolation, with energy levels and spectral gaps."><figcaption><b>Score Hamiltonian along a density path.</b> Gold shows the ground state; red and blue mark the signs of excited modes. The red brackets show the frozen spectral gap (Fig. 2).</figcaption></figure>

The tempting thing to do now is just to replace $$\widehat{H}_t$$ by $$\widehat{H}_{t(\tau)}$$ in the heat equation. There’s a term we’d miss if we did that. The denominator in $$\Psi=\mu/r_t$$ also moves! Taking its derivative gives

$$
\partial_\tau\Psi = -\widehat{H}_t\Psi - \tfrac12\dot t\,(\partial_t\log\rho_t)\Psi.
$$

The second term is the gauge correction from the moving frame.

### An Adiabatic Theorem for Fokker–Planck

The target amplitude itself moves at speed $$\|\partial_\tau r_{t(\tau)}\|_2$$. Twice this speed is the **Fisher–Rao speed** of the density path,

$$
\begin{aligned}
q(\tau) &= 2\|\partial_\tau r_{t(\tau)}\|_2 \\
        &= |\dot t|\,\|\partial_t\log\rho_t\|_{L^2(\rho_t)}.
\end{aligned}
$$

Write $$E(\tau)=\sqrt{\chi^2(\mu_\tau\|\rho_{t(\tau)})}$$. The gap damps the error already present, while motion of the ground state continually introduces fresh error. Once we account for the moving-frame term, the damping rate becomes an effective gap $$\Gamma$$. At a high level, the proof in our paper reduces the evolution of the whole density to the scalar inequality $$E'\leq q-\Gamma E$$. An integrating factor then gives the result.

**Fokker–Planck adiabatic theorem.** Under the hypotheses below, if the schedule keeps $$\Gamma>0$$, then

$$
\begin{aligned}
E(\tau) &\leq E(0)\exp\!\left(-\int_0^\tau\Gamma(s)\,ds\right) \\
        &\quad + \sup_{0\leq s\leq\tau}\frac{q(s)}{\Gamma(s)}.
\end{aligned}
$$

There are two ways to end up off target. You can inherit an error from where you initialized, in which case relaxation helps you forget it. Or you can generate an error by moving the target while you sample. If you start in equilibrium, keeping $$q\leq\varepsilon\Gamma$$ suffices to keep the root-mean-square relative density error at or below $$\varepsilon$$ at every instant. In other words, decide how much error you can tolerate and the theorem gives you a clock.

<details markdown="1">
<summary>The effective gap and the hypotheses of the theorem</summary>

Take a nondecreasing $$C^1$$ schedule, smooth positive normalized densities with sufficient decay for the integrations by parts, finite initial $$\chi^2$$, and $$\partial_t\log\rho_t\in L^2(\rho_t)$$. Assume $$\widehat{H}_t$$ is self-adjoint with gap $$\Delta_t>0$$. The part of the moving-frame multiplier that can amplify an error is

$$
M_{t,-}=\max\!\left(0,-\tfrac12\partial_t\log\rho_t\right).
$$

For $$u$$ in the form domain orthogonal to $$r_t$$, suppose there are $$a_t,b_t\geq 0$$ such that

$$
\langle u,M_{t,-}u\rangle \leq a_t\langle u,\widehat{H}_t u\rangle + b_t\|u\|_2^2.
$$

Then the effective gap is

$$
\Gamma(\tau) = (1-|\dot t|a_t)\Delta_t - |\dot t|b_t.
$$

In the frozen limit we recover $$\Gamma=\Delta_t$$. These are the assumptions and the effective gap in Theorem II.1 of [our paper](#ref-paper).

</details>

The formula for $$\widehat{H}_t$$ still makes sense for a general vector field $$S_t$$, even with rotational components! Its ground density $$g_t$$ and the stationary density of the sampler can now differ. One way to see the issue is to write $$A_t=S_t-\nabla\log g_t$$. At density $$g_t$$, the probability current is $$g_t A_t$$, so $$g_t$$ is stationary precisely when $$\nabla\!\cdot(g_t A_t)=0$$. The non-conservative extension in the paper keeps track of the residual driving from this rotational part. For now, let’s return to a conservative score.

### The adiabatic schedule

Suppose we start in equilibrium and can tolerate a tracking error $$\eta$$. The theorem tells us how fast to run the clock. Using the expression for the Fisher–Rao speed above, it suffices to take

$$
|\dot t|\,\|\partial_t\log\rho_t\|_{L^2(\rho_t)}\leq\eta\,\Gamma.
$$

This inequality gives us a speed at which we can track the target $$\rho_t$$ all the way from the Gaussian to the target (e.g., double-well) equilibrium.

Now, where the density path has nonzero speed, **equality** gives the fastest local schedule allowed by this bound. If what we have access to is the score, Poincaré’s inequality gives a practical sufficient criterion. When $$\Gamma$$ stays at least a fixed fraction of $$\Delta_t$$, a sufficient speed limit scales as

$$
\frac{\eta\,\Delta_t^{3/2}}{\|\partial_t S_t\|_{L^2(\rho_t)}},
$$

up to that fixed factor.

This is the sense in which we get an adiabatic brachistochrone. A small gap (say, for a nastier multimodal density) and a rapidly changing force (a potential landscape that is translating quickly) both ask us to spend more time.

Here is a test I particularly like! Place two unit Gaussians at $$-2$$ and $$+2$$. Leave their centers alone and slowly increase the mixture weight on the right from $$1/4$$ to $$3/4$$. Both peaks are visible from the outset. To tell whether the sampler is working, you have to look at *how much probability* ends up on each side.

<figure class="movie"><video controls playsinline preload="none" poster="/assets/blog/fokker-planck-adiabatic-theorem/interwell-poster.png" aria-label="Double-well density evolution at two drive speeds"><source src="/assets/blog/fokker-planck-adiabatic-theorem/interwell-tracking.mp4" type="video/mp4"><img src="/assets/blog/fokker-planck-adiabatic-theorem/interwell-poster.png" alt="End of the fast and slow runs"></video><figcaption><b>Two ways through the same double well.</b> Each frame compares the runs at the same mixture weight. The lower cloud has had 64 times as long to move. I’ve shown the probability to the right of zero so you can watch it change as the wells trade probability. Animation of Fig. 3 using the discretization in Appendix E.</figcaption></figure>

The final target has 73.9% of its mass to the right of zero (slightly less than 75% because the Gaussians overlap). With the exact score and an equilibrium start, the fast run ($$\dot t=1/8$$) gets 44.4% there. It even gets the answer to “which well holds more particles?” wrong. The slow run ($$\dot t=1/512$$) gets 73.2%. Both runs use a constant speed.

We can ask a rather more demanding question of the theory. Halfway through the drive, can we predict how far the sampler lags *without looking at the particles*? Freeze the Hamiltonian at $$t=1/2$$. The tangent $$\partial_t r_t$$ tells us which modes we are driving, and applying $$\widehat{H}_{t,\perp}^{-1}$$ weights each mode by how long it takes to relax. Here the inverse acts on the subspace orthogonal to the ground state. In the slow, quasi-steady regime, this gives the first-order prediction

$$
\begin{aligned}
E &\simeq v\beta, \qquad v=\dot t, \\
\beta &= 2\|\widehat{H}_{t,\perp}^{-1}\partial_t r_t\|_2.
\end{aligned}
$$

For this double well, we solve the frozen equation and get $$\beta=8.01676$$. At our slowest speed, the observed $$E$$ divided by $$v\beta$$ is **0.99973**. What I find neat here is that a calculation at a single instant predicts an error accumulated over the course of the drive!

<figure class="paper"><img src="/assets/blog/fokker-planck-adiabatic-theorem/interwell-lag-bcd.png" alt="Right-well population for the two schedules, midpoint lag against driving speed, and ratio of measured to predicted lag. The ratio approaches one."><figcaption><b>The frozen prediction.</b> In Fig. 3c the dashed line comes entirely from a calculation at the midpoint. The circles come from evolving the density. As we slow down the drive, the two agree to leading order, as you can see from their ratio in (d).</figcaption></figure>

<details><summary>See the density snapshots and full Fig. 3</summary><figure class="paper"><img src="/assets/blog/fokker-planck-adiabatic-theorem/interwell-transport-lag-rev.png" alt="Original figure, including potential and density snapshots at four path coordinates for fast and slow drive."><figcaption>Fig. 3. The shaded difference in the fast run persists even when its two peaks are clearly resolved.</figcaption></figure></details>

## Discussion

For me, the neat aspect of the adiabatic picture as applied to the Fokker-Planck equation, much in the spirit of the classic quantum adiabatic theorem applied to the Schrödinger equation, is that it turns a question about a "hard" time-inhomogeneous process into something we can ask of a potential or operator at a single instant. For example, by freezing a potential interpolation, we may ask two things of it:

**Which modes does changing the target excite?**

**How long does each of those modes take to relax?**

Together they predict the lag of a density cloud that is actively moving. The theorem gives us a prescription for how to change the landscape so that, starting in equilibrium, we can track $$\rho_t$$ all the way to the target $$\rho_T$$. This target may represent the double-well equilibrium, a target equilibrium for an optimization problem, a data distribution in diffusion models, and so on. If we start from some other $$\mu_0$$, the bound also tells us how quickly the initial error decays. In a future post, I hope to talk about a couple of extensions we covered in the paper, such as learned or even non-conservative scores.

## References

1. <span id="ref-jko"></span>Jordan, R., Kinderlehrer, D., and Otto, F. (1998). [The Variational Formulation of the Fokker–Planck Equation](https://doi.org/10.1137/S0036141096303359). *SIAM Journal on Mathematical Analysis*.
2. <span id="ref-trap"></span>Martínez, I. A., et al. (2016). [Engineered swift equilibration of a Brownian particle](https://doi.org/10.1038/nphys3758). *Nature Physics*.
3. <span id="ref-engine"></span>Blickle, V., and Bechinger, C. (2012). [Realization of a micrometre-sized stochastic heat engine](https://doi.org/10.1038/nphys2163). *Nature Physics*.
4. <span id="ref-sa"></span>Kirkpatrick, S., Gelatt, C. D., Jr., and Vecchi, M. P. (1983). [Optimization by Simulated Annealing](https://doi.org/10.1126/science.220.4598.671). *Science*.
5. <span id="ref-ald"></span>Song, Y., and Ermon, S. (2019). [Generative Modeling by Estimating Gradients of the Data Distribution](https://arxiv.org/abs/1907.05600). *NeurIPS*.
6. <span id="ref-score"></span>Hyvärinen, A. (2005). [Estimation of Non-Normalized Statistical Models by Score Matching](https://www.jmlr.org/papers/v6/hyvarinen05a.html). *Journal of Machine Learning Research*.
7. <span id="ref-denoising"></span>Vincent, P. (2011). [A Connection Between Score Matching and Denoising Autoencoders](https://doi.org/10.1162/NECO_a_00142). *Neural Computation*.
8. <span id="ref-diffusion"></span>Sohl-Dickstein, J., et al. (2015). [Deep Unsupervised Learning using Nonequilibrium Thermodynamics](https://proceedings.mlr.press/v37/sohl-dickstein15.html). *ICML*.
9. <span id="ref-ddpm"></span>Ho, J., Jain, A., and Abbeel, P. (2020). [Denoising Diffusion Probabilistic Models](https://proceedings.neurips.cc/paper/2020/hash/4c5bcfec8584af0d967f1ab10179ca4b-Abstract.html). *NeurIPS*.
10. <span id="ref-sde"></span>Song, Y., et al. (2021). [Score-Based Generative Modeling through Stochastic Differential Equations](https://openreview.net/forum?id=PxTIG12RRHS). *ICLR*.
11. <span id="ref-paper"></span>Halmos, P., and Hanin, B. (2026). [The Score Hamiltonian: Mapping Diffusion Models to Adiabatic Transport](https://arxiv.org/abs/2606.05217). *arXiv*.

</div>
