# A matched diagonalizable force sensor for the protected common reservoir

Wang and colleagues measure a real force through a common transmission line coupled to a particle–hole pair. The same complete phase-homodyne record can be obtained with a diagonalizable drift, at the same measurement time, with the same force Hamiltonian, vacuum inputs, and active and passive coupling strengths. With access to the whole monitored line, a diagonalizable coupling maximizes its quantum Fisher information (QFI) over the one-port family below. The comparison is for their additive force experiment. Their experiment in which the estimated parameter *changes the bath coupling* has a different statistical model. [Wang et al., Eqs. (8)–(14), (48)–(66)](https://arxiv.org/html/2611.22125v1)

## Physical model and classification

Use \([X_j,P_k]=i\delta_{jk}\), vacuum quadrature variance \(1/2\), and \(a_\pm=(a\pm b)/\sqrt2\). Choose the commuting pair \(q_1=Q=X_-\), \(q_2=P=P_+\), with the canonically conjugate momenta \(p_1=P_-\), \(p_2=-X_+\). The particle–hole variable \((a-b^\dagger)/\sqrt2\) is \((Q+iP)/\sqrt2\). A scalar \(\theta\) multiplies a known real force waveform \(f(t)\) on \(0\le t\le T\). Use Wang's \(H_x=-\sqrt2\hbar\alpha\theta f(t)(a+a^\dagger)\), with \(\beta=\sqrt2\alpha\). This drives \(\dot P|_x=\beta\theta f\), \(\dot Q|_x=0\). Its other action on \(p_1\) is retained in both devices.

Assume the two system modes start in vacuum. One accessible vacuum line has coupling \(L=\ell_QQ+\ell_PP\) and \(c_{\rm out}=c_{\rm in}-L\). There is no signal-independent Hamiltonian in the rotating frame. Optionally add equal amplitude damping \(\kappa\ge0\) to both physical modes with independent, inaccessible vacuum inputs, using collapse operators \(\sqrt{2\kappa}\,a,\sqrt{2\kappa}\,b\). Fix

\[
 |\ell_Q|^2+|\ell_P|^2=4\gamma,\qquad \gamma>0.                       \tag{1}
\]

Both components of \(q\) commute with \(L,L^\dagger\), so the monitored reservoir adds no force to either. For the conjugate momenta the Lindblad adjoint gives \(\mathcal D[L]^*p_j=-\sum_k\operatorname{Im}(\ell_j^*\ell_k)q_k\). Thus the full real drift in \((q,p)\) equals \(-\kappa I\) plus a matrix with only the lower-left antisymmetric \(2\times2\) block. The latter squares to zero. There are Jordan blocks exactly when \(\operatorname{Im}(\ell_Q^*\ell_P)\ne0\). Every member has the same spectral stability margin \(\kappa\). At \(\kappa=0\) this is a finite-time experiment starting from the specified initial state.

Wang's common line corresponds to \((\ell_Q,\ell_P)=\sqrt{2\gamma}(1,i)\). Compare it with the single coupling \(L_*=(1+i)\sqrt{2\gamma}\,P\). The latter is a phase times a Hermitian observable and its homogeneous drift is \(-\kappa I\). Both yield precisely

\[
 Y_{\rm out}(t)=Y_{\rm in}(t)-2\sqrt\gamma\,P(t),\qquad
 P(t)=P_{\rm vac}(t)+\beta\theta F_\kappa(t),\qquad
 F_\kappa(t)=\int_0^t e^{-\kappa(t-s)} f(s)\,ds.                       \tag{2}
\]

Here \(P_{\rm vac}\) is independent of the monitored input and has covariance \(\tfrac12e^{-\kappa|t-s|}\). At \(\kappa=0\), it is the initial random quadrature. Equation (2) proves equality in law of the *entire* fixed-phase homodyne histories for any force waveform. The two physical resonances of the reference can also be separated by a number-conserving detuning \(\hbar\delta a_-^\dagger a_-\) of the unobserved minus mode. The full drift is then diagonalizable with eigenvalues \(-\kappa,-\kappa,-\kappa\pm i\delta\). Equation (2) is unchanged because \(P\) belongs only to the plus mode.

## Sharp QFI for the monitored output

Define the real output vectors \(u=\sqrt2(\operatorname{Re}\ell_Q,\operatorname{Im}\ell_Q)^T\), \(v=\sqrt2(\operatorname{Re}\ell_P,\operatorname{Im}\ell_P)^T\). Let \(K\) be the positive integral operator on \(L^2[0,T]\) with kernel \(e^{-\kappa|t-s|}\). Both commuting system coordinates have this vacuum kernel divided by two and zero mutual covariance. They are independent of the monitored vacuum line. In time–quadrature tensor order the mean derivative and symmetrized output covariance are

\[
 m'=-\beta F_\kappa\otimes v,\qquad
 V=\tfrac12\big[I+K\otimes(uu^T+vv^T)\big].                          \tag{3}
\]

The reduced state of the complete outgoing line is Gaussian with signal-independent covariance. The displacement QFI is \(\langle m',V^{-1}m'\rangle\). Indeed the symmetric logarithmic derivative is the centered quadrature with test function \(V^{-1}m'\), as follows by differentiating its Gaussian characteristic function. Measuring that temporal quadrature saturates the bound. The shot term \(I/2\) bounds the inverse, so finite-mode projections converging strongly to the identity recover the finite-time formula.

Removing the positive term \(K\otimes uu^T\) before inversion gives the upper bound

\[
 J\le 2\beta^2
 \left\langle F_\kappa, |v|^2(I+|v|^2K)^{-1}F_\kappa\right\rangle .
                                                                         \tag{4}
\]

For each spectral value \(\lambda\ge0\) of \(K\), \(a/(1+a\lambda)\) increases strictly in \(a\ge0\). Under (1), \(|v|^2\le8\gamma\). For any \(\beta F_\kappa\ne0\), the global maximum in (4) is attained **if and only if** \(\ell_Q=0\). All maximizing drifts are diagonalizable. Every exceptional point in this family has a strictly smaller QFI. This retains the full accessible quantum port and requires neither spectral resolution nor asymptotic averaging. For Wang's choice \(u\perp v\) and \(|v|^2=4\gamma\), so (4) at that value is exact. The optimal homodyne phase in the reference uses both components of its signal and attains (4) at \(8\gamma\).

For a constant \(f=1\) and \(\kappa=0\), \(F_0(t)=t\) and \(K=|1\rangle\langle1|\). At either of these two operating points let \(a_0=|v|^2\). Direct rank-one inversion yields

\[
 J=2\beta^2a_0\left[\frac{T^3}{3}
              -\frac{a_0T^4}{4(1+a_0T)}\right].
 \tag{5}
\]

For the EP this is \(16\gamma\alpha^2 T^3(1+\gamma T)/[3(1+4\gamma T)]\). The second term of (5) accounts for the uncertain initial quadrature. The vacuum shot density in this calculation is two-sided \(1/2\). In the single-sided spectral convention and away from zero frequency, Eq. (2) at the EP recovers Wang's force-referred imprecision \(\Omega^2/(8\gamma\alpha^2)\); a finite-time uncertainty follows from (5).

## Pump-related resources

Every coupling (1) has annihilation coefficient norm squared \(2\gamma\) and creation coefficient norm squared \(2\gamma\), by the passive plus/minus change of modes and the two quadrature normalizations. In a sideband realization with identical transduction constants these fix the sums of squared red- and blue-pump couplings separately. At zero force the vacuum line additionally receives exactly \(\langle L^\dagger L\rangle=2\gamma\) photons per unit time in every case, since \(Q,P\) have their initial vacuum marginals and commute. The initial system and coherent probe energy are zero for the whole family. A specified nonzero common homodyne local oscillator and any extra loss rates can be kept identical.

The internal mean excitation numbers for the two devices at zero force are

\[
 \begin{split}
 N_*(t)&=\frac{\gamma}{\kappa}(1-e^{-2\kappa t}),\\
 N_{\rm EP}(t)-N_*(t)&=
 \frac{\gamma^2}{\kappa^2}\left[1-(1+2\kappa t)e^{-2\kappa t}\right].
 \end{split}                                                            \tag{6}
\]

Their continuous limits at \(\kappa=0\) are \(N_*=2\gamma t\) and \(N_{\rm EP}=2\gamma t+2\gamma^2t^2\). To see (6), the measured collapse diffuses the conjugate momenta with diffusion entries \(\operatorname{Re}(\ell_j^*\ell_k)\) of trace \(4\gamma\); passive loss removes excitation at rate \(2\kappa N\). The EP also drives the two conjugate momenta by \(\mp2\gamma\,q_k\), respectively. Their added variance contributes \(2\gamma^2\int_0^t\int_0^t e^{-\kappa(2t-s-r+|s-r|)}ds\,dr\) to the occupation. This integral gives (6). The zero-force integrated photon emission into the additional loss ports is \(2\kappa\int_0^T N(t)dt\). Under these excitation resources the reference costs no more. Pump frequencies, efficiencies, detunings, carrier energies and cryogenic losses are needed to infer an apparatus-specific wall-plug power.

## What the cited comparisons establish

- Lau and Clerk derive reciprocal two-mode bounds in a coherent, dispersively driven, time-integrated homodyne setting. They also exhibit a nonreciprocal sensor which can exceed this reciprocal benchmark away from an EP. Their input and resource normalization differ from the additive-force, initially vacuum experiment above. [Lau and Clerk, especially Eqs. (21), (25), (35)–(36)](https://doi.org/10.1038/s41467-018-06477-7)
- Loughlin and Sudhir show cancellation of the splitting slope by quantum and thermal frequency noise for their independent, phase-insensitive reservoirs. Their weak-force measurement likewise transduces fluctuations and signal with the same susceptibility. They explicitly address phase-sensitive amplification as a way to change the comparison. [Loughlin and Sudhir, Eqs. (9)–(12), Appendix G](https://arxiv.org/html/2401.04825v2)
- Wang et al. engineer a common reservoir for commuting observables. Their independent-reservoir comparison demonstrates a real removal of measurement backaction; (2)–(5) determine how a matched diagonalizable QND readout performs. Their perturbation-dependent spectral example introduces a *second* vacuum bath with coupling proportional to \(\sqrt{\epsilon}\) and analyzes nearly resolved resonant frequencies. The finite-time force result here does not estimate that coupling. Quantum-mechanics-free subsystems for force sensing have earlier foundational work. [Wang et al., Eqs. (10)–(14), (21)–(25), Appendix B](https://arxiv.org/html/2611.22125v1) · [Tsang and Caves](https://doi.org/10.1103/PhysRevX.2.031016)
- Wiersig and Rotter consider coherent incident light in passive scattering, per unit incident photon flux. They compare resonant modes with matched decay rates, bound the enhancement factor *of certain upper bounds*, and exhibit conditional enhancements. Varying the linewidth away from the EP can yield further gains. Those passive experiments do not realize the pump-assisted common line (1). [Wiersig and Rotter, §§3.2–4.1, Eqs. (47)–(54)](https://arxiv.org/html/2603.10614v2)

The observation that a protected force measurement can beat an independent-reservoir or standard backaction-limited reference is compatible with (4). A force standard quantum limit requires the susceptibility of the test object, its free dynamics and a specific measurement model. Here the exact comparison is a QFI optimum for a specified family of quantum-limited measurements of a classical drive. If both force quadratures are unknown, only some temporal modes are accessible, the bare physical coupling on each individual mode is prescribed, or input squeezing is available, the optimization problem changes.

Run `python3 -IB verify_reservoirs.py` from the repository directory. It checks finite-mode QFI, the analytic continuous-time limit, equality of both fixed-phase records at the level of their Gaussian FI, and the internal excitations via a four-quadrature Lyapunov evolution. [Recorded numerical output](reservoirs_output.txt)
