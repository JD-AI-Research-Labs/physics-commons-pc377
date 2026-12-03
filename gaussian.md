# Finite-time Gaussian comparison with the physical readout specified

The same drift can describe detectors with different output information. The calculation below starts with the complete quantum input–output model, propagates only to time \(T\), and traces out inaccessible coordinates before computing information. It gives polynomial comparator tests for finite Gaussian circuits, and an exactly solved continuous-time family with identical modal decay rates.

## From the Hamiltonian and reservoirs to measured moments

Use real canonical quadratures in paired order, \([x_i,x_j]=i\Omega_{ij}\), vacuum symmetrized covariance \(I/2\), and \(\Omega=\bigoplus\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)\). A linear Markov sensor with quadratic Hamiltonian, linear couplings and passive instantaneous port scattering has
\[
 dx=A x\,dt+B\,dW,\qquad dY=Cx\,dt+D\,dW .
\]
Here \(W\) includes all loss, gain and readout fields. Write \(dW=u(t)dt+dW_c\) with real mean \(u\) and Itô covariance \(\langle dW_c\,dW_c^T\rangle=(S+i\Omega_b/2)dt\), where \(S=S^T\) and \(S+i\Omega_b/2\succeq0\). A nondiagonal \(S\) allows simultaneous Gaussian field correlations and squeezing. A common bath is one shared input in \(B\) and \(D\), with its cross terms present throughout the calculation. An input field assumed independent of the sensor at time zero obeys the factorization used below. A finite Gaussian source or ancilla correlated with the initial sensor can be included in the initial state by augmentation.

Keep the full, square output scattering until all physicality checks have been made. With \(D\) orthogonal symplectic in these full port bases, the oscillator physical-realizability identities are
\[
 A\Omega+\Omega A^T+B\Omega_bB^T=0,\qquad
 \Omega C^T+B\Omega_bD^T=0,\qquad D\Omega_bD^T=\Omega_b.
\]
These identities implement commutator preservation and causal output nondemolition. In this canonical full-port setting they also characterize realization with a quadratic Hamiltonian and linear oscillator couplings. They must hold for the specified parameter family and its tangent. Annihilation–creation (Nambu) vectors can be converted to real canonical quadratures by adjoining all conjugate partners and retaining their actual commutation matrix. A commuting pair embedded in Nambu space must be treated as commuting observables of this larger system. Gain or an ideal squeezed input carries a physical bath or pump, whose resources should be specified identically for the comparator class. [James, Nurdin and Petersen, physical realizability of linear quantum stochastic models](https://arxiv.org/abs/quant-ph/0703150)

For finitely many accessible output modes put \(Z=\int_0^T F(t)dY(t)\) with a real matrix kernel, chosen to give \(\int F\Omega_b F^Tdt=\Omega_Z\). Detector filtering, collection inefficiency and independent detector ports are included before selection. Let
\[
 L_0=\int_0^T F(t)C e^{At}\,dt,\qquad
 L(s)=F(s)D+\int_s^T F(t)C e^{A(t-s)}B\,dt .
\]
For initial mean \(d_0\) and covariance \(V_0\) the exact detected moments are
\[
 d=L_0d_0+\int_0^T L(s)u(s)\,ds,\qquad
 V=L_0V_0L_0^T+\int_0^T L(s)S L(s)^T\,ds.                 \tag{1}
\]
A specified terminal oscillator readout appends rows of \(e^{AT}\) and \(e^{A(T-s)}B\) to \(L_0,L(s)\), respectively. A coherent force injected directly into the oscillator contributes its deterministic Duhamel term to \(d\). A colored Gaussian field from a finite linear source is covered by augmenting the dynamics. More generally one uses the full two-time covariance kernel in (1). The term \(F(s)D\) correlates direct detection noise with radiation that passed through the oscillator. Adding independent versions of these two noises would generally change the answer.

Differentiate (1) at the nominal parameter setting with the *actual* encoding in the Hamiltonian, couplings and initial conditions. For a varying drift, \(\partial e^{At}=\int_0^t e^{A(t-s)}(\partial A)e^{As}ds\). This remains finite at a finite-dimensional Jordan block. The resources of the chosen drive, source, bath and accessible ports are properties of the protocol and have to be fixed before taking this derivative.

## Computing output QFI and optimizing the allowed drive

Denote parameter derivatives by dots. On real symmetric matrices set
\[
 \mathcal M_V(G)=VGV-\tfrac14\Omega_ZG\Omega_Z^T .
\]
For a two-sided differentiable regular Gaussian model solve \(Vt=\dot d\) and \(\mathcal M_V(G)=\dot V\). The pointwise symmetric-logarithmic-derivative (SLD) QFI is
\[
 I=\dot d^T t+\tfrac12\operatorname{tr}(\dot V G).          \tag{2}
\]
One may use any solution on the range when \(\mathcal M_V\) is singular. To see the normalization, the SLD is \(t^T(Z-d)+[(Z-d)^TG(Z-d)-\operatorname{tr}(GV)]/2\). Wick contraction of its symmetrized product with the first two moments gives the stated two linear equations. Taking its mean square yields (2). For an optimal linear homodyne *mean shift* the squared local SNR per squared parameter shift is just \(\dot d^TV^{-1}\dot d\), with local-oscillator quadrature proportional to \(V^{-1}\dot d\). For a specific commuting Gaussian readout with mean \(m\) and nonsingular classical covariance \(W\), its full Fisher information includes \(\tfrac12\operatorname{tr}[(W^{-1}\dot W)^2]\) as well as \(\dot m^TW^{-1}\dot m\). The general QFI can require a non-Gaussian measurement. [Monras, *Phase space formalism for quantum estimation of Gaussian states*](https://arxiv.org/abs/1303.3682)

At a pure or partly pure point first test compatibility of the covariance equation. A smooth pure squeezed family has a nonzero, compatible tangent. A thermal mode with population \(n(\theta)=\theta^2\) has \(\dot\rho(0)=0\), hence pointwise SLD QFI zero, while its QFI at nonzero \(\theta\) is \(4/(1+\theta^2)\). Substituting a limiting mixed-state value would change the comparison. A one-sided population opening \(n=\theta\ge0\) has a derivative with probability entering the kernel at first order and no two-sided SLD satisfying the full tangent equation at zero. Specify a one-sided or finite-separation risk for such a task. [Šafránek, *Discontinuities of the quantum Fisher information and the Bures metric*](https://doi.org/10.1103/PhysRevA.95.052320)

Suppose the input covariance is fixed and only its coherent amplitude \(u\) is optimized, with \(\|u\|^2\le2N\) in the allowed drive modes. If \(\dot d=Mu\) and the covariance is drive-independent, the exact optimum equals the covariance term in (2) plus
\[
      2N\,\lambda_{\max}\big(V^{-1/2}MM^TV^{-1/2}\big).
\]
For unrestricted square-integrable drive shapes and a finite readout replace \(MM^T\) by the time-integrated Gram matrix of the derivative kernel restricted to the allowed inputs. For an offset \(\dot d=h+Mu\) maximize the single quadratic \(\|V^{-1/2}(h+Mu)\|^2\) on this same ball. With \(H=M^TV^{-1}M\) and \(g=M^TV^{-1}h\) a maximizing \(u\) satisfies \((\lambda I-H)u=g\), \(\lambda I-H\succeq0\), \(\lambda\ge0\) and \(\lambda(\|u\|^2-2N)=0\). These conditions also suffice by completing the square, including the singular case at the highest eigenvalue (take \(N>0\), and treat zero separately). For arbitrary **finite-mode Gaussian preparations** include their covariance in the resource budget. The mean occupation of \(m\) prepared modes is \((\operatorname{tr}V_{\rm prep}+\|d_{\rm prep}\|^2-m)/2\). A fixed resource source must remain parameter independent unless the source itself is part of the sensor.

Equation (1) concerns specified accessible modes. For the entire accessible field on \([0,T]\) take an increasing exhaustive orthonormal set of temporal modes. Their QFIs increase to the full field QFI for a normal Fock-state model with trace-norm derivative. Indeed QFI is the supremum of \(2\operatorname{tr}(\dot\rho O)-\operatorname{tr}(\rho O^2)\) over bounded self-adjoint scores. The union of the finite-mode observable algebras is strongly dense in the full Fock algebra, since it contains a strongly dense set of Weyl operators and the Fock representation is irreducible. Bounded strong approximants give convergence of both trace pairings. Ideal nonvacuum white noise on infinitely many bandwidth modes can require a different representation or yield infinite information. Use specified bandwidth or the appropriate field-state regularity before interpreting a finite list as a full-output result.

## An algebraic comparison without a search over quantum measurements

For an output with regular tangent, define the real polynomial in a vector \(t\) and symmetric matrix \(G\)
\[
 J(t,G)=2\dot d^Tt-t^TVt+
    \operatorname{tr}(\dot V G)-\tfrac12\operatorname{tr}\big(G\mathcal M_V(G)\big).
                                                               \tag{3}
\]
Its maximum is attained and equals (2). This follows by quadratic completion on the range of the positive semidefinite Gaussian covariance operator. At singular but compatible tangents null directions do not change the maximum. Equation (3) eliminates both the measurement search and any divisions by small symplectic eigenvalue differences.

For an exact finite collision model, give each sample of the dynamics as a real symplectic transformation on the memory, fresh physical ancillas and emitted modes. Impose \(S_j\Omega S_j^T=\Omega\), differentiate the given parameter embedding, multiply the steps and retain the accessible rows. This yields polynomial recursions for \(d,V,\dot d,\dot V\) in the supplied matrices and tangents. Mixed Gaussian ancillas and correlated finite inputs are admissible through the uncertainty inequalities. Equivalent reduced Gaussian channels require the completely positive noise constraint and enough joint data to propagate accessible outputs and their correlations. Entries can also be rational with denominators known to be nonzero. Express energies, pole-radius bounds, allowed pumps, ports and coupling constraints by the specified semialgebraic conditions. Non-coalescence of the chosen drift block can be encoded by a complex diagonalization \(AS=S\Lambda\) with diagonal \(\Lambda\), \(\det S\ne0\), splitting real and imaginary parts. This includes diagonalizable repeated poles.

For a fixed EP score \(f\), a regular non-EP comparator meets or beats it exactly when the following **finite real-polynomial feasibility** problem has a solution:
\[
 \text{physical comparator and allowed probe variables},\quad
 t\in\mathbb R^{2m},\ G=G^T,\qquad J(t,G)\ge f .              \tag{4}
\]
A witness gives a comparator and a quadratic score. Emptiness proves pointwise strict superiority. For a positive margin require some \(\delta>0\) for which all admissible variables satisfy \(J(t,G)\le f-\delta\). With algebraic constants these are decidable by real quantifier elimination. This conclusion covers the specified finite semialgebraic experiment, including optimization of bounded-energy Gaussian covariance matrices. A finite-time continuous drift depending on design variables generally brings in matrix exponentials. Its moment test (1)–(3) is still exact, but treating time-step samples as independent semialgebraic variables could enlarge the comparator class. A continuous-time certificate there requires a separate analytic bound or rigorous enclosure.

## A continuous Markov class solved at all non-EP detunings

Consider two passive bosonic memory modes. Use one fixed observation time \(T>0\), vacuum baths, and a coherent population at most \(N>0\) in mode 1 only. The first terminal memory mode is extracted by the same parameter-independent, lossless readout swap for each design. The second terminal mode and all loss outputs are inaccessible. The nominal annihilation drift and the weak encoding are
\[
 A_q=\begin{pmatrix}-a+iq&b\\0&-a-iq\end{pmatrix},\qquad
 A_{q,\theta}=A_q+\theta\begin{pmatrix}0&-1\\1&0\end{pmatrix},
 \qquad a>0,\ q\in\mathbb R .
\]
The nominal eigenvalues both have decay rate \(a\) at every detuning. The coefficient of the unknown Hamiltonian perturbation is identical. Passive realizability in this directional architecture is precisely \(|b|\le2a\): choose annihilation couplings \(L\) satisfying \(L^\dagger L=-(A_q+A_q^\dagger)\), vacuum quantum noise \(-L^\dagger dB_{\rm in}\) and output \(dB_{\rm out}=Lx\,dt+dB_{\rm in}\) (here \(x\) denotes the column of annihilation operators). The one-particle Hamiltonian is \(i(A_{q,\theta}-A_{q,\theta}^\dagger)/2\). Total coupling \(\operatorname{tr}L^\dagger L=4a\) is fixed. At a fixed \(b\) the entire bath coupling can be identical at every \(q\). In particular \(b=2a\) uses the single common jump proportional to \(x_1-x_2\). No incoherent gain noise or hidden output is harvested.

The accessible state remains coherent with amplitude \(\alpha[e^{A_{q,\theta}T}]_{11}\). At the operating point its derivative is \(\alpha g(q)\), where direct Duhamel integration gives
\[
 g(q)=b e^{-aT}\int_0^T e^{iqt}\frac{\sin(q(T-t))}{q}\,dt,
 \qquad g(0)=b e^{-aT}T^2/2 .
\]
The optimum coherent-probe QFI is \(4N|g(q)|^2\), attained by homodyne in the derivative quadrature. For \(q\ne0\), \(|\sin(qs)|<|q|s\) for every \(s>0\). For \(q=0,b=0\), the repeated pole is semisimple and the derivative is zero. It follows that the defective design \(q=0,b=2a\) attains
\[
 f_{\rm EP}=4Na^2T^4 e^{-2aT}
\]
and strictly beats every diagonalizable comparator in the entire displayed class, even allowing \(b\) to vary over the whole passive disk. The two eigenvalues at this EP respond as \(-a\pm\sqrt{b\theta-\theta^2}\). The precision proof uses the output derivative and its vacuum covariance. If both input or output modes, a different initial probe state or arbitrary two-direction couplings are permitted, a fresh comparison is required.

As \(q\to0\) through nonzero values with the same \(b=2a\), the QFI tends to \(f_{\rm EP}\). Thus the strict pointwise result has zero gap over this dense comparator family. If the comparator must satisfy \(|q|\ge q_0>0\), let \(u=\min(1,q_0T/2)\) and \(\eta=\sin(u)/u<1\). For \(s\ge T/2\) the magnitude of \(\operatorname{sinc}(qs)\) is at most \(\eta\), by monotonicity on \([u,\pi]\) and the bound \(1/\pi\) on subsequent lobes. On the first half use the bound one. Integration gives the uniform certificate
\[
 I_{\rm nonEP}\le f_{\rm EP}\left(\frac{1+3\eta}{4}\right)^2<f_{\rm EP}.
\]
This example makes explicit which physical constraints enforce its strict comparison.

## An all-probe finite-time theorem for the same readout

Keep the same passive dynamics, nominal decay rates, time, single accessible signal input, selected terminal output, and vacuum in the other input modes. Allow **every** signal state with mean photon number at most \(N\), any parameter-independent ancillary reference, and any joint measurement of that reference and the terminal output. There is one use of the sensor, with the signal loaded before the interrogation. The reduced signal channel is the single-mode vacuum attenuator with possibly complex amplitude
\[
 t_\theta=[e^{A_{q,\theta}T}]_{11},\qquad t_0=e^{(-a+iq)T},\qquad
 t'_0=g(q),\qquad 0<|t_0|^2=e^{-2aT}<1 .
\]
This follows from passive linear input–output evolution: all coefficients other than that of the loaded signal combine into a vacuum annihilator of squared amplitude \(1-|t_\theta|^2\). The channel characterization holds for non-Gaussian input states.

**Theorem.** For positive integer \(N\), the exact all-probe optimum of the EP at \(q=0,b=2a\) is
\[
 I^{\rm all}_{\rm EP}=\frac{4Na^2T^4 e^{-2aT}}{1-e^{-2aT}} .
\]
The Fock input \(|N\rangle\) and photon counting on the first terminal output attain it. Every diagonalizable comparator in the stated class has a strictly smaller supremum even with the same arbitrary probe and ancilla freedom. For noninteger \(N>0\) the same result holds if a parameter-independent, accessible classical preparation flag is allowed to all parties.

**Bound for a complex attenuation tangent.** A one-particle Stinespring column can be taken as \(v_\theta=(t_\theta,e_\theta)\) with \(|e_\theta|^2=1-|t_\theta|^2\). The phase of the unobserved environment coefficient is free. Choose it throughout a neighborhood of the nominal value so that \(e_\theta^* e'_\theta=-t_\theta^* t'_\theta\); its real part already holds by normalization, and the imaginary part is a scalar differential equation for the environmental phase. The chosen \(v\) therefore has \(v^\dagger v'=0\) and \(\|v'\|^2=|t'|^2/(1-|t|^2)\). For a Fock input with \(n\) photons the lifted isometry emits \(n\) photons in one mode \(v\). Its derivative puts one photon into the orthogonal direction \(v'\) and has norm squared \(n\|v'\|^2\), with zero overlap with the original vector. For an arbitrary pure signal–reference input expand it as \(\sum_n |n\rangle|r_n\rangle\). The output vectors and their derivatives remain in their corresponding total optical number sectors, including when the reference vectors overlap. Thus the purified QFI is \(4\sum_n n\langle r_n|r_n\rangle\,\|v'\|^2\). This step only requires finite mean number. Indeed near the operating point the derivative norm in each sector is bounded uniformly by a constant times \(\sqrt n\), justifying norm differentiation of the sum by the finite first moment. Purify any mixed input and discard the environment to obtain
\[
 I^{\rm all}_{q,b}\le \frac{4N|g(q)|^2}{1-e^{-2aT}} .          \tag{5}
\]
The freedom to rephase the environment is the usual purification method for noisy metrology. The pure-loss radial optimum is known in energy-constrained loss sensing. [Escher, de Matos Filho and Davidovich](https://www.nature.com/articles/nphys1958) · [Nair, *Quantum-limited loss sensing*](https://arxiv.org/abs/1804.02211)

**Accessible equality and strict comparison.** At the stated EP, \(t_0\) and \(g(0)\) are real. With \(n\) incident photons, counting the output gives a binomial law with success probability \(\eta_\theta=|t_\theta|^2\). Its classical Fisher information is \(n(\eta')^2/[\eta(1-\eta)]\). Here \(\eta'=2t_0g(0)\), which saturates (5). For noninteger \(N\), prepare the two adjacent Fock numbers with probabilities chosen to average to \(N\). Record which was prepared and retain that parameter-independent bit. The joint classical Fisher information is the probability-weighted sum of the two binomial informations. This attains the claimed value without a superposition of different photon numbers. If no classical preparation record is permitted, (5) remains an upper bound and the integer case remains attained.

At every \(q\ne0\) the strict Duhamel inequality above gives a smaller right-hand side of (5). At \(q=0,b=0\), even a general input has zero information because \(g=0\). Thus semisimple repeated poles are included. The separated-detuning bound with factor \([(1+3\eta_{\rm sinc})/4]^2\), where \(\eta_{\rm sinc}=\operatorname{sinc}(\min(1,q_0T/2))\), also applies to the all-probe optimum. Without a separation constraint the non-EP supremum over the entire class equals the EP value, since the *attainable* Fock-counting information converges to it as \(q\to0\) at fixed \(b=2a\). The restriction to the one loaded mode and to the one detected terminal mode, together with the angle perturbation and the calibrated passive triangular architecture, is part of this theorem.

## Relation to the motivating studies and reproducibility

Lau and Clerk analyze coherent drive and optimal detected noise under a circulating-photon constraint, including nonreciprocal non-EP alternatives. Loughlin and Sudhir show signal–noise cancellation for their phase-insensitive settings and also discuss phase-sensitive gain. Wiersig and Rotter identify enhancements in coherent passive scattering for particular matched decay-rate comparisons. Wang and colleagues use a common reservoir and a quantum-mechanics-free Nambu embedding. The common-jump triangular example above uses ordinary passive annihilation dynamics and a terminal pulse readout. Its comparison class and resource count are specified separately from each of those results. [Lau and Clerk](https://arxiv.org/abs/1805.11760) · [Loughlin and Sudhir](https://arxiv.org/abs/2401.04825) · [Wiersig and Rotter](https://arxiv.org/abs/2603.10614) · [Wang et al.](https://arxiv.org/abs/2611.22125)

Run `python3 -IB verify_gaussian.py`. The [reference output](gaussian_output.txt) checks a correlated two-mode state against its unsqueezed thermal-coordinate QFI, a pure-state score, a rank-changing point, the continuous-time example against an independently differentiated two-by-two matrix exponential, and the all-probe bound against numerical derivatives of the full binomial count distribution. The numerical sampling illustrates the bound. The inequality above covers the full parameter interval.
