# An exceptional point strictly optimal for every finite observation time in a calibrated cascade

## Physical experiment and the comparator class

Two passive optical modes start in their vacuum at time zero. Three Markov vacuum channels have jump operators $\sqrt{\eta}\,a_1,\sqrt{\eta}\,a_2,\sqrt{\kappa}(a_1+a_2)$, with $\kappa,\eta>0$. Inject a coherent pulse $x(t)$ in port 1 on $[0,T]$ with total mean photon number $N=\int_0^T |x|^2\,dt>0$. Observe *only* port 2 on that same interval, with arbitrary measurement of all its temporal modes. The third port and final intracavity state are inaccessible. The rotating-frame optical model counts photons in a common carrier band. At fixed laboratory carrier the usual narrowband energy per photon is common. A comparison in exact joules over non-negligible relative optical bandwidth requires the frequency-weighted input norm. The two tunable bare mode frequencies $\delta_1,\delta_2$ range over the whole real line. The hardware implements directional coupling at the unperturbed operating point. In the annihilator basis its single-particle Hermitian Hamiltonian in angular-frequency units is

$$
 H_\theta=\begin{pmatrix}\delta_1&i\kappa/2\\-i\kappa/2&\delta_2\end{pmatrix}
 +\theta v\begin{pmatrix}0&1\\1&0\end{pmatrix},\qquad v>0 .
$$

The nominal drift $A=-iH_0-C^\dagger C/2$ has diagonals $-a-i\delta_j$, $a=(\kappa+\eta)/2$, upper off-diagonal zero and lower off-diagonal $-\kappa$. Thus every admissible detuning has **the same loss operators, probe energy, signal generator, ports and exact stability margin** $a$. A non-coalescent setting is precisely $\delta_1\ne\delta_2$. With coincident frequencies the drift is defective. The perturbation is generic for this EP: the eigenvalue splitting at coincidence is $2\sqrt{i\kappa v\theta-v^2\theta^2}$. The finite-time response below has an ordinary finite derivative.

## The finite-time optimum

**Theorem.** For every $T,N>0$, any equal-frequency setting, with an optimized coherent input pulse, has strictly greater accessible output QFI at $\theta=0$ than every distinct-frequency setting, even when each competitor separately optimizes its pulse and output measurement. The supremum over distinct-frequency settings equals the EP performance. Thus there is no nonzero performance margin against arbitrary detuning errors.

Let $r_j(s)=(s+a+i\delta_j)^{-1}$. The resolvent $R=(sI-A)^{-1}$ has these diagonal entries and $R_{21}=-\kappa r_1 r_2$. The accessed cross transfer is $-\eta R_{21}$. Its derivative is $i\eta (R H'_0 R)_{21}$, hence its impulse response, up to a constant phase $i$, has transform

$$
 \widehat K(s)=\eta v[r_1 r_2+\kappa^2(r_1r_2)^2].
$$

The outgoing field of a passive network driven by coherent and vacuum inputs is a product coherent state across all output modes. Tracing out the inaccessible ports or stopping at a finite time leaves an accessible coherent state. Its exact local QFI is $4\|K*x\|_{L^2[0,T]}^2$, reached by homodyne detection in the derivative temporal mode using a phase reference shared by all designs. Let $\mathcal K$ denote the causal convolution restricted to this finite interval. The optimum is $4N\|\mathcal K\|_{\rm op}^2$. No excitation or information from before time zero is charged to the measurement.

With equal detunings, varying the common detuning multiplies input and output by unitary carrier phases. The real positive kernel at common detuning zero, for $\tau>0$, is

$$
 K_0(\tau)=\eta v e^{-a\tau}\left(\tau+\kappa^2\tau^3/6\right).
$$

For unequal frequencies the inverse transform $g$ of $r_1r_2$ is the convolution of the two decaying rotating exponentials. Its integrand has nonconstant phase on every interval of positive length. The strict triangle inequality gives $|g(\tau)|<e^{-a\tau}\tau$ for every $\tau>0$. The ordinary triangle inequality applied to $g*g$ and then to $g+\kappa^2 g*g$ gives $|K(\tau)|<K_0(\tau)$. This compares every allowed detuning pair.

The restricted convolutions are compact Hilbert–Schmidt operators. If $\mathcal K\ne0$, its largest singular value is achieved by a unit pulse $x$. For $t$ after a positive-measure portion of its support, $|(\mathcal K x)(t)|<(\mathcal K_0 |x|)(t)$. Such times have positive measure since a nonzero $L^2$ pulse cannot be supported solely at the endpoint $T$. After integration this gives $\|\mathcal K\|<\|\mathcal K_0\|$. If $\mathcal K=0$ the inequality is immediate. As the detunings coalesce, the kernels converge uniformly on the fixed finite interval and the norms converge. This proves both the strict comparison with each device and the absence of a gap from their supremum. The condition in this hardware family is exactly equality of the two detunings.

## A symmetric detuning check

Write $\delta_{1,2}=\bar\delta\pm d$. Removing the common carrier, the sensitivity kernel is

$$
 K_d(\tau)=\eta v e^{-a\tau}\left[
 \frac{\sin(d\tau)}{d}+\kappa^2
 \frac{\sin(d\tau)-d\tau\cos(d\tau)}{2d^3}\right].
$$

The $d=0$ limit gives $K_0$. The program checks this expression against a finite difference of the *perturbed* transfer amplitude for a constant probe and compares optimized pulsed values on successively refined time meshes. The strict continuum statement is the integral proof above. The quantum comparison here allows arbitrary measurements with fixed coherent illumination statistics. Independently optimized non-Gaussian input states, alternative damping networks and changed signal embeddings define additional comparator classes. The stationary passive theorem addresses a different set of comparators and an ideal monochromatic illumination. [Stationary scattering](passive.md) · [General comparison](comparison.md).
