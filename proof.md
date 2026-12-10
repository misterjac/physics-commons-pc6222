# A three-setting click test on electron-heralded optical paths

## Apparatus and measured events

Collect two spatial paths conditioned on the same electron-energy selection, using a fixed coincidence window. Each path may contain an unknown number of spectral, temporal or polarization modes. A lossless, mode-matched path analyzer either measures the original paths (Z), or recombines them at a balanced splitter with relative phase 0 (X) or π/2 (Y). This realizes the three Pauli axes on the path degree of freedom, with identity on the accepted internal modes. Use two on/off detectors at all settings. The denominators include every selected electron, including two-detector silence. Choose the setting independently of the source and optical outcomes.

For b=Z,X,Y let q_b be the probability both detectors click. At X and Y let Δ_b be the probability only the positive output clicks minus the probability only the negative output clicks. Let v be the vacuum (no-click) probability at Z. Define

$$
u_X=[|\Delta_X|-q_Z-q_Y]_+,\qquad
u_Y=[|\Delta_Y|-q_Z-q_X]_+ .
$$

Then the two paths have **negative partial transpose** whenever

$$
u_X^2+u_Y^2 > 4v q_Z . \tag{1}
$$

There is no photon-number cutoff. A separable source cannot pass this test. All probabilities refer to threshold measurements of one common optical state, which may be the state after fixed local losses. Uniform mode-independent detector inefficiency can commute through the passive analyzer into local loss before the settings. Unequal path preparation losses are unrestricted. For unequal or setting-dependent readout efficiencies, backgrounds, timing drift or mode mismatch the experiment must establish compatible intervals for the common-state probabilities before using (1). Entanglement of the locally attenuated state implies entanglement before that attenuation.

## Bounding every multiphoton sector with those same detectors

All measurement operators commute with total photon number. Let m be the probability of two or more photons in the detected optical state. For a fixed number N≥2, describe the photons in first quantization and pick a pair uniformly. The reduced path state of this pair is a two-qubit density matrix after tracing out the other photons and all internal labels. In any setting, if the pair gives different outputs then the entire N-photon event is a double click. For the two path qubits, the three disagreement projectors sum to

$$
\sum_{b=X,Y,Z}\frac{I-\sigma_b\otimes\sigma_b}{2}=2I-S\ \succeq I ,
$$

where S interchanges the path qubits. Hence m ≤ q_X+q_Y+q_Z. This step covers distinguishable internal labels and arbitrary bosonic states. The coefficient is attained with two photons prepared in the same pure path state. The Z and X coincidences alone can both vanish for a two-photon superposition (|2,0⟩+|0,2⟩)/√2. Counting only one basis, or only these two bases, cannot replace the three-basis tail bound.

Let z = ∑_j ⟨1_{Aj},0|ρ|0,1_{Bj}⟩, using matched orthonormal internal modes. In the one-photon sector Δ_X and Δ_Y contribute 2 Re z and ±2 Im z respectively. Vacuum contributes zero. In the multiphoton sector a same-setting double click contributes zero to Δ_b. Its entire contamination is bounded in absolute value by m−q_b. Therefore 2|Re z|≥u_X and 2|Im z|≥u_Y. This also accounts for arbitrary higher-number coherences, since these measurements conserve total number.

## Partial transpose on the full optical state

For r internal modes take the unnormalized vector Ω = ∑_j |1_{Aj},1_{Bj}⟩. The compression of ρ transposed on path B to vacuum and Ω/√r has vacuum entry v, off-diagonal entry z/√r (up to conjugation), and second diagonal t/r. Here

$$
t={\rm Tr}(S_{\rm int}\rho_{11})\leq {\rm Tr}(\rho_{11})\leq q_Z .
$$

The first equality follows by transposing the matrix elements of |Ω⟩⟨Ω|. The operator becomes the swap S_int on the subspace with exactly one photon in each path. The identity on this subspace dominates the swap. If the partial transpose is positive, its compression gives |z|² ≤ v t ≤ v q_Z, which proves (1). For infinitely many internal modes, take finite partial sums in Ω and let the number of terms grow. The series defining z is absolutely convergent by positivity and Cauchy–Schwarz on the two one-photon marginal diagonals. The finite projected swap still has operator norm one, so the same test applies.

If an upper bound r on the internal mode dimension is physically justified, (1) also gives the quantitative negativity bound

$$
{\cal N}\ \geq\
\left[\frac{\sqrt{(v-q_Z/r)^2+(u_X^2+u_Y^2)/r}-(v+q_Z/r)}2\right]_+ .
$$

This follows by the variational principle on the two-dimensional compression. Increasing either diagonal and decreasing the off-diagonal modulus only weakens its negative eigenvalue. Zero-padding unused modes implements a known upper bound on r.

## Why the number of hidden modes matters for a quantitative claim

Fix 0<p≤1. Mix the vacuum with weight 1−p and, with total weight p, a uniform incoherent mixture of (|1_{Aj},0⟩+|0,1_{Bj}⟩)/√2 over r orthogonal internal labels. Every path-only interferometer and internal-mode-insensitive detection scheme on a single copy gives the same statistics for all r. Each photon has the same reduced path state. All three q_b vanish, v=1−p, Δ_X=p and Δ_Y=0. Partial transpose has exactly one negative eigenvalue. Its magnitude is

$$
{\cal N}_r=\tfrac12\big[\sqrt{(1-p)^2+p^2/r}-(1-p)\big].
$$

Yin and van Enk derived this state family with arbitrary normalized one-photon weights λⱼ and vacuum weight 1−p. Their Eqs. (50)–(52) give purity (1−p)²+p²Σλⱼ² and logarithmic negativity log₂(p+√purity). Converting with N=(2^E_N−1)/2 and substituting λⱼ=1/r gives exactly the ordinary negativity above. We use their equal-weight family as a saturating example for our three-setting click bound and as a demonstration of what the path-only data can determine. [Yin and van Enk, Eqs. (50)–(52)](https://doi.org/10.1103/PhysRevA.77.062333)

Indeed the only possibly negative block couples vacuum to Ω/√r. This family attains the quantitative bound above and its negativity tends to zero as r grows. Even perfect one-photon interference and vanishing coincidences need not provide a strictly positive, mode-independent lower bound on negativity from these data. Equation (1) still certifies its sign.

## Finite samples

For independent trials within each setting, predeclare a total failure probability α and the three settings. Use simultaneous confidence intervals for the six means (v, three q values, two signed imbalances). For a [0,1] indicator use a two-sided Hoeffding radius √(log(12/α)/(2n_b)); for the [−1,1] imbalance double that radius. A union bound gives simultaneous coverage of at least 1−α. Replace the three q's and v by upper limits and each |Δ| by the smallest magnitude in its interval before checking the strict inequality. Tighter simultaneous multinomial intervals can use the same substitution. A phase chosen adaptively requires an independent test sample or simultaneous phase coverage.

The supplied program uses rational arithmetic and a variance-sensitive alternative. For the eight probabilities v, q_Z,q_X,q_Y and the two exclusive single-click probabilities in each of X,Y, put δ=α/8. Chebyshev gives nδ(f−p)²≤p(1−p) except with probability at most δ for an observed bin frequency f. Solve the quadratic in p with an outward-rounded discriminant. For p=0 or p=1 the observations are deterministic. Subtract the exclusive-bin intervals to bound the absolute imbalance, then apply (1). Simultaneous coverage holds by a union bound even though the counts at a common setting are dependent. This variance-sensitive interval is conservative.
