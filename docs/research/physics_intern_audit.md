# Physics-intern method audit

> **Status: research plan, not a result.**  This note is the surveyor/planner
> stage of an early bounded run with `deepseek-v4-pro`.  The final
> `deepseek-flash` run did produce `ANSWER.md`, archived in
> `physics_intern_answer.md`; the conventions and strategy below remain a
> research plan, not a validated derivation.  The deterministic pipeline is the
> authority for numbers.
>
> Reproduce with:
>
> ```bash
> python pipeline/research_query.py --dry-run
> python pipeline/research_query.py --max-iterations 8 --max-total-output-tokens 60000
> ```

# Conventions

Light curve: segment m has N time bins of duration Δt, exposure $T=N\Delta t$, and counts $x_{k,m}$. DFT: $A_{j,m}=\sum_{k=0}^{N-1} x_{k,m} e^{-2\pi i jk/N}$. Frequencies: $f_j=j/T$, $j=1,\ldots,N/2-1$, omitting the Nyquist bin unless stated. Leahy periodogram: $P_{j,m}=2|A_{j,m}|^2/N_{\mathrm{ph},m}$, where $N_{\mathrm{ph},m}=\sum_k x_{k,m}$ is the total counts in segment m. Averaged periodogram: $\bar P_j=(1/M)\sum_{m=1}^M P_{j,m}$. Model $S_j$ is the expected Leahy-normalized PSD at frequency $f_j$, in the same units as the periodogram. Single-segment distribution: $P_{j,m}\sim (S_j/2)\chi^2_2$, equivalently $\mathrm{Exp}(S_j)$. Averaged distribution: $\bar P_j \sim \mathrm{Gamma}(\mathrm{shape}=M,\mathrm{scale}=S_j/M)$. Gamma density: $\mathrm{Gamma}(x;k,\theta)=x^{k-1}e^{-x/\theta}/[\Gamma(k)\theta^k]$; mean $k\theta$, variance $k\theta^2$. Log-likelihood per bin: $(M-1)\ln\bar P_j - M\ln S_j - M\bar P_j/S_j - \ln\Gamma(M) + M\ln M$. Pure-noise Poisson floor: Leahy normalization gives $P_{\mathrm{noise}}=2$. Fractional-rms normalization: $P_{j,m}^{\mathrm{rms}}=P_{j,m}T/N_{\mathrm{ph},m}=2T|A_{j,m}|^2/N_{\mathrm{ph},m}^2$, with units $(\mathrm{rms}/\mathrm{mean})^2\,\mathrm{Hz}^{-1}$; its pure-noise floor is $2/R$, where $R=N_{\mathrm{ph}}/T$ is the mean count rate used in the normalization. If the light curve is background-subtracted or source-rate-normalized, use the source count rate; otherwise, use the total count rate and account for background. Lorentzian: $L(f)=A(\Gamma/2\pi)/[(f-f_0)^2+(\Gamma/2)^2]$, with $\mathrm{FWHM}=\Gamma$ and $Q=f_0/\Gamma$. Model comparison: $\mathrm{BIC}=-2\ln L_{\max}+k\ln n$, where $n$ is the number of fitted PSD bins and $k$ is the number of free parameters; define $\Delta\mathrm{BIC}=\mathrm{BIC}_{\mathrm{null}}-\mathrm{BIC}_{\mathrm{alt}}$, so positive ΔBIC prefers the QPO model. Bayes factor: $\mathrm{BF}=Z_{\mathrm{alt}}/Z_{\mathrm{null}}$. Per-tool significance p is a post-trial false-alarm probability. Independent method families include Fourier-domain PSD modeling, time-domain epoch folding, and wavelet or spectrogram methods; 'independent' means they do not share the same artifact source.

# Strategy

1. **Goal:** Establish whether an M-segment averaged Leahy-normalised PSD bin is Gamma-distributed with shape M and scale model/M, and obtain its exact log-likelihood.  
   **Depends on:** None.  
   **Approach sketch:** Derive the single-segment periodogram distribution from the underlying exponential/chi-square property, then use independence of M segments to obtain the averaged-bin distribution and corresponding log-likelihood.  
   **Validation strategy:** Verify the M = 1 limit reduces to the standard exponential/Whittle likelihood; check mean and variance are model and model²/M; confirm non-negative support and dimensional consistency.

2. **Goal:** Determine how the Poisson floor depends on count rate and normalisation, and state its exact form in Leahy and fractional-rms-squared-per-Hz units.  
   **Depends on:** Step 1.  
   **Approach sketch:** Analyse the Poisson-noise contribution to a periodogram bin and apply the normalisation transformation between Leahy and fractional-rms units.  
   **Validation strategy:** Recover the known Leahy floor and the inverse count-rate form in fractional-rms units; check consistency under the standard normalisation conversion.

3. **Goal:** Investigate whether a free FWHM for a Lorentzian QPO becomes degenerate or poorly identified when fitted against a steep red-noise continuum, and whether Q = f₀/FWHM removes that problem.  
   **Depends on:** None.  
   **Approach sketch:** Examine identifiability of the Lorentzian width parameter under continuum flexibility, including broad low-frequency Lorentzians and boundary behaviour.  
   **Validation strategy:** Compare parameter covariance or limiting behaviour for free FWHM versus bounded Q; check that Q separates coherence from centroid and gives physically meaningful limits without pre-assuming the degeneracy.

4. **Goal:** Determine what combined detection criterion—per-tool significance, model-comparison statistic such as ΔBIC or a Bayes factor, and agreement between at least two independent method families—protects against distinct false-positive sources.  
   **Depends on:** Steps 1, 3.  
   **Approach sketch:** Map likely false-positive mechanisms to evidence classes and formulate a conservative combination, including simulated-trial significance and separate continuum-plus-QPO model comparison.  
   **Validation strategy:** Check that the three conditions are non-redundant and that removing any one leaves a plausible failure mode unprotected; ensure the criterion does not depend on a single method family.

5. **Goal:** Identify three distinct false-QPO failure modes in X-ray light curves and associate one effective diagnostic with each.  
   **Depends on:** Step 4.  
   **Approach sketch:** Select failure modes from continuum misfit, noise/trials fluctuations, and instrumental/systematic effects; propose a diagnostic that specifically targets each mechanism.  
   **Validation strategy:** Verify each diagnostic is sensitive to its corresponding failure mode and would not reject a genuine narrow QPO; confirm the three modes are qualitatively distinct.

# Established Results (ER)

# Working Hypotheses (WH)

# Dead Ends

(None yet.)
