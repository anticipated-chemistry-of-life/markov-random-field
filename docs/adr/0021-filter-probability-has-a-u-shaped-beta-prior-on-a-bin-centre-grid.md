# The filter probability has a U-shaped Beta prior on a bin-centre grid

The filter probability $\eta_{km}$ has the prior $\text{Beta}(a,b)$ with $a=b=0.5$ by default. The input is `--filter_proba_prior_parameters a,b`. The value lives on a byte grid with the bin centres $p_i=(i+\tfrac12)/255$ for $i\in\{0,\ldots,254\}$. The prior mass of bin $i$ is $F((i+1)/255)-F(i/255)$, where $F$ is the Beta distribution function. A filter probability starts at $i=127$, $p=\tfrac12$. The independent simulator draws the truth from the same bin masses.

## Why

**U shape.** The old prior was uniform on $\{0,\ldots,254\}/255$. A filter probability is shared by every species, and every run under one filter reads it. The runs of one filter are therefore not independent tests of one molecule. With one run, any symmetric prior gives the same evidence from a run with no detection. The prior matters for repeated runs under one filter. The chance of no detection in $n$ runs of a present molecule is $E[(1-p)^n]$. Under Beta(1, 1) it is $1/(n+1)$, which is 0.09 at $n=10$. Under Beta(0.1, 0.1) it stays near 0.4, which is 0.38 at $n=10$. A prior that puts mass near 0 lets many runs with no detection under one filter fit a present molecule. Those runs then do not show absence. The default 0.5 sits between these two cases.

**Grid, not a continuous type.** The filter probability is one value per (filter, molecule leaf). The Rosaceae run has 146,865 molecule leaves. A byte per element keeps the memory small. A continuous type needs more bytes per element.

**Bin mass, not density at bin centres.** The density of Beta(0.5, 0.5) is infinite at 0 and 1. The density at the bin centres near the ends is a poor measure of the mass of those bins, and the error is largest there. The bin mass $F((i+1)/255)-F(i/255)$ is exact for every bin, finite, and adds up to 1. The centres $(i+\tfrac12)/255$ are never 0 or 1, so no log term is infinite.

**Fixed $a,b$, not inferred.** About 900 molecules have data. Their filter probabilities are confounded with the field: a low filter probability and an absent molecule explain the same non-detections. The data cannot fix $a$ and $b$ well, and the prior would then be set by the model it is meant to constrain. $a,b$ are inputs with a sensitivity check instead.

## Tail numerics

The mass of bin $i$ is a difference of two values of the regularized incomplete Beta function $I$. For the upper bins, $I_x(a,b)$ is close to 1. A difference of two such values loses the mass of a tail bin. The identity $I_x(a,b)=1-I_{1-x}(b,a)$ gives the mass as $I_{1-i/255}(b,a)-I_{1-(i+1)/255}(b,a)$, a difference of two small numbers. The code uses this form for every bin that ends above 0.5. For Beta(0.5, 40) the top bin is about $10^{-70}$, where the direct difference gives 0.

The incomplete Beta function of coretools is accurate to about $10^{-8}$. The 255 masses therefore sum to 1 only up to that error, and the prior does not renormalise them. The Python simulator uses `scipy.special.betainc`, exact to machine precision. It splits the bins at 127 and 128, which differs from the C++ split and changes no value beyond that accuracy.

## Consequences

- Mixing risk. A filter probability with no data must cross the low middle of the prior to move between the ends. The proposal width adapts to the pooled acceptance rate, which filter probabilities with no data dominate. The end-to-end run checks this before real data use.
- Real-data runs repeat with $a=b=0.2$ and $a=b=1$ against the default, and compare the posteriors. `inference_rosaceae/run.sh` gives the procedure.
- The trace stores the byte index $i$. The probability is $(i+0.5)/255$.
- Changing $a,b$ changes what `simulate` draws, as for every prior that is not fixed from a file.

## Considered options

- **Uniform prior, as before.** Rejected. Under it, $n=10$ runs with no detection leave a present molecule only 0.09 likely, so the prior asserts absence.
- **Density at the bin centres.** Rejected. It is wrong near the ends, where the density is largest and the grid is coarsest.
- **Continuous $\eta$.** Rejected for memory, see above.
- **Infer $a,b$.** Rejected, see above. Revisit it when many more molecules have data.
