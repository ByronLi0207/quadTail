# Comparison software

These implementations have different accuracy criteria and input domains.
Interpret their reported errors and exit codes alongside the independent
reference. All calls target an upper tail.

| Implementation | Arithmetic and stopping rule | Evidence to retain |
| --- | --- | --- |
| CompQuadForm 1.4.4, Farebrother | Lower-tail series with an absolute accuracy parameter. The R wrapper returns one minus the computed CDF. It converts degrees of freedom to integers. | Returned probability, requested `eps`, `maxit` and `ifault`. A zero fault does not certify relative accuracy in a small upper tail. |
| CompQuadForm 1.4.4, Davies | Characteristic-function inversion with a prescribed accuracy and integration budget. Requires integer multiplicities in the R interface. | Returned probability, `acc`, `lim`, `ifault` and integration trace. Preserve a numerical zero as a zero. |
| mgcv 1.9-3, Davies wrapper | Characteristic-function inversion. The wrapper rounds degrees of freedom, forms the upper tail by subtraction on its Davies path, and can fall back to Liu's approximation. | Call one threshold at a time when recording diagnostics. With vector input the fault and trace refer to the final element only. A result from the fallback is an approximation with a nonzero fault. |
| gx2 1.6.1, Ruben | Accumulates upper-tail chi-square components directly. Uses positive scales derived from the smallest weight and a stopping threshold on omitted coefficient mass. Its finite series cap can yield a non-finite output. | Retain raw probability, term cap and the upstream error indicator. In this release the indicator multiplies omitted mass by the next chi-square **CDF**, so it is distinct from QuadTail's right-tail truncation bound. |
| gx2 1.6.1, ray with log precision requested | Gaussian directional integration. The sampled branch accepts a ray count and seed, and can return a negative base-10 log value for extremely small tails. Deterministic quadrature through dimension four uses basic precision in the multi-dimensional integrands. | Record branch, tolerances, requested ray count, random seed and raw value. Decode strictly positive values as probabilities and negative log-path outputs as base-10 logs. Flag a raw zero as underflow or a zero estimate. |
| BACH | Convolution of weighted chi-squares with one degree of freedom per weight. Repeat a weight for integer degrees of freedom. Batch mode accepts a relative target and reports an absolute error estimate beside the returned probability. | Use the batch `-e` target and specify `-c` to avoid rounded display odds dominating the comparison. Preserve the reported absolute error. The output path uses double-precision probabilities even though the convolution uses GMP. |

Primary references

- [CompQuadForm 1.4.4 reference manual](https://cran.r-project.org/web/packages/CompQuadForm/refman/CompQuadForm.html)
- [CompQuadForm Farebrother wrapper](https://github.com/cran/CompQuadForm/blob/1.4.4/R/farebrother.R)
- [mgcv Davies documentation](https://stat.ethz.ch/R-manual/R-patched/library/mgcv/html/psum.chisq.html)
- [gx2 1.6.1 distribution and interface](https://pypi.org/project/gx2/1.6.1/)
- [gx2 Ruben evaluation source](https://github.com/abhranildas/gx2-py/blob/780cb817069f3045d1c3e74bad4059f578da4387/gx2/_methods.py)
- [gx2 ray branch and log convention](https://github.com/abhranildas/gx2-py/blob/780cb817069f3045d1c3e74bad4059f578da4387/gx2/_ray.py)
- [BACH pinned source and interface](https://github.com/haplotype/BACH/tree/13f3643008d5f3ac3f3f570eba408d2db9e7469c)
- [Bausch's convolution algorithm](https://doi.org/10.1088/1751-8113/46/50/505202)
- [Application of BACH to linear regression](https://pmc.ncbi.nlm.nih.gov/articles/PMC6205752/)
- [Gamma-mixture count-mass bounds](https://arxiv.org/html/2611.08689v1#S3.SS3)

The mathematical distinction is the event bounded by the stopping rule.
The Gamma-mixture preprint bounds omitted count mass uniformly over
thresholds. QuadTail bounds the joint event that the count is omitted and
the variate exceeds the requested threshold. BACH establishes that relative
error control for this class of distributions already has precedent by
convolution. The ray method offers independent information deep in the
tail, with performance depending on dimension and its integration branch.

## Locked environment

`setup-comparisons.sh` builds the comparison environment locally.
It expects R 4.5.2 with its recommended mgcv 1.9-3 package,
CPython 3.13.14, uv, and a POSIX C and C++ build toolchain including
make, m4 and Perl. The Python validation environment installs the exact
versions in `requirements.txt`. The script verifies the archive checksums
for CompQuadForm, GMP and BACH before building them.

The BACH revision in the table is built from source against GMP 6.3.0.
The build script renames BACH's factorial table to resolve a C++ symbol
collision with the GMP header. The numerical code and parameters are
otherwise the upstream version. The build runs BACH's bundled test input
as a smoke test. BACH and GMP are downloaded as separate comparison
tools and are absent from the R package payload.
