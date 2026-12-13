# Weighted concavity and the location of spaced big-descent ratios

[Research draft](shape.pdf) · [LaTeX source](source/shape.tex) · [Exact peak calculator](support/peak.py)

Hold a distance from the right edge of the big-descent distribution fixed. For every spacing, the three residue classes of lengths have different limits. The largest value occurs in the class 2 modulo 3. Each class has a strictly rising and a strictly falling part with at most a two-point plateau at the top. The universal absence of such plateaux is open.

The paper gives a third-order tail expansion, a uniform approximation over all indices, an algebraic length profile of degree 101, a distribution for the rounding error, sharp discrete jumps and a formula for the counts of all seven possible drops. For each distance a the number of distinct selected lengths is c times a plus a bounded error, where 0.73626739 < c < 0.73626740. The earlier [adjacent-column preprint](https://github.com/8BitsOneByte/big-descent-ratio-peaks) supplies the base contour estimates.

This draft and its computer-assisted proof await independent review. The source of each mathematical dependency is identified in the paper. No third-party software or precompiled library is bundled.

The exact length sequence also admits a strictly concave interpolating sequence before lattice rounding. This gives an exact formula for the number of pairs of gaps at any separation with equal selected lengths. Section 8 derives the frequencies of all run widths, their inverse-cubic tail in the width variable, the collision probability and the limiting law of the longest run.

## Starting with a single case

Run the commands below in `support/`. These three need only the standard Python library.

```sh
python peak.py --distance 85 --gap 84 --exact
python peak.py --slack 257 --gap 85
python peak_tests.py
```

The maximizing lengths are 860 and 842. The calculator uses exact integer signs and returns both lengths if it finds a tie. The tests include 6,050 coefficient comparisons, 851 peaks checked against the polynomial tables and 15 witnesses of the possible changes.

For slack at least 25000 the second calculator tests two signs using ball arithmetic. Its floating-point estimate only proposes the location. It returns an inconclusive result if the intervals do not separate. In that case use the exact calculator. The tests include all 8333 gaps at slack 25001 and three spacings at distance 10 raised to the 50th power.

```sh
python fast_peak.py --slack 40917 --gap 1
python fast_tests.py
```

## Environment

The calculations used 64-bit Python 3.13, the packages in `requirements.txt` and Clang 19 with unsigned 128-bit integer support. Use ordinary Python with assertions enabled for all checks. Run `python -m pip install -r ../requirements.txt` in a fresh virtual environment. The C commands below assume an x86-64 system with 64-bit unsigned long long and 32-byte struct F. A compatible GCC or Clang can be used. On Windows use a shared DLL built by Clang and pass the DLL filename to the Python scripts. Do not use fast-math flags.

To typeset the draft, run `pdflatex -no-shell-escape -halt-on-error shape.tex` three times from `source/`. The included figure files are ready for compilation. File hashes are in `SHA256SUMS` at the top level.

## Arithmetic and analytic certificates

Run these from `support/`. The two audits check the manifests, small cases, independent finite sums and overlaps. Full regeneration is described below. In particular a checksum on a row does not by itself prove any sign.

```sh
python audit.py
python check_tables.py
python start.py
python tail.py
python endpoint.py
python elimination.py
python contour_constants.py
python weight_check.py
python height_check.py
python growth_check.py
python jump_check.py
python tilt_bounds.py
python tilt_check.py
python curvature.py
python frequencies.py figures-3000.npy
python envelope_bounds.py
python envelope_check.py
python widths.py figures-3000.npy
```

The resultant of total degree 107 loses a sixth power of the gap variable. The remaining degree-101 polynomial has an irreducible section at b = 2x + 3 modulo 443. The derivative and norm certificates use rational arithmetic and outward-rounded balls. Floating-point interpolations in location.py propose intervals or starting columns. The subsequent sign tests must succeed independently of those estimates.

## Full regeneration

Use fresh output names. The integer before the output file in the strip, height and growth programs is the worker count. In full_rays.py it comes last. Worker counts can be reduced to save memory. The strip checks read the first and last indices and the common strip width before the worker count. The CSV files contain counts and digests. Compare the generated rows after sorting by mode and index and ignoring elapsed time. For full_rays.py compare all columns in order.

```sh
python full_rays.py 3 60 new-rays-a.csv 3
python full_rays.py 61 450 new-rays-b.csv 6
python strips_cert.py 1 30 1802 4 new-strips-a.csv
python strips_cert.py 31 1802 1802 6 new-strips-b.csv
python height.py 1 100 1802 4 new-height-a.csv
python height.py 101 1802 1802 6 new-height-b.csv
python small_growth.py 1 1802 5 new-small-growth.csv
cc -O3 -fPIC -shared bracket.c -o bracket.so
python bracket.py 3000 3000 new-figures ./bracket.so
python order.py 25000 25000 new-order ./bracket.so
python jumps.py 25002 25002 new-jumps ./bracket.so
python tilts.py 25002 25002 new-tilts ./bracket.so
python envelopes.py 25002 25002 new-hull ./bracket.so
python bracket.py 100000 3000 new-brackets ./bracket.so
```

The full computation can take several hours. The four runs through 25000 or 25002 each need roughly 1 GB for their in-memory length table. They are intended as separate runs. The order, jumps, tilts and envelope checks retain all maximizing lengths up to their second argument while they run. The direct tests of integer tilts are additional checks on the stronger rounded concavity assertion. The last command retains the small triangle only, but performs 1,666,650,000 separate peak brackets. Compare the per-slack checksums with the supplied tables. The `.npy` file for the smaller triangle is sufficient to reconstruct the example table and both distribution plots. All code opens that file with pickle disabled.

Create a new empty directory `plots/` in `support/` and run

```sh
python figures.py figures-3000.npy plots
python tails.py plots
python widths.py figures-3000.npy plots
```

This generates examples.tex, lengths.pdf, tails.pdf and runs.pdf. Figure typography can differ across systems. The approximate plots are illustrations. The inequalities in the proof use the certified computations above.
