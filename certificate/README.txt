Reproducing the simplified RAA bounds
====================================

Run with Python 3 (the recorded verification used Python 3.12.14):

    python -m pip install -r requirements.txt
    python reproduce.py

The only external dependency is mpmath 1.3.0. The verifier does not
sample random codes and does not require a numerical optimizer.

The five checks run in this order:

1. verify_entropy.py: replay all 704 interval corner checks for the 176
   stored rectangles in entropy_leaves.json, and verify coverage of all
   568 required grid cells with exact rational arithmetic. The stored
   approximate estimates are ignored. Every upper interval endpoint
   must be strictly negative at 65-decimal-digit precision.

2. verify_medium_weights.py: use an integer polynomial recurrence and
   exact fractions to prove the uniform sums over weights 9 through
   511 are below 2^(-34) for r=3 and 2^(-83) for r=4.

3. verify_closed_return.py: independently compare the new closed return
   probabilities with an integer walk recurrence through h=160. Also
   check the telescoping identity exactly and compare both expressions
   for the final-weight probability for h=3..16, N=h..2h and all L.
   This is an additional implementation cross-check; the manuscript
   gives a mathematical proof of the closed formula for every h.

4. verify_r2_noise.py: prove all nine repetition-two bounds exceed
   0.0114 using exact fractions, and certify the noise-weight ceilings
   at lambda=100 using interval arithmetic.

5. finite_bounds.py: recompute all 27 upper bounds for the paper's
   parameter grid. Binomial coefficients and ratios are exact. The
   nonnegative intermediate quantities S(h) and the summands of W_h
   are rounded upward to multiples of 2^(-512). All later operations
   preserve the direction of the bounds. Medium and large weight
   contributions are included, and the final comparison with 2^(-21)
   uses exact fractions. Decimal strings are upward-rounded displays.

Outputs overwritten by reproduce.py:

    results.json                     all 27 component decompositions
    r2_noise_results.json            exact lower bounds and noise checks
    entropy_verification_result.json replay result and rectangle SHA256
    verification_summary.json        return codes and output of all checks
    VERIFICATION_ENVIRONMENT.json    versions and input SHA256 values
    reproduction.log                 readable output from the complete run

entropy_leaves.json is fixed input and is never modified by the replay.
All scientific parameter choices and formulas appear in the manuscript.
The artifact is a computer-assisted certificate, not a proof-assistant
formalization; independent mathematical and implementation review remains
possible and appropriate.
