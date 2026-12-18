# Checking the conditional probability examples

Run these commands from the repository root. All computations use synthetic inputs or analytic examples. No network access is needed for the checks. The reference version is CPython 3.12.16.

## Exact calculations and the nine-setting fit

```sh
python3 verification/exact.py
python3 verification/fit.py
```

[exact.py](exact.py) works with the cube roots of unity using integer pairs. It checks the Gram matrix of the nine Hesse projectors, the rank of the 45-setting interpolation system over the rationals, the pure-bit counterexample, the two filters and the squared overlaps $6/25$ and $2/9$. The log-rate and sampling illustrations use floating point.

[fit.py](fit.py) implements Section 5.2. It finds the best common value by exact intersection of intervals. The default example uses synthetic counts proportional to the model probabilities with one million trials per setting. The fit returns $3/4$ and zero empirical residual. With the specified filters and a significance level of 0.05, the resulting upper bounds are approximately 0.022883 on the deviation from the fit and 0.030510 on the difference between branches. The script also checks unequal weights, incompatible frequencies and a missing flag.

The 45-setting calculation tests the quadratic condition of agreement directly. The nine-setting calculation tries to fit **a single constant** using both the success and failure counts. If the selectors are proportional the two questions can have different answers.

### Using counts from a CSV

Supply nine rows in the order of the nine projectors. Each row must have the same positive total number of trials. The four counts are joint counts of the flag and the binary outcome. Use this exact header.

```csv
success0,failure0,success1,failure1
```

```sh
python3 verification/fit.py counts.csv --alpha 0.05
```

By default this reports a bound on the joint residual. Use `--specified-filters` only for the calibrated, exhaustive filters in Section 4.2. It adds the conditional bounds that use their known selection probabilities. The code cannot check the experimental design, preparation accuracy or independence assumptions from a counts file alone. A good fit cannot establish the interpretation of a probability as an objective chance.

## Matrix examples

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r verification/requirements.txt
.venv/bin/python verification/examples.py
```

[examples.py](examples.py) uses NumPy and a fixed seed. It tests the pulse, both flags, correlated upstream references, interpolation on 300 mixed states, 200 mixture-weight comparisons and 50 simulated fits checked by bisection. It also tests the example state assignments, disk radii and the common scores 0.760015779687 and 0.896744400753 in Table 1.

The numerical checks illustrate identities and error bounds. The optimization proof and its scalar certificates are in the [technical companion](https://github.com/basketktri-ux/fixed-path-readout-rigidity/tree/v1.0.0/verification).
