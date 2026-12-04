# T-0009 - Semaev point decomposition on cofactor-5 prime-field curves

Pure-Python 3 package (no third-party dependencies). Deterministic given --seed.

## Files
- eccore.py - field/EC arithmetic, Miller-Rabin + Pollard-rho factoring, BSGS point counting, cofactor-5 curve generation (p = 3 mod 4, #E = 5*r, r prime).
- semaev.py - S_3 (Semaev closed form) and S_4 (via resultant / nested S_3), property test, factor base, verified m=2 / m=3 decomposition.
- dlp.py - Pollard rho DLP (Teske r-adding walk, Floyd), dense mod-r linear solver.
- main.py - experiment driver, cost model, alpha fit, report + JSON.
- test_decomp.py - decomposer vs exhaustive brute force (m=2, m=3).

## Reproduce
```
python3 main.py --seed 20240609 --out results.json   # full experiment, prints tables + ===JSON_SUMMARY===
python3 main.py --quick                                # fast subset
python3 main.py --reproduce                             # stable booleans for automated checking
python3 test_decomp.py                                  # brute-force equivalence
```
`--reproduce` prints:
`{"e2e_dlp_recovered": true, "m2_b24_success_pos": true, "m3_b21_success_pos": true, "property_test_pass": true}`

## Headline finding
Over F_p the small-x factor base is one-dimensional (no Weil restriction), so relation collection costs Theta(p)=Theta(2^b) INDEPENDENT of the base size for both m=2 and m=3. Measured growth exponent alpha ~ 1.0 (m=2: 1.006, m=3: 1.08), versus Pollard rho's alpha ~ 0.5 (0.504). Semaev index calculus is strictly and increasingly slower than the generic method on these curves - the quantitative confirmation of the T-0007 obstruction.
