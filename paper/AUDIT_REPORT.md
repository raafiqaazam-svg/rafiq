# AzDebye manuscript audit (what was and was not done)

## Corrections made
1. SnSe case: text said the fit used the authors' supplementary values and a Gamma = 0.0653 check. Re-running showed the reported R2 = 0.97 comes from Gamma = 0 (no point defects), N term zero. Text rewritten; fits with Gamma = 0.0653 added (R2 0.87 off / 0.78 on).
2. Removed the claim that AzDebye reproduced the authors' curve (0.76 vs 0.75 W/mK at 325 K): not reproducible from the current files. Our parameters (vs 1728, Theta_D 173) differ from the authors' (1674, 145).
3. Ref 37 identified: Su et al., Research 2025 (DOI 10.34133/research.0962 from a press release; verify at publisher).
4. Table 1: unit of A in tau_DS stated (m2/s), flagged as phenomenological.

## Tests run (real engine)
Quadrature convergence, low-T T^3 and high-T 1/T limits, leave-one-out, forward/backward extrapolation, floor on/off. See AzDebye_audit_data.xlsx.

## Not done
- Full DOI verification of the 67 references (only ref 37 checked).
- Figs A-J, SVG/PDF export, highlighted-changes docx, reviewer Q&A document, novelty table, supplementary information.
- Ag2Se and BTS cases not re-audited in this session; bound-on R2 values for them are from the earlier run.
- Equations not visually verified in Word.
- Sensitivity/identifiability for SnSe not re-run (BTS correlation -0.99 is from earlier work).

## Addendum: independent re-implementation of the Su et al. (Research 2025) model (su_model.py)
Equations S12-S18 and Table S3 were implemented directly (U, N = beta*U, GB, PD, dislocation core + edge; precipitates not included because the radius R is not given).
- With Table S3 as printed (Burgers vector 11.6 A), kappa_L(300 K) = 0.13 and kappa_L(793 K) = 0.11 W/mK, i.e. far below the measured 0.83 and 0.21: NOT reproduced.
- Diagnostic only (not a fit): Burgers vector 4.19-4.46 A gives kappa(793 K) = 0.25-0.26 and f90 = 2.71-2.73 THz, but kappa(300 K) = 0.40-0.42 (measured 0.83) and f50 = 1.63-1.67 THz (figure shows 1.261).
- Conclusion: the supplementary parameter table cannot be used as authentic input for a reproduction. The 11.6 A value looks like a lattice parameter, not a Burgers vector. Not used in the manuscript.
