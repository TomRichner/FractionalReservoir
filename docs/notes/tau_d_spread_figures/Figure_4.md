# Figure 4 (`fig_main5_grouped`) with a tau_d spread

**1. The enlarged dots ("larger dots lie beyond the theoretical bulk") and
the table's counts measure the spread.** `fig_outlier_plane.m` marks a rate
eigenvalue when `abs(z - center) > 1.03 * radius`, against the nominal
circle (center `-1/tau_d`, radius `R_eff/tau_d`), in every direction. With
a time constant per neuron the bulk of `T^-1 (M - I)` is no longer that
disk: rows of fast neurons (small tau_i) stretch it to the left, where
`|1 + z tau_j|` is small. At spread 0.1 (fastmedium, 10 seeds):

| reference | marked | beyond 1.00 | null (chance) | right of center | right of zero |
|---|---|---|---|---|---|
| no adaptation | 4.2 -> 4.5 | 5.8 -> 6.4 | 1.7 -> 2.0 | 1.7 -> 1.7 | 0.5 -> 0.8 |
| single-timescale | 6.0 -> 7.3 | 10.8 -> 12.4 | 1.7 -> 2.7 | 2.3 -> 2.4 | 1.1 -> 1.0 |
| multiple-timescale | 5.5 -> 6.9 | 10.2 -> 11.9 | 1.5 -> 2.5 | 1.9 -> 1.6 | 0.5 -> 0.5 |

The new marks are on the left of the disk (the drawn marked dots go from
77 to 105, at about -20 1/s); the null count, which has no structure, rises
as much as the measured count. "Right of center" and "right of zero", the
counts the stability argument reads, do not move. A reader of a spread
figure would take the left-side cluster for outliers; they are not.

If a spread run is used, choose one: count and enlarge only right of the
center; count against the level set `R~(z) = 1` (item 3; already computed
by the stages as `taud_plane`); or label the column and legend "beyond the
bulk for the nominal tau_d" and say the left side is reshaped.

**2. The gray circle is the theoretical bulk for the nominal tau_d**, not
for the network drawn. The true boundary is the near-circular level set
`R~(z) = 1` (item 3), which differs from the circle by about 0.04 1/s on the
right at spread 0.1 and more on the left.

**3. The dots are the eigenvalues of `T^-1 (M - I)` itself** (item 2),
saved as the `_tau` fields; with one tau_d these equal `(lambda(M) - 1)/tau_d`.
The legend's "frozen-gain eigenvalues of the effective connectivity" then
means the Jacobian's, not M's rescaled. The rightmost rate differs from the
nominal map by 0.004 (median) but up to 4.6 1/s where two eigenvalues swap
order (reference, no adaptation).

**4. A band of dots on the real axis around -10 1/s** in the no-adaptation
panels: the pinned (zero-gain) neurons, each at its own `-1/tau_i` (-14 to
-6.8 1/s), where they were one point at -10.

Panels B to D are measured in units of W and do not depend on the time
constants (item 5); they move only through the trajectory (within 1 %).
