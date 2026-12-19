# Figure 5 (`fig_main_transients_grouped`) with a tau_d spread

**1. The spike at -1/tau_d becomes a band** (C and D; Results line 201:
"a tall narrow spike at -1/tau_d"). Pinned neurons sit at their own
`-1/tau_i`: at spread 0.1, -14.0 to -6.8 1/s (1st to 99th percentile -12.6
to -7.9). D's peak bin falls from 115 to 9.2 (single-timescale) and 69.2 to
8.4 (multiple-timescale). The sentence and the legend describe a spike that
is no longer there.

**2. D's dotted uniform disk is drawn at the nominal tau_d** (item 12;
saved with a text field `tau_d_nominal`). It is a reference, not the
network's bulk; the expected counts and "% outside" printed against it are
relative to the nominal disk.

**3. C's predicted edges.** The frozen-gain boundary is the level set
`R~(z) = 1` (item 10), drawn as a near-circle instead of a circle; the
active-adaptation edge uses the per-neuron dendritic factors. The caption's
`R(z) = |1 + tau_d z|` holds only for one tau_d.

**4. B (input steps), E and F** are unchanged in kind; E's and F's numbers
move as other realizations (P/S/W gains and excursion counts of the adapting
runs by 10 to 30 %: thresholded, finite-time quantities). A's worst-case
direction is that of the spread run's own transient_gain.
