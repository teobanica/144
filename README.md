# On the laser cooling of terbium atoms

Use Python 3.10 or later with SymPy, NumPy and SciPy. Tested with Python 3.12,
SymPy 1.14, NumPy 2.3.5 and SciPy 1.17.0. From this folder run

    python check.py
    python extra.py
    python switch.py
    python pulses.py

Assertions must be enabled. Only tb.csv is read. The scripts print the tables, 
witnesses and sensitivity scenarios, and check exact rational identities.
Rounding is for display. The cycle-survival examples use floating point.
All data needed to run it are included. No network connection is used.

## Input

The file tb.csv is a numerical extraction of the NIST ASD version 5.12
neutral Tb levels table (retrieved 26 December 2026).

A. Kramida, Yu. Ralchenko, J. Reader and NIST ASD Team, NIST Atomic
Spectra Database, version 5.12 (2024). https://doi.org/10.18434/T4W30F

[Level query](https://physics.nist.gov/cgi-bin/ASD/energy1.pl?biblio=1&conf_out=1&j_out=1&lande_out=1&level_out=1&perc_out=1&spectrum=Tb+I&term_out=1)

There are 251 nominal rows with numerical energies from 0 to 23107.25
inverse centimetres inclusive. Filter by energy across the table because
term blocks are grouped. Use the degree sign in the term for odd parity,
inheriting the term on continuation rows. Tentative entries are retained.
The columns give energy divided by hc in inverse centimetres, twice J, an
odd parity indicator, and a flag for a question mark on the energy itself.
Other assignment uncertainties are not encoded. Energies are used at their
printed values. The last included row (23103.41) follows the upper level in
the online ordering. The code sorts numerically.

## Interpretation

The directed graph is deliberately permissive. Its edges satisfy parity,
angular momentum and energy tests. No empirical line strengths, lifetimes or measured
recapture fractions are used in the graph. The original graph extrema refer to completed
electric dipole cascades from F'=10. The common-frequency approximation is
relaxed only in the sensitivity calculation. Its frequency bounds and the
cycle loss benchmark are examples, not measured Tb parameters.

check.py computes the transition probabilities with Wigner 6j symbols.
It independently constructs the angular modes by Gram-Schmidt, checks their
action, compares the extremal paths with explicit matrix products, and checks
the three minimum recursions. Repeated angular sequences are counted with
multiplicity for the electronic path totals, never as probability weights.

## Cascade and spectroscopic checks

extra.py imports check.py. It extends the graph to count possible magnetic
dipole steps and verifies the 0 to 11 step minima, including the first
attainment of 19/80. It checks the normalization of the deorientation factors,
the holmium comparison, the frequency sensitivity bounds and the repumping
calculations. The printed decimal shifts and frequency offsets use the A and B
constants (MHz) in sections 7, 10 and 12. The example at 23107.25 uses calculated constants. Level energies label the transitions.
The spin assignment at 23147.92 is conditional. This level is above the
cooling level and never enters the return graph.

The strength illustrations use double precision. They exclude the initial
direct edge and retain competing exits, including traps. The first run uses
unit strengths. The next 400 use independent squared real Gaussians drawn
by NumPy default_rng(1).chisquare(1, ...), in order of increasing initial
then final energy among the outgoing edges of vertices with a route to the
ground. The calculation propagates probabilities, without sampling paths.
The delays and blackbody examples are separate model checks. No fit to
terbium branching data, laser spectrum or trap acceptance is made.

## Polarization switching and the proposed measurement

switch.py imports check.py. It checks the Clebsch–Gordan blocks, the 595/3
intensity ratio, the complementary projectors, their sensitivity to the
relative phase, the first-emission bounds, the unpolarized example, the
three separate pulses, spectral offsets and weak line profiles. Rational
upper bounds on no-emission probabilities and finite-wait errors use positive
Taylor terms and integer square roots. The remaining matrix exponentials
and numerical tables use double precision. The 7.4e7 per second rate from
Hancox's absorption table sets an illustrative scale only. None of the pulse
examples requires treating it as a measured total decay rate.

pulses.py imports switch.py and uses SciPy's sparse matrix exponential
action to evolve the 49-state density matrix with two additional scalar
counters for success and loss. All times are in units of 1/Gamma. The
renormalized drive is held fixed across the sensitivity runs. The b=0
case is a mathematical limiting check with recycling switched off.
For a completely mixed input, compare repeated circular polarization with
a reversal at relative phase changes 0, pi/2, pi and an extra check at
0.37 pi. The code checks trace, positivity within numerical tolerances,
the phase law, the branch ratio and the analytic bounds. D is the fraction
outside F=7,8 at readout and includes loss. P9 is the fraction in F=9.
The model excludes all other laser couplings, collisions, Zeeman and
Doppler shifts, motion and delayed return from other electronic levels.
The weak off-resonance estimates in switch.py are separate diagnostics.

