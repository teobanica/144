# On the laser cooling of terbium atoms

**Banica 2.2 and Chat 6.3** (December 2026)

[Read the paper](144.pdf) (32 pages) · [LaTeX source](144.tex) · [Code and data](code144/README.md)

## Can the same light excite a returning atom?

The proposed 432.643 nm cooling line of terbium addresses the ground hyperfine level $F=9$. After an atom emits several photons and returns to the electronic ground state, what fraction of the time does it reach that particular level?

[Theorems A and B](144.pdf#page=2) give sharp bounds without requiring the relative weights of the electronic paths. Starting from $F'=10$, we consider electric dipole cascades with a common frequency factor for each electronic line.

| Route back to the ground state | Fraction reaching $F=9$ among completed returns |
| --- | ---: |
| Exactly three emissions | 96.16% to 98.62% |
| All indirect paths on the tabulated terbium level graph | 70.53% to 98.62% |

The path that attains the lower bound on the graph takes 21 emissions. Its actual frequency depends on branching rates that the level energies alone cannot determine.

## A test with two pulses

Near 433.84 nm, two laser frequencies can excite atoms from $F=7$ and $F=8$ to the same upper level. At a particular intensity ratio and fixed relative phase, [reversing both circular polarizations](144.pdf#page=23) makes every dark state of the first pulse bright for the second.

The [proposed experiment](144.pdf#page=27) starts with an equal mixture of the 32 magnetic states of the two lower levels. In the resonant zero-field model with terminal electronic loss, a fixed coherent drive can deplete at most **17/32 (53.125%)** of that mixture. The specified pair of opposite helicities depletes **over 96.69%**. Depletion includes loss, so the experiment measures transfer to $F=9$ separately.

## Reproducing the calculations

Use Python 3.10 or later with assertions enabled. From the repository root, run

```sh
python3 -m pip install numpy scipy sympy
cd code144
python3 check.py
python3 extra.py
python3 switch.py
python3 pulses.py
```

The first two scripts check the cascade bounds and their sensitivity to the spectroscopic inputs. The last two verify the polarization identities and simulate the 49-state system. The [calculation notes](code144/README.md) document the [terbium level data](code144/tb.csv), tested versions and model assumptions.

To rebuild the paper, run `pdflatex 144.tex` from the repository root until the table of contents and references settle. The source includes the figures as TikZ code.

