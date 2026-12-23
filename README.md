# Second Hamilton cycles from complementary circuits in quartic graphs

Mack Grenfell, contributor · Version 3 · 23 December 2026

[Paper](main.pdf) · [TeX](main.tex) · [Citation](CITATION.cff) · [Checksums](SHA256SUMS)

Fix a tour $C$ in a loopless quartic multigraph with labelled edges. Its complement has $q$ circuits. Let $e$ be on the tour and $f$ any other edge. If $n>2q$ and every circuit contains an endpoint of $e$ or $f$, another tour keeps $e$ and agrees with $C$ on $f$. The four examples in Section 1 show why the inequality is strict. In a simple graph it holds automatically.

## Change from version 2

Version 3 adds one note at the end of Section 7. The sufficient three-circuit statement there is a correct implication, but its condition is false in general. The [companion paper, version 2](https://github.com/macklpgr/quartic-forbidden-edges/tree/v2) gives a 54-vertex example with 14 forbidden links. The case of two links remains open. Claude Opus wrote the note and rechecked the example. All theorems, proofs and checks are those of [version 2](https://github.com/macklpgr/quartic-second-cycles/tree/v2).

## Changes from version 1 to version 2

The [first manuscript](https://hexagonmath.org/abs/2612.05620v1) and its [versioned sources](https://github.com/macklpgr/quartic-second-cycles/tree/v1) are dated 21 December 2026. Version 2 is self-contained. The earlier proof routes and general path-cover discussion remain in that edition.

- Sections 2–5 prove the two-edge statement. This includes retaining both edges in the separated four-circuit case. When $q=3$, an edge internal to the middle circuit of a path of adjacencies may still be exceptional.
- Section 6 gives at least four tours through a crossing edge when $q=2$ and $n>4$, or six with a Hamilton decomposition. Both counts include the original. It also gives the oriented parity identity and the four-tour consequence.
- Section 7 gives the terminal, interval and straight-vertex results. For three circuits the straight-vertex argument leaves two parity classes without a triple meeting all circuits. The last reduction gives a sufficient forbidden-edge statement.
- Sections 8–9 raise the necessary centre size from eleven to twelve for a simple graph with a unique tour and four complementary circuits. The calculation has no bound on leaf lengths.

The general star case, the straight-vertex conjecture and Sheehan's conjecture remain open here. In particular the two-edge theorem does not allow two simultaneous forbidden edges.

## Reproduction

Use a POSIX shell, Lean **4.24.0** with its bundled Std, Python **3.10 or later** with the standard library, and a C++17 compiler supporting GCC or Clang bit builtins. No Mathlib, network access, downloaded data or package installation is required when these tools are present. Keep assertions enabled. The scripts run sequentially. Set CXX to choose a compiler. The commands below start in this directory.

~~~sh
shasum -a 256 -c SHA256SUMS
sh check.sh quick
sh check.sh full
~~~

Full includes quick. The script uses a temporary directory, regenerates the coefficient table, checks outputs against the recorded text and removes temporary files. To build the paper with pdfLaTeX, use a fresh output directory, with Palatino, AMS, TikZ, booktabs, fancyhdr, microtype and hyperref available.

~~~sh
mkdir -p build
pdflatex -no-shell-escape -halt-on-error -output-directory=build main.tex
pdflatex -no-shell-escape -halt-on-error -output-directory=build main.tex
pdflatex -no-shell-escape -halt-on-error -output-directory=build main.tex
~~~

### Quick checks

[Printed Lean dependencies](checks/axioms.txt) · [Test transcript](checks/quick.txt)

| File | Scope |
|---|---|
| [Ports.lean](proofs/Ports.lean) | Six-port basis factorisation on 225 encoded pairs, retained from v1. Python separately checks the encoding. |
| [Collapse.lean](proofs/Collapse.lean) | The last row of the one-trail table at two circuits, collapsing one or two repeated pairs after the change of generators. |
| [Endpoint.lean](proofs/Endpoint.lean) | The binary plane identity and telescoping sum for arbitrary lists. The inputs include the coordinate vanishing condition, with equality of switch sums for the combined statement. |
| [verify_forms.py](code/verify_forms.py) | Local traces and repeated-location algebra for two and three circuits with at most four slots. |
| [verify_parallel.py](code/verify_parallel.py) | All four equality counterexamples and all fixed-cycle complements at $n=2q+1$, for $1\le q\le4$. Edge copies are distinguished. |
| [verify_multiplicity.py](code/verify_multiplicity.py) | All two-circuit fixed-cycle complements of orders 5–8. Checks the parity families and, at 7–8 without a Hamilton decomposition, the oriented incidence identity. |
| [verify_pairs.cpp](code/verify_pairs.cpp) | Direct tour search in simple graphs with a fixed red cycle. The replay uses $q=2$ at orders 6–10, $q=3$ at 9–11 and $q=4$ at 12. |
| [boundary.py](code/boundary.py) and [raw.py](code/raw.py) | Matching bases through eight labels, 260-coordinate parameterisation and a second derivation from 840 split counts. The resulting evaluation spaces agree on all 1,057 entries. |
| [controls.py](code/controls.py) | Damaged port encoding, changed or truncated coefficient table, invalid residual data, order-sensitive traces, a repeated-mark correction and the sharp six-tour example. |

### Full centre check

[Counts](checks/centre.txt) · [Residual input](checks/residual.txt)

[centre.cpp](code/centre.cpp) enumerates the seven size and run combinations in Section 9. Shapes 0–3 mean $(3,3,3)$, $(3,3,4)$, $(3,3,5)$ and $(3,4,4)$ respectively. The fast test first seeks full rank using constraints common to every triangle choice. A miss leads to separate choices and, where necessary, an exterior test. At shape 3 the program instead tests each four-run leaf in turn and then both together.

[orbits.py](code/orbits.py) counts the same list orbits using Burnside's lemma. The size-eleven total is 6,014,683. The residual file contains the 265 lists that need a joint test. Each hexadecimal digit encodes a central pair as $4i+j$, with $i\le j$ and leaf labels $0,1,2$. The decimal mask selects triangle pairings in zero-based lexicographic order. [replay.py](code/replay.py) rechecks all 670 selected cases by enumerating the green subsets first, using a greedy basis and the raw split counts. To run just that step use

~~~sh
python3 -B code/replay.py < checks/residual.txt
~~~

The second computation checks the joint step. The earlier screening of lists still relies on the C++ program. The 57 parameters describe a space containing all allowed closure data. Realisability of arbitrary vectors is unnecessary.

## Provenance and limits

Mack Grenfell is the named contributor. AI systems produced most of the mathematics, writing and code. Earlier Claude Opus work contributed the multigraph extension and counterexamples, the forbidden-link reduction and the straight-vertex analysis. OpenAI Codex prepared the revision, reworked the endpoint proof, added Lean coverage and implemented independent checks. The Lean results are partial. Transition parity, graph reductions and the interpretation of the enumeration are written arguments. No personal mathematical verification by Mack Grenfell, external peer review, full formal verification or priority is claimed.

The replay was tested with Lean 4.24.0, Python 3.10.9 and Apple Clang 17.0.0. The paper was built with pdfTeX from TeX Live 2026. The citation metadata refers to this manuscript and the accompanying code. No additional reuse licence is specified.
