# Second Hamilton cycles from complementary circuits in quartic graphs

Mack Grenfell · 21 December 2026 · [Paper](main.pdf) · [Source](main.tex)

A second Hamilton cycle exists whenever the unused edges form at most three circuits. With four circuits, uniqueness forces a star. The centre needs at least eleven vertices. The unrestricted conjecture remains open in this work.

## Reproduction

Use Lean 4.24.0 with Std, Python 3.10 or later and a C++17 compiler. Keep assertions enabled.

    lean Ports.lean
    python3 -B six.py
    c++ -O3 -std=c++17 verify.cpp -o verify
    ./verify
    python3 -B centre.py
    c++ -O3 -std=c++17 Ten.cpp -o ten_check
    ./ten_check
    pdflatex -no-shell-escape main.tex
    pdflatex -no-shell-escape main.tex

Lean checks the six-port compatibility identity for the 15 explicitly encoded matchings. See [axiom report](axioms.txt). The Python script six.py generates the matchings recursively and checks the same identity. The C++ search verifies every generated list, 96,698 lists at nine and 979,650 at ten, for three runs per leaf. The additional Python cross-check for nine cuts the green circuit into three paths and tries their orientations and leaf assignments. It gives 3,453 symmetry representatives with no obstruction. For the run counts 3, 3 and 4 at size ten, Ten.cpp examines 34,642 lists. The eight-port tests leave 47 cases, all resolved using the original excursions. The parity theorem, reductions and interpretation of these checks are written proofs. Only the central-size conclusions depend on the large enumeration.

The research and writing were primarily AI-generated. No human mathematical verification or peer review is claimed.
