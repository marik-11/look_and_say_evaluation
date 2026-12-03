# Fast evaluation of the look-and-say sequence: lengths, digit counts and digits

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24783043.svg)](https://doi.org/10.5281/zenodo.24783043)

This repository contains the Python implementation and computational data accompanying the paper:

**Mark Kim, "Fast evaluation of the look-and-say sequence: lengths, digit counts and digits".**

The paper studies the fast evaluation of several properties of the look-and-say sequence, defined by

$$
a(1)=1,\qquad a(n+1)=\mathcal{D}(a(n)),
$$

where $\mathcal{D}$ replaces every maximal block of equal digits by its length followed by the digit.

Since the length of $a(n)$ grows exponentially, the sequence itself can be explicitly constructed only for relatively small values of $n$. The paper develops algorithms for computing its length, the numbers of digits $1$, $2$, and $3$, and the digit at a prescribed position without constructing the entire term.

Conway's decomposition into $99$ atoms yields a linear recurrence of order $71$, allowing the relevant quantities to be evaluated using modular polynomial arithmetic. The paper also presents a block algorithm for digit extraction, using checkpoints and exact computation to certify the result.

The algorithms achieve a bit complexity of

$$
O\bigl(\mathrm{Mul}(rn)+r^2n\bigr),
$$

where $r=71$, for the recurrence-based computations.

In Python, the length of $a(3\cdot 10^6)$, a number with $345{,}411$ decimal digits, is computed in $7.1$ seconds. Digits of $a(3\cdot 10^5)$ can be extracted using approximately $370$ MB of memory.

This repository contains the implementation and computational data used to verify the results presented in the paper.
