# The last flip in majority dynamics at low density

Yitzchak Shmalo

In continuous-time majority dynamics on Z^d, d >= 2, with ties retained, let a be the initial density of the less frequent colour and T the time of the last flip at the origin. For small a the paper proves P(T > t) <= e^{-(1-eps) t} for all t >= 0, with eps of order a^(1/d), and of order a^(3/4) on the square lattice. So the exponential decay rate tends to one as a tends to 0.

Files:

- `last-flip-low-density.pdf`, the paper
- `last-flip-low-density.tex`, its source
- `check_rate.py`, finite tests of the flip inequalities and of the splitting into clusters (Python standard library). Run `python check_rate.py`; it takes a few minutes. The proofs do not rely on it.
