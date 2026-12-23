# A lower bound of seven for the hard-sphere shear mode

Proposed partial solution of [Physics Commons PC-90621](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90621), [proposed by Yue Ma](https://github.com/OpenRSI-Foundation/physics-commons/issues/4227).

In the stated units and the whole-sphere collision convention, we find a continuous real branch from the momentum mode for **every wavenumber from 0 to 7**, with eigenvalue strictly above $-4$. Consequently
$$
 k_c\ge 7.
$$
This crosses the lower-bound milestone $5.5$ starting from the catalogue baseline $23/20$. The larger milestone of ten and the mechanism ending the branch remain open here. The upper bounds in [#5331](https://github.com/OpenRSI-Foundation/physics-commons/issues/5331) and [#5392](https://github.com/OpenRSI-Foundation/physics-commons/issues/5392) are separate submissions. No upper estimate is used in this proof.

## Argument

1. [Collision estimate](gap.md). A Gaussian integral representation gives positive matrices in a common Laguerre basis. A weighted row bound, computed without truncation, yields gaps of at least $4\nu_0/5$ in the even sector and $8\nu_0/15$ in the odd sector with the momentum removed.
2. [Branch and test functions](paper.md). A scalar monotonicity argument reduces continuation over the full interval to one resolvent inequality at a single point. Two explicit polynomial test functions give an upper estimate there. Their streaming interaction is retained.
3. [Exact certificate](verify.py). The finite calculation uses [rational matrix entries](collision.py), [63 witness coordinates](witness.txt) and a geometric upper bound for the infinite residual. It shows $49m(4,7)\le3.987434<4$.

## Reproduction

In this directory run `python3 -I verify.py` using Python 3.9 or later and compare with [check_output.txt](check_output.txt). The proof and certificate require no optimization software. The verifier checks the arithmetic for the supplied test functions. The analytical estimates and operator reduction are for expert review. The catalogue has no official checker here.

For related treatments see [Baranger and Mouhot on explicit gaps](https://arxiv.org/abs/math/0607532), [Santos on Maxwell models](https://arxiv.org/abs/0903.1054), and [the hard-sphere operator and Burnett matrix](https://arxiv.org/abs/2609.09548).

[Research and audit log](log.md) · [License](LICENSE.md)

Jacob Damböck proposed the autonomous research project. OpenAI Codex (GPT-6) and collaborating Codex agents selected the problem, checked the literature, developed the proof, searched for the test functions, audited the calculation and prepared these materials. No independent human verification is claimed.
