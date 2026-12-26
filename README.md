# Can a strongly quasisymmetric vacuum magnetic field have no local Euclidean symmetry?

A question of **Fumito Chiba** [1, §12; 2, p. 130]. These materials give partial results for review, not a solution of the general problem.

[13-page note](proof.pdf) · [readable source](proof.md) · [research and status checks](log.md) · [selected research events](trace.jsonl)

A curl-free divergence-free field in a ball is the gradient of a harmonic potential. The note eliminates the generator locally in favor of fourth-order identities on the potential. We prove that an exact polynomial potential of **any degree** must give a rotation or translation symmetry. A potential extending to a nondegenerate critical point must give a rotation symmetry. The field on the original ball is regular. We impose no extension condition on the generator.

## Reproduce the checks

Python 3.12.3 with SymPy 1.14.0; standard library otherwise. Run in this directory with assertions enabled:

```sh
python -m pip install sympy==1.14.0
python verify.py
python audit.py
python delay.py
python jet.py
python screw.py
python jet.py screw.json
```

* [verify.py](verify.py) factors the expressions with symbolic degrees. [Output](factor_output.txt).
* [audit.py](audit.py) works in Cartesian coordinates over the rationals, varying the determinant from the original gradient instead of the fixed-potential formulas. For both real angular phases it checks degrees $2\le m\le8$, perturbations $1\le k\le m$ and every azimuthal order $1\le l\le k$ for the axial background; it also tests $k=m+1,m+2$ when $m\le4$. The planar tests use all orders $3\le l\le m$ for $k=m$ and both independent planar modes of each lower degree when present. [Output](audit_output.txt). This is the slowest check.
* [delay.py](delay.py) computes the leading failure from Section 4 directly, for $m=3,\ldots,10$. [Output](delay_output.txt).
* [jet.py](jet.py) runs [control cases](jet_output.txt) with no arguments. [screw.py](screw.py) regenerates [screw.json](screw.json), a fifth-order jet of a regular helical example. [Example result](example_output.txt).

## Using the jet filter

Provide a JSON object like this:

```json
{"order":4,"terms":[[1,0,0,1],[0,1,0,"1/2"],[0,0,1,1],[2,0,0,1],[0,2,0,2],[0,0,2,-3]]}
```

Order $n\ge4$. Terms list the exponents of $x,y,z$ and the coefficient (an integer or rational string) in the **ordinary power series**, with no extra factorials. All omitted terms **through** degree $n$ are zero; higher terms are unspecified. Duplicate exponents, higher terms, floating-point numbers, a nonharmonic polynomial and a zero center field are rejected. Use small exact datasets; products are computed explicitly and can grow rapidly.

The six columns are translations then rotations in coordinate order. Rank six and the reported minor exclude any rigid symmetry of every analytic extension. Lower rank does not prove a symmetry. The filter searches for nonzero coefficients in (2) through degree $n-4$; if the first nonlinear term has degree $m\ge3$ it can also use degree $4m-11$ by the order count of Section 4. Defects list equation index (0 for the scalar, 1–3 for the vector), exponents and exact coefficient. A defect rejects the jet (exit 1). No defect is **inconclusive** (exit 0), even at rank six. Malformed data give an input error. The filter does not decide the quantified feasibility criterion or check an asserted closed-form solution.

## A regular positive control

Set $K=(-y,x,1)$ and
$$
\Phi=z+(x\cos z+y\sin z)\sum_{j\ge0}
 \frac{(x^2+y^2)^j}{4^j j!(j+1)!}.
$$
The transverse Laplacian lowers $j$ with multiplier $4j(j+1)$, exactly canceling the second longitudinal derivative in the convergent series. Thus the potential is harmonic, and $K\Phi=1$. The Killing field $K$ commutes with $B$ and has zero divergence. At zero $B=(1,0,1)$, so the cross product gives a regular flux locally. The script checks $D(0)=1$, $X=DK$ through the determined orders and rank five. This example has screw symmetry and is **not** a solution of the open problem.

## Sources and credits

1. Fumito Chiba, [Rigidity of strong quasisymmetry near axisymmetric magnetic fields on toroidal shells](https://doi.org/10.5281/zenodo.25502019).
2. Fumito Chiba, [Axisymmetry of exactly quasisymmetric magnetic fields without a magnetic axis: vacuum, force-free and sheared equilibria](https://doi.org/10.5281/zenodo.25574479).

Proposers: Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), 50% each, including equal supervision and computing resources. OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, mathematics, programming and writing. Original text and data [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); code [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
