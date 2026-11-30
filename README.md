# SU(3) Tensor Decomposition

Companion code for *SU(3) Symmetry in Particle Physics*. This module computes
tensor-product decompositions of SU(3) irreducible representations (irreps)
using Young tableaux and the Littlewood–Richardson rule.

Each irrep is specified by its Dynkin label `(p, q)` with non-negative
integers `p, q >= 0`, corresponding to a two-row Young diagram of row lengths
`λ_1 = p + q` and `λ_2 = q`, with dimension:

    D(p, q) = (p + 1)(q + 1)(p + q + 2) / 2

| Dynkin Label | Notation | Dimension | Physical Role |
| :--- | :--- | :--- | :--- |
| `(0, 0)` | $\mathbf{1}$ | 1 | Singlet |
| `(1, 0)` | $\mathbf{3}$ | 3 | Fundamental (quarks) |
| `(0, 1)` | $\mathbf{\bar{3}}$ | 3 | Antifundamental (antiquarks) |
| `(1, 1)` | $\mathbf{8}$ | 8 | Adjoint (meson/baryon octets, gluons) |
| `(3, 0)` | $\mathbf{10}$ | 10 | Symmetric 3-index tensor (baryon decuplet) |

## Command Line

Pass the factors of a tensor product as a single quoted argument separated by `*`:

```bash
# Meson multiplets: 3 ⊗ 3bar = 1 ⊕ 8
python tensor_decomp.py "(1,0)*(0,1)"

# Baryon multiplets: 3 ⊗ 3 ⊗ 3 = 1 ⊕ 8 ⊕ 8 ⊕ 10
python tensor_decomp.py "(1,0)*(1,0)*(1,0)"
```

The program prints a dictionary mapping each resulting Dynkin label `(p, q)` to
its multiplicity.

## Python API

`tensor_product_decomposition` accepts a sequence of at least two Dynkin-label
pairs and returns a dictionary of output labels and multiplicities:

```python
from tensor_decomp import tensor_product_decomposition

result = tensor_product_decomposition(((1, 0), (0, 1)))
print(result)
# {(0, 0): 1, (1, 1): 1}
```

The `parse_irreps` helper parses the same `*`-separated format used by the CLI:

```python
from tensor_decomp import parse_irreps

irreps = parse_irreps("(1,0)*(0,1)")
```

## Running Tests

Run the unit test suite (`test_tensor_decomp.py`) with:

```bash
python -m unittest -v
```