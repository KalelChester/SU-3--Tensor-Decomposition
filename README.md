# SU(3) Tensor Decomposition

This module computes tensor products of SU(3) irreducible representations.
Each representation is specified by its Dynkin label `(p, q)`, with
non-negative integer labels.

## Command line

Pass the factors of a tensor product as one quoted argument, separated by `*`:

```bash
python tensor_decomp.py "(1,0)*(0,1)"
python tensor_decomp.py "(1,0)*(1,0)*(1,0)"
```

The program prints a dictionary mapping each resulting Dynkin label to its
multiplicity. For example, `(1,0) ⊗ (0,1)` decomposes into `(0,0)` and `(1,1)`.

## Python API

`tensor_product_decomposition` accepts a sequence of Dynkin-label pairs and
returns a dictionary of output labels and multiplicities:

```python
from tensor_decomp import tensor_product_decomposition

result = tensor_product_decomposition(((1, 0), (0, 1)))
print(result)
# {(0, 0): 1, (1, 1): 1}
```

At least two irreducible representations are required. The `parse_irreps`
helper parses the same `*`-separated format used by the command line:

```python
from tensor_decomp import parse_irreps

irreps = parse_irreps("(1,0)*(0,1)")
```
