"""Tensor-product decomposition for irreducible representations of SU(3).

Representations are identified by their Dynkin labels ``(p, q)``.
"""

import argparse
import re

def _validate_label(label: tuple[int, int]) -> tuple[int, int]:
    if (
        not isinstance(label, (tuple, list))
        or len(label) != 2
        or any(type(value) is not int or value < 0 for value in label)
    ):
        raise ValueError(
            f"An SU(3) Dynkin label must contain two non-negative integers: {label!r}"
        )
    return label[0], label[1]

def parse_dynkin_label(text: str) -> tuple[int, int]:
    """Parse one label written as ``(p,q)`` or ``p,q``."""
    match = re.fullmatch(
        r"\(\s*(\d+)\s*,\s*(\d+)\s*\)|(\d+)\s*,\s*(\d+)", text.strip()
    )
    if match is None:
        raise ValueError(
            f"Cannot parse Dynkin label {text!r}; use a pair (p, q)"
        )
    first, second = match.group(1, 2) if match.group(1) is not None else match.group(3, 4)
    return _validate_label((int(first), int(second)))

def parse_irreps(text: str) -> tuple[tuple[int, int], ...]:
    """Parse irreducible representations seperated by ``*``."""
    return tuple(parse_dynkin_label(obj) for obj in text.split("*") if obj.strip())

class YoungTableau:
    """A Young tableau for SU(3) representations."""

    def __init__(self, label: tuple[int, int]):
        p, q = _validate_label(label)
        self.rows = [[0 for _ in range(p + q)], [0 for _ in range(q)], []]

    def __repr__(self):
        return f"YoungTableau({self.rows})"
    
    def __hash__(self):
        return hash(tuple(tuple(row) for row in self.rows))
    
    def __eq__(self, other):
        if not isinstance(other, YoungTableau):
            return False
        return self.rows == other.rows

    def copy(self) -> "YoungTableau":
        new_tableau = YoungTableau((0, 0))
        new_tableau.rows = [row.copy() for row in self.rows]
        return new_tableau

    def to_partition(self) -> tuple[int, int, int]:
        return (len(self.rows[0]), len(self.rows[1]), len(self.rows[2]))

    def to_dynkin_label(self) -> tuple[int, int]:
        partition = self.to_partition()
        return partition[0] - partition[1], partition[1] - partition[2]

    def validate(self) -> bool:
        """Validate SU(3) tensor-product tableau and cancel full 3-box columns."""
        if not isinstance(self.rows, list) or len(self.rows) != 3:
            return False
        if any(not isinstance(row, list) for row in self.rows):
            return False

        # Row lengths must be weakly decreasing
        lengths = [len(row) for row in self.rows]
        if lengths != sorted(lengths, reverse=True):
            return False

        # Labels must be non-negative ints (0 = T1, 1 = a, 2 = b, ...) and weakly increasing across rows
        for row in self.rows:
            if any(type(value) is not int or value < 0 for value in row):
                return False
            if row != sorted(row):
                return False

        # Columns must be weakly increasing, and no added label (> 0) may repeat in a column
        width = max(lengths, default=0)
        for column in range(width):
            labels = [row[column] for row in self.rows if column < len(row)]
            added = [v for v in labels if v > 0]
            if labels != sorted(labels) or len(added) != len(set(added)):
                return False

        # Lattice-word condition on the added labels (1, 2, ...), BEFORE canceling columns
        max_label = max((max(r) for r in self.rows if r), default=0)
        for row_index, row in enumerate(self.rows):
            for column in range(len(row)):
                counts = [0] * (max_label + 1)
                for above in range(row_index):
                    for val in self.rows[above]:
                        counts[val] += 1
                for right in range(column, len(row)):
                    counts[row[right]] += 1
                if any(counts[i] < counts[i + 1] for i in range(1, len(counts) - 1)):
                    return False

        # Cancel full-height (3-box) SU(3) columns only after validation succeeds
        for column in range(min(lengths) - 1, -1, -1):
            for row in self.rows:
                row.pop(column)

        return True


def add_box(t1: YoungTableau, row: int, label: int) -> YoungTableau | None:
    """Add a box with the given label to the specified row of the tableau."""
    new_tableau = t1.copy()
    if row < 0 or row >= len(new_tableau.rows):
        raise ValueError(f"Row index {row} is out of bounds for the tableau.")
    new_tableau.rows[row].append(label)
    if new_tableau.validate():
        return new_tableau
    return None


def single_tensor_product_decomposition(irrep1: tuple[int, int], irrep2: tuple[int, int]) -> set[YoungTableau]:
    """Decompose the tensor product of two SU(3) irreps into irreducible components."""
    t1 = YoungTableau(irrep1)
    t2 = YoungTableau(irrep2)

    if len(t2.rows[2]) != 0:
        raise ValueError("Second SU(3) tableau cannot have boxes in the third row.")

    tableaux = set()

    def _add_boxes(t_base: YoungTableau, t_add: YoungTableau):
        state = (
            tuple(tuple(r) for r in t_base.rows),
            tuple(tuple(r) for r in t_add.rows),
        )

        remaining = t_add.to_partition()
        if remaining == (0, 0, 0):            
            tableaux.add(t_base)
            return

        # Place all boxes from row 0 (label 1) first, then row 1 (label 2)
        for add_row_idx in (0, 1):
            if remaining[add_row_idx] > 0:
                box_label = add_row_idx + 1
                for target_row in range(3):
                    new_tableau = add_box(t_base, target_row, box_label)
                    if new_tableau is not None:
                        new_t_add = t_add.copy()
                        new_t_add.rows[add_row_idx].pop()
                        _add_boxes(new_tableau, new_t_add)
                break

    _add_boxes(t1, t2)
    
    return tableaux

def tensor_product_decomposition(irreps: tuple[tuple[int, int], ...]) -> dict[tuple[int, int], int]:
    """Decompose the tensor product of multiple SU(3) irreps into irreducible components."""
    if len(irreps) < 2:
        raise ValueError("At least two irreps are required for tensor product decomposition.")

    tableaux = single_tensor_product_decomposition(irreps[0], irreps[1])
    for irrep in irreps[2:]:
        new_tableaux = set()
        for existing_irrep in tableaux:
            decomposition = single_tensor_product_decomposition(existing_irrep.to_dynkin_label(), irrep)
            for new_irrep in decomposition:
                new_tableaux.add(new_irrep)
        tableaux = new_tableaux

    result = {}
    for tableau in tableaux:
        dynkin_label = tableau.to_dynkin_label()
        result[dynkin_label] = result.get(dynkin_label, 0) + 1

    return result



def main() -> None:
    parser = argparse.ArgumentParser(
        description="Decompose a tensor product of SU(3) irreducible representations."
    )
    parser.add_argument(
        "irreps",
        help="Dynkin labels separated by '*', for example '(1,0)*(0,1)'",
    )
    args = parser.parse_args()

    try:
        irreps = parse_irreps(args.irreps)
        result = tensor_product_decomposition(irreps)
    except ValueError as error:
        parser.error(str(error))
    print(result)


if __name__ == "__main__":
    main()