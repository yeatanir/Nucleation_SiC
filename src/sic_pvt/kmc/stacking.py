"""A/B/C stacking registry helpers."""

SEQUENCES = {
    "3C": "ABC",
    "4H": "ABAC",
    "6H": "ABCACB",
}


def stacking_site(polytype: str, layer_index: int) -> str:
    seq = SEQUENCES[polytype]
    return seq[layer_index % len(seq)]
