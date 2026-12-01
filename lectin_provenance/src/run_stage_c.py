"""Run the structure and ranking stage (assemblies, AlphaFold DB control, pocket descriptors, rubric scoring)."""

from __future__ import annotations

from lectin_provenance.src.selection import rank_and_sensitivity
from lectin_provenance.src.structures import (
    assemble_structures,
    evaluate_af2_control,
    profile_crd_pockets,
)


def main() -> None:
    assemble_structures.main()
    evaluate_af2_control.main()
    profile_crd_pockets.main()
    rank_and_sensitivity.main()


if __name__ == "__main__":
    main()
