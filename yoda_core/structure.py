"""Backward-compatible facade re-exporting structure I/O, geometry, and analysis APIs.

Implementations live in:
- ``yoda_core.io.pdb`` (``ParseReport``, ``infer_element``, ``PDBParser``, ``format_pdb``, SS)
- ``yoda_core.io.mmcif`` (single-pass mmCIF parser, ``parse_mmcif_text``, ``parse_structure_text``)
- ``yoda_core.geometry.primitives`` (``compute_distance``, ``compute_angle``, ``compute_dihedral``)
- ``yoda_core.analysis.interactions`` (non-covalent interactions, pockets, Ramachandran, ``analyze_structure``)

Everything here is Qt-free and VTK-free.
"""
from __future__ import annotations

from .io.pdb import (  # noqa: F401
    PDBParser,
    ParseReport,
    assign_ss_from_ca,
    assign_ss_from_ranges,
    format_pdb,
    infer_element,
)
from .io.mmcif import (  # noqa: F401
    _CIF_TOKEN,
    _MMCIF_ALL_CATEGORIES,
    _MMCIF_META_CATEGORIES,
    _append_atom_from_tokens,
    _cif_tokens,
    _cif_val,
    _read_cif_category,
    _single_pass_cif_dispatch,
    _tok_val,
    format_mmcif,
    parse_mmcif_text,
    parse_structure_text,
)
from .io.sdf import format_sdf  # noqa: F401
from .geometry.primitives import (  # noqa: F401
    _dihedral_deg,
    compute_angle,
    compute_dihedral,
    compute_distance,
)
from .analysis.interactions import (  # noqa: F401
    _CHARGED_NEG_RES,
    _CHARGED_POS_RES,
    _HYDROPHOBIC_RES,
    _POLAR_RES,
    analyze_structure,
    chain_sequences,
    classify_residue_physicochemical,
    compute_ramachandran,
    detect_disulfide_bridges,
    detect_hydrogen_bonds,
    detect_non_covalent_interactions,
    detect_salt_bridges,
    extract_chain_residues,
    find_binding_site_residues,
)

__all__ = [
    "ParseReport",
    "infer_element",
    "PDBParser",
    "assign_ss_from_ranges",
    "assign_ss_from_ca",
    "parse_mmcif_text",
    "parse_structure_text",
    "format_pdb",
    "format_mmcif",
    "format_sdf",
    "chain_sequences",
    "classify_residue_physicochemical",
    "extract_chain_residues",
    "compute_ramachandran",
    "find_binding_site_residues",
    "compute_distance",
    "compute_angle",
    "compute_dihedral",
    "detect_disulfide_bridges",
    "detect_salt_bridges",
    "detect_hydrogen_bonds",
    "detect_non_covalent_interactions",
    "analyze_structure",
]
