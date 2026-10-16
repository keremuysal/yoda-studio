"""Yoda Studio core library: Qt-free, unit-testable domain logic."""
from .alignment import (  # noqa: F401
    AlignmentResult, MSAAligner, SequenceAligner, clean_sequence, detect_type,
    format_alignment_blocks, parse_fasta,
)
from .constants import (  # noqa: F401
    AA3TO1, CHAIN_COLORS, ELEMENTS, WATER_RESIDUES,
)
from .selection import SelectionEngine, SelectionError  # noqa: F401
from .structure import (  # noqa: F401
    PDBParser, ParseReport, analyze_structure, chain_sequences,
    compute_ramachandran, find_binding_site_residues, format_pdb,
    parse_mmcif_text, parse_structure_text,
)
from .structure_align import (  # noqa: F401
    StructAlignResult, StructuralAligner, kabsch, tm_score, write_alignment_table,
)

__version__ = "1.2.0"
