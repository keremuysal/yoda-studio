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
    classify_residue_physicochemical, compute_ramachandran,
    extract_chain_residues, find_binding_site_residues, format_pdb,
    parse_mmcif_text, parse_structure_text,
)
from .structure_align import (  # noqa: F401
    StructAlignResult, StructuralAligner, kabsch, tm_score, write_alignment_table,
)
from .electrostatics import (  # noqa: F401
    AMBER_PARTIAL_CHARGES, FORMAL_CHARGES, assign_charges,
    compute_coulomb_potential, esp_to_rgb, get_partial_charge,
)
from .sasa import (  # noqa: F401
    DEFAULT_N_POINTS, MAX_SASA, PROBE_RADIUS, RSA_BINS, classify_rsa,
    classify_rsa_label, compute_atomic_sasa, compute_residue_sasa,
    compute_sasa, fibonacci_sphere, rsa_to_rgb, rsa_to_rgb01,
    sasa_atom_colors,
)
from .interaction_2d import (  # noqa: F401
    analyze_ligand_interactions, build_interaction_diagram_svg,
    compute_ligand_solvent_exposure, detect_aromatic_rings,
    generate_interaction_svg, list_structure_ligands, project_ligand_2d,
)
from .docking_io import (  # noqa: F401
    AUTODOCK_TYPE_TO_ELEMENT, DockingPose, PDBQTParser, affinity_to_rgb,
    analyze_pose_contacts, autodock_type_to_element, build_bond_matrix,
    build_pose_stick_mesh, compute_pose_colors, find_pose_bonds,
    parse_pdbqt, parse_pdbqt_file, parse_pdbqt_text,
)
from .smiles_builder import (  # noqa: F401
    MoleculeGraph, SMILESParseError, SMILESParser, SMILES_TEMPLATES,
    add_hydrogens, build_ligand_from_smiles, find_small_rings,
    generate_initial_coordinates, optimize_geometry, parse_smiles,
)
from .trajectory import (  # noqa: F401
    Trajectory, compute_frame_rmsd, compute_pairwise_rmsd,
    compute_radius_of_gyration, compute_rmsf,
)
from .morphing import (  # noqa: F401
    MorphResult, interpolate_conformations, match_structure_atoms,
    relax_frame_geometry,
)

__version__ = "1.8.0"



