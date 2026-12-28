"""Yoda Studio core library: Qt-free, VTK-isolated, unit-testable domain logic.

Uses PEP 562 module-level ``__getattr__`` so importing ``yoda_core`` is lazy and
never pulls in optional GUI/3D libraries (``pyvista``, ``vtk``, ``PySide6``).
"""
from __future__ import annotations

import importlib

__version__ = "3.1.1"

_EXPORTS: dict[str, tuple[str, str]] = {
    # alignment
    "AlignmentResult": (".alignment", "AlignmentResult"),
    "MSAAligner": (".alignment", "MSAAligner"),
    "SequenceAligner": (".alignment", "SequenceAligner"),
    "clean_sequence": (".alignment", "clean_sequence"),
    "detect_type": (".alignment", "detect_type"),
    "format_alignment_blocks": (".alignment", "format_alignment_blocks"),
    "parse_fasta": (".alignment", "parse_fasta"),
    # constants
    "AA3TO1": (".constants", "AA3TO1"),
    "CHAIN_COLORS": (".constants", "CHAIN_COLORS"),
    "ELEMENTS": (".constants", "ELEMENTS"),
    "WATER_RESIDUES": (".constants", "WATER_RESIDUES"),
    # selection
    "SelectionEngine": (".selection", "SelectionEngine"),
    "SelectionError": (".selection", "SelectionError"),
    # io (pdb / mmcif) & pdb_io
    "PDBParser": (".io.pdb", "PDBParser"),
    "ParseReport": (".io.pdb", "ParseReport"),
    "format_pdb": (".io.pdb", "format_pdb"),
    "format_mmcif": (".io.mmcif", "format_mmcif"),
    "format_sdf": (".io.sdf", "format_sdf"),
    "infer_element": (".io.pdb", "infer_element"),
    "assign_ss_from_ranges": (".io.pdb", "assign_ss_from_ranges"),
    "assign_ss_from_ca": (".io.pdb", "assign_ss_from_ca"),
    "parse_mmcif_text": (".io.mmcif", "parse_mmcif_text"),
    "parse_structure_text": (".io.mmcif", "parse_structure_text"),
    "FetchError": (".pdb_io", "FetchError"),
    "FetchResult": (".pdb_io", "FetchResult"),
    "PDB_CODE_RE": (".pdb_io", "PDB_CODE_RE"),
    "UNIPROT_RE": (".pdb_io", "UNIPROT_RE"),
    "USER_AGENT": (".pdb_io", "USER_AGENT"),
    "RCSB_URL": (".pdb_io", "RCSB_URL"),
    "ALPHAFOLD_API": (".pdb_io", "ALPHAFOLD_API"),
    "cache_dir": (".pdb_io", "cache_dir"),
    "classify_code": (".pdb_io", "classify_code"),
    "fetch_structure": (".pdb_io", "fetch_structure"),
    # geometry primitives
    "extract_coords": (".geometry.primitives", "extract_coords"),
    "extract_vdw_radii": (".geometry.primitives", "extract_vdw_radii"),
    "extract_backbone_segments": (".geometry.primitives", "extract_backbone_segments"),
    "compute_distance": (".geometry.primitives", "compute_distance"),
    "compute_angle": (".geometry.primitives", "compute_angle"),
    "compute_dihedral": (".geometry.primitives", "compute_dihedral"),
    # analysis / interactions
    "analyze_structure": (".analysis.interactions", "analyze_structure"),
    "chain_sequences": (".analysis.interactions", "chain_sequences"),
    "classify_residue_physicochemical": (".analysis.interactions", "classify_residue_physicochemical"),
    "compute_ramachandran": (".analysis.interactions", "compute_ramachandran"),
    "extract_chain_residues": (".analysis.interactions", "extract_chain_residues"),
    "find_binding_site_residues": (".analysis.interactions", "find_binding_site_residues"),
    "detect_disulfide_bridges": (".analysis.interactions", "detect_disulfide_bridges"),
    "detect_salt_bridges": (".analysis.interactions", "detect_salt_bridges"),
    "detect_hydrogen_bonds": (".analysis.interactions", "detect_hydrogen_bonds"),
    "detect_non_covalent_interactions": (".analysis.interactions", "detect_non_covalent_interactions"),
    # structure_align
    "StructAlignResult": (".structure_align", "StructAlignResult"),
    "StructuralAligner": (".structure_align", "StructuralAligner"),
    "kabsch": (".structure_align", "kabsch"),
    "tm_score": (".structure_align", "tm_score"),
    "write_alignment_table": (".structure_align", "write_alignment_table"),
    # electrostatics
    "AMBER_PARTIAL_CHARGES": (".electrostatics", "AMBER_PARTIAL_CHARGES"),
    "FORMAL_CHARGES": (".electrostatics", "FORMAL_CHARGES"),
    "assign_charges": (".electrostatics", "assign_charges"),
    "compute_coulomb_potential": (".electrostatics", "compute_coulomb_potential"),
    "esp_to_rgb": (".electrostatics", "esp_to_rgb"),
    "get_partial_charge": (".electrostatics", "get_partial_charge"),
    # sasa
    "DEFAULT_N_POINTS": (".sasa", "DEFAULT_N_POINTS"),
    "MAX_SASA": (".sasa", "MAX_SASA"),
    "PROBE_RADIUS": (".sasa", "PROBE_RADIUS"),
    "RSA_BINS": (".sasa", "RSA_BINS"),
    "classify_rsa": (".sasa", "classify_rsa"),
    "classify_rsa_label": (".sasa", "classify_rsa_label"),
    "compute_atomic_sasa": (".sasa", "compute_atomic_sasa"),
    "compute_residue_sasa": (".sasa", "compute_residue_sasa"),
    "compute_sasa": (".sasa", "compute_sasa"),
    "fibonacci_sphere": (".sasa", "fibonacci_sphere"),
    "rsa_to_rgb": (".sasa", "rsa_to_rgb"),
    "rsa_to_rgb01": (".sasa", "rsa_to_rgb01"),
    "sasa_atom_colors": (".sasa", "sasa_atom_colors"),
    # interaction_2d
    "analyze_ligand_interactions": (".interaction_2d", "analyze_ligand_interactions"),
    "build_interaction_diagram_svg": (".interaction_2d", "build_interaction_diagram_svg"),
    "compute_ligand_solvent_exposure": (".interaction_2d", "compute_ligand_solvent_exposure"),
    "detect_aromatic_rings": (".interaction_2d", "detect_aromatic_rings"),
    "generate_interaction_svg": (".interaction_2d", "generate_interaction_svg"),
    "list_structure_ligands": (".interaction_2d", "list_structure_ligands"),
    "project_ligand_2d": (".interaction_2d", "project_ligand_2d"),
    # docking_io (pure) & viz (lazy VTK)
    "AUTODOCK_TYPE_TO_ELEMENT": (".docking_io", "AUTODOCK_TYPE_TO_ELEMENT"),
    "DockingPose": (".docking_io", "DockingPose"),
    "PDBQTParser": (".docking_io", "PDBQTParser"),
    "affinity_to_rgb": (".docking_io", "affinity_to_rgb"),
    "analyze_pose_contacts": (".docking_io", "analyze_pose_contacts"),
    "autodock_type_to_element": (".docking_io", "autodock_type_to_element"),
    "build_bond_matrix": (".docking_io", "build_bond_matrix"),
    "build_pose_stick_mesh": (".viz.docking_mesh", "build_pose_stick_mesh"),
    "compute_pose_colors": (".docking_io", "compute_pose_colors"),
    "find_pose_bonds": (".docking_io", "find_pose_bonds"),
    "parse_pdbqt": (".docking_io", "parse_pdbqt"),
    "parse_pdbqt_file": (".docking_io", "parse_pdbqt_file"),
    "parse_pdbqt_text": (".docking_io", "parse_pdbqt_text"),
    # smiles_builder
    "MoleculeGraph": (".smiles_builder", "MoleculeGraph"),
    "SMILESParseError": (".smiles_builder", "SMILESParseError"),
    "SMILESParser": (".smiles_builder", "SMILESParser"),
    "SMILES_TEMPLATES": (".smiles_builder", "SMILES_TEMPLATES"),
    "add_hydrogens": (".smiles_builder", "add_hydrogens"),
    "build_ligand_from_smiles": (".smiles_builder", "build_ligand_from_smiles"),
    "find_small_rings": (".smiles_builder", "find_small_rings"),
    "generate_initial_coordinates": (".smiles_builder", "generate_initial_coordinates"),
    "optimize_geometry": (".smiles_builder", "optimize_geometry"),
    "parse_smiles": (".smiles_builder", "parse_smiles"),
    # trajectory
    "Trajectory": (".trajectory", "Trajectory"),
    "compute_frame_rmsd": (".trajectory", "compute_frame_rmsd"),
    "compute_pairwise_rmsd": (".trajectory", "compute_pairwise_rmsd"),
    "compute_radius_of_gyration": (".trajectory", "compute_radius_of_gyration"),
    "compute_rmsf": (".trajectory", "compute_rmsf"),
    # morphing
    "MorphResult": (".morphing", "MorphResult"),
    "interpolate_conformations": (".morphing", "interpolate_conformations"),
    "match_structure_atoms": (".morphing", "match_structure_atoms"),
    "relax_frame_geometry": (".morphing", "relax_frame_geometry"),
}

_SUBMODULES: frozenset[str] = frozenset({
    "alignment",
    "analysis",
    "constants",
    "docking_io",
    "electrostatics",
    "geometry",
    "interaction_2d",
    "io",
    "meshing",
    "morphing",
    "pdb_io",
    "sasa",
    "selection",
    "smiles_builder",
    "structure",
    "structure_align",
    "trajectory",
    "viz",
})

__all__ = ["__version__", *sorted(_EXPORTS.keys())]


def __getattr__(name: str):
    target = _EXPORTS.get(name)
    if target is not None:
        mod_path, attr_name = target
        mod = importlib.import_module(mod_path, __name__)
        val = getattr(mod, attr_name)
        globals()[name] = val
        return val
    if name in _SUBMODULES:
        mod = importlib.import_module(f".{name}", __name__)
        globals()[name] = mod
        return mod
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__() -> list[str]:
    return sorted(set(globals().keys()) | set(__all__) | set(_SUBMODULES))
