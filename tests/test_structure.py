from helpers import atom_line, ca_pdb, helix_ca

from yoda_core.structure import (
    PDBParser, format_pdb, parse_mmcif_text, parse_structure_text, infer_element,
)


def test_alpha_carbon_is_carbon_not_calcium():
    line = atom_line(1, 'CA', 'ALA', 'A', 1, 1.0, 2.0, 3.0)          # no element column
    atoms = PDBParser.parse_text(line + "\n")
    assert atoms[0]['elem'] == 'C'
    assert atoms[0]['is_ca'] is True


def test_calcium_and_zinc_ions_detected_from_hetatm():
    txt = "\n".join([
        atom_line(1, 'CA', 'CA', 'A', 101, 0, 0, 0, het=True),
        atom_line(2, 'ZN', 'ZN', 'A', 102, 5, 0, 0, het=True),
    ]) + "\n"
    atoms = PDBParser.parse_text(txt)
    assert [a['elem'] for a in atoms] == ['CA', 'ZN']
    assert not atoms[0]['is_ca']                 # a calcium ion is not an alpha carbon


def test_hydrogen_names_not_mistaken_for_mercury():
    assert infer_element('HG21', 'THR', False) == 'H'
    assert infer_element(' HG ', 'HG', True) == 'DEFAULT'   # real mercury ion: unknown element


def test_blank_bfactor_gets_numeric_default():
    line = atom_line(1, 'CA', 'ALA', 'A', 1, 1.0, 2.0, 3.0, elem='C')
    line = line[:60] + ' ' * 6 + line[66:]
    atoms = PDBParser.parse_text(line + "\n")
    assert isinstance(atoms[0]['bfactor'], float)


def test_multiple_ions_of_same_type_in_one_chain_are_all_inorganic():
    txt = "\n".join(atom_line(i, 'ZN', 'ZN', 'A', 100 + i, i * 6.0, 0, 0, het=True) for i in range(1, 5)) + "\n"
    atoms = PDBParser.parse_text(txt)
    assert {a['category'] for a in atoms} == {'inorganic'}


def test_sulfate_is_inorganic_and_ligand_is_organic():
    lines = []
    for k, (n, e) in enumerate([('S', 'S'), ('O1', 'O'), ('O2', 'O'), ('O3', 'O'), ('O4', 'O')]):
        lines.append(atom_line(k + 1, n, 'SO4', 'A', 201, k, 0, 0, elem=e, het=True))
    for k, (n, e) in enumerate([('C1', 'C'), ('C2', 'C'), ('O1', 'O')]):
        lines.append(atom_line(10 + k, n, 'LIG', 'A', 202, k, 5, 0, elem=e, het=True))
    atoms = PDBParser.parse_text("\n".join(lines) + "\n")
    cats = {a['res_name']: a['category'] for a in atoms}
    assert cats == {'SO4': 'inorganic', 'LIG': 'organic'}


def test_water_is_solvent_and_mse_is_polymer():
    txt = "\n".join([
        atom_line(1, 'O', 'HOH', 'A', 300, 0, 0, 0, elem='O', het=True),
        atom_line(2, 'CA', 'MSE', 'A', 5, 1, 1, 1, elem='C', het=True),
    ]) + "\n"
    atoms = PDBParser.parse_text(txt)
    assert atoms[0]['category'] == 'solvent'
    assert atoms[1]['category'] == 'polymer' and atoms[1]['is_ca']


def test_only_first_model_by_default_and_all_on_request():
    m1 = atom_line(1, 'CA', 'ALA', 'A', 1, 0, 0, 0, elem='C')
    m2 = atom_line(1, 'CA', 'ALA', 'A', 1, 9, 9, 9, elem='C')
    txt = f"MODEL        1\n{m1}\nENDMDL\nMODEL        2\n{m2}\nENDMDL\n"
    atoms, rep = PDBParser.parse_with_report(txt)
    assert len(atoms) == 1 and atoms[0]['x'] == 0.0
    assert rep.n_models == 2 and rep.skipped_other_models == 1
    assert len(PDBParser.parse_text(txt, model='all')) == 2
    assert PDBParser.parse_text(txt, model=2)[0]['x'] == 9.0


def test_altloc_keeps_first_conformer_per_residue():
    txt = "\n".join([
        atom_line(1, 'CA', 'ALA', 'A', 1, 0, 0, 0, elem='C', alt='B'),
        atom_line(2, 'CB', 'ALA', 'A', 1, 1, 0, 0, elem='C', alt='B'),
        atom_line(3, 'CA', 'ALA', 'A', 1, 5, 0, 0, elem='C', alt='A'),
    ]) + "\n"
    atoms, rep = PDBParser.parse_with_report(txt)
    assert len(atoms) == 2 and all(a['x'] in (0.0, 1.0) for a in atoms)   # B chosen (first seen)
    assert rep.skipped_altloc == 1


def test_insertion_codes_are_preserved():
    txt = "\n".join([
        atom_line(1, 'CA', 'ALA', 'A', 52, 0, 0, 0, elem='C'),
        atom_line(2, 'CA', 'GLY', 'A', 52, 3.8, 0, 0, elem='C', icode='A'),
    ]) + "\n"
    atoms = PDBParser.parse_text(txt)
    assert [a['icode'] for a in atoms] == ['', 'A']


def test_chain_ids_are_case_sensitive_and_blank_chain_gets_default():
    txt = "\n".join([
        atom_line(1, 'CA', 'ALA', 'a', 1, 0, 0, 0, elem='C'),
        atom_line(2, 'CA', 'ALA', 'A', 1, 3.8, 0, 0, elem='C'),
        atom_line(3, 'CA', 'ALA', ' ', 1, 7.6, 0, 0, elem='C'),
    ]) + "\n"
    atoms = PDBParser.parse_text(txt)
    assert atoms[0]['chain'] == 'a' and atoms[1]['chain'] == 'A'
    assert atoms[2]['chain'] == '_'          # 'A' already taken by an explicit chain


def test_report_counts_malformed_lines():
    txt = "ATOM      1  CA  ALA A   1\n" + atom_line(2, 'CA', 'ALA', 'A', 1, 'x' and 0, 0, 0, elem='C') + "\n"
    bad = atom_line(3, 'CA', 'ALA', 'A', 2, 0, 0, 0, elem='C')
    bad = bad[:30] + "  abc.def" + bad[39:]
    atoms, rep = PDBParser.parse_with_report(txt + bad + "\n")
    assert rep.skipped_short == 1 and rep.skipped_bad_coord == 1 and len(atoms) == 1


def test_secondary_structure_from_helix_records():
    coords = helix_ca(12)
    txt = "HELIX    1   1 ALA A    3  ALA A    8  1                                   6\n" + ca_pdb(coords)
    atoms, rep = PDBParser.parse_with_report(txt)
    ss = {a['resi']: a['ss'] for a in atoms}
    assert rep.ss_source == 'file'
    assert ss[3] == ss[8] == 'H' and ss[1] == ss[12] == 'C'


def test_secondary_structure_heuristic_detects_ideal_helix():
    atoms, rep = PDBParser.parse_with_report(ca_pdb(helix_ca(20)))
    assert rep.ss_source == 'heuristic'
    assert sum(a['ss'] == 'H' for a in atoms) >= 14


def test_find_bonds_uses_covalent_radii_and_skips_metals_and_hh():
    lines = [
        atom_line(1, 'C1', 'LIG', 'A', 1, 0.0, 0, 0, elem='C', het=True),
        atom_line(2, 'C2', 'LIG', 'A', 1, 1.54, 0, 0, elem='C', het=True),     # C-C bond
        atom_line(3, 'S1', 'LIG', 'A', 1, 5.0, 0, 0, elem='S', het=True),
        atom_line(4, 'S2', 'LIG', 'A', 1, 7.05, 0, 0, elem='S', het=True),     # S-S 2.05 (disulfide)
        atom_line(5, 'ZN', 'ZN', 'A', 2, 1.54, 2.0, 0, elem='ZN', het=True),   # metal: no auto bond
        atom_line(6, 'H1', 'LIG', 'A', 1, 10.0, 0, 0, elem='H', het=True),
        atom_line(7, 'H2', 'LIG', 'A', 1, 10.8, 0, 0, elem='H', het=True),     # H-H: no bond
    ]
    atoms = PDBParser.parse_text("\n".join(lines) + "\n")
    bonds = {tuple(sorted(b)) for b in PDBParser.find_bonds(atoms)}
    assert bonds == {(0, 1), (2, 3)}


def test_bonds_never_cross_models():
    a = atom_line(1, 'C1', 'LIG', 'A', 1, 0, 0, 0, elem='C', het=True)
    b = atom_line(1, 'C2', 'LIG', 'A', 1, 1.5, 0, 0, elem='C', het=True)
    atoms = PDBParser.parse_text(f"MODEL 1\n{a}\nENDMDL\nMODEL 2\n{b}\nENDMDL\n", model='all')
    assert PDBParser.find_bonds(atoms) == []


MMCIF = """data_TEST
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.auth_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.B_iso_or_equiv
_atom_site.auth_asym_id
_atom_site.auth_comp_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
ATOM 1 N N . ALA A 1 10 ? 1.000 2.000 3.000 11.50 B ALA N 1
ATOM 2 C CA . ALA A 1 10 ? 2.000 2.000 3.000 12.50 B ALA CA 1
HETATM 3 CA CA . CA C . 101 ? 9.000 9.000 9.000 30.00 B CA CA 1
HETATM 4 O "O5'" . LIG D . 201 ? 5.000 5.000 5.000 30.00 B LIG "O5'" 1
ATOM 5 C CA . ALA A 1 10 ? 7.000 7.000 7.000 12.50 B ALA CA 2
#
"""


def test_mmcif_parser_uses_author_numbering_and_infers_calcium_ion():
    atoms, rep = parse_mmcif_text(MMCIF)
    assert rep.fmt == 'mmcif' and rep.n_models == 2 and len(atoms) == 4
    ca_alpha = [a for a in atoms if a['name'] == 'CA' and a['res_name'] == 'ALA'][0]
    assert ca_alpha['chain'] == 'B' and ca_alpha['resi'] == 10 and ca_alpha['is_ca']
    ion = [a for a in atoms if a['res_name'] == 'CA'][0]
    assert ion['elem'] == 'CA' and ion['category'] == 'inorganic'
    assert [a for a in atoms if a['res_name'] == 'LIG'][0]['name'] == "O5'"


def test_parse_structure_text_autodetects_format():
    atoms, rep = parse_structure_text(MMCIF, "x.cif")
    assert rep.fmt == 'mmcif'
    atoms2, rep2 = parse_structure_text(ca_pdb(helix_ca(6)), "x.pdb")
    assert rep2.fmt == 'pdb' and len(atoms2) == 6


from yoda_core.structure import (
    PDBParser, analyze_structure, chain_sequences, compute_ramachandran,
    find_binding_site_residues, format_pdb, infer_element, parse_mmcif_text,
    parse_structure_text,
)
from yoda_core.selection import SelectionEngine


def test_pdb_writer_roundtrip():
    atoms = PDBParser.parse_text(ca_pdb(helix_ca(8)))
    text = format_pdb(atoms)
    back = PDBParser.parse_text(text)
    assert len(back) == len(atoms)
    for a, b in zip(atoms, back):
        assert (a['name'], a['res_name'], a['chain'], a['resi']) == (b['name'], b['res_name'], b['chain'], b['resi'])
        assert abs(a['x'] - b['x']) < 1e-3 and abs(a['z'] - b['z']) < 1e-3


def test_transition_metals_and_unknown_two_letter_elements_not_corrupted_to_carbon():
    txt = "\n".join([
        atom_line(1, 'CU', 'CU', 'A', 101, 0, 0, 0, elem='CU', het=True),
        atom_line(2, 'CO', 'CO', 'A', 102, 5, 0, 0, elem='CO', het=True),
        atom_line(3, 'MN', 'MN', 'A', 103, 10, 0, 0, elem='MN', het=True),
        atom_line(4, 'NI', 'NI', 'A', 104, 15, 0, 0, elem='NI', het=True),
        atom_line(5, 'SE', 'MSE', 'A', 105, 20, 0, 0, elem='SE', het=True),
        atom_line(6, 'CD', 'CD', 'A', 106, 25, 0, 0, elem='CD', het=True),   # Cadmium: unknown 2-letter
    ]) + "\n"
    atoms = PDBParser.parse_text(txt)
    assert [a['elem'] for a in atoms[:5]] == ['CU', 'CO', 'MN', 'NI', 'SE']
    # Cadmium must NOT be corrupted to 'C' (Carbon) and must remain inorganic
    assert atoms[5]['elem'] == 'DEFAULT'
    assert atoms[5]['category'] == 'inorganic'
    # Charge suffixes like 'C+' or 'O-' still resolve to 'C' / 'O'
    assert infer_element(' C1 ', 'LIG', True, 'C+') == 'C'


def test_solvent_and_interchain_spurious_bonds_filtered():
    lines = [
        # Two water molecules with a steric clash (1.6 A apart) -> NO bond across residues
        atom_line(1, 'O', 'HOH', 'A', 301, 0.0, 0.0, 0.0, elem='O', het=True),
        atom_line(2, 'O', 'HOH', 'A', 302, 1.6, 0.0, 0.0, elem='O', het=True),
        # Explicit water hydrogen in the SAME HOH 301 residue (0.96 A) -> bonds to O of 301
        atom_line(3, 'H1', 'HOH', 'A', 301, 0.0, 0.96, 0.0, elem='H', het=True),
        # Two carbons in different chains with a steric clash (1.5 A) -> NO inter-chain C-C bond
        atom_line(4, 'CA', 'ALA', 'A', 10, 10.0, 0.0, 0.0, elem='C'),
        atom_line(5, 'CA', 'ALA', 'B', 10, 11.5, 0.0, 0.0, elem='C'),
        # Inter-chain disulfide bridge (S-S 2.05 A across Chain A and Chain B) -> bonded!
        atom_line(6, 'SG', 'CYS', 'A', 20, 20.0, 0.0, 0.0, elem='S'),
        atom_line(7, 'SG', 'CYS', 'B', 20, 22.05, 0.0, 0.0, elem='S'),
    ]
    atoms = PDBParser.parse_text("\n".join(lines) + "\n")
    bonds = {tuple(sorted(b)) for b in PDBParser.find_bonds(atoms)}
    assert bonds == {(0, 2), (5, 6)}


def test_negative_resi_preserved_in_format_pdb():
    lines = [
        atom_line(1, 'CA', 'ALA', 'A', -5, 0.0, 0.0, 0.0, elem='C'),
        atom_line(2, 'CA', 'GLY', 'A', -1, 3.8, 0.0, 0.0, elem='C'),
        atom_line(3, 'CA', 'VAL', 'A', 0, 7.6, 0.0, 0.0, elem='C'),
        atom_line(4, 'CA', 'LEU', 'A', 12, 11.4, 0.0, 0.0, elem='C'),
    ]
    atoms = PDBParser.parse_text("\n".join(lines) + "\n")
    back = PDBParser.parse_text(format_pdb(atoms))
    assert [a['resi'] for a in back] == [-5, -1, 0, 12]


def test_within_selection_does_not_bleed_across_models():
    m1 = "\n".join([
        atom_line(1, 'CA', 'ALA', 'A', 1, 0.0, 0.0, 0.0, elem='C'),
        atom_line(2, 'C1', 'LIG', 'A', 50, 2.0, 0.0, 0.0, elem='C', het=True),
    ])
    m2 = "\n".join([
        atom_line(1, 'CA', 'ALA', 'A', 1, 2.0, 0.0, 0.0, elem='C'),  # close to Model 1's LIG, but no LIG in Model 2
    ])
    atoms = PDBParser.parse_text(f"MODEL 1\n{m1}\nENDMDL\nMODEL 2\n{m2}\nENDMDL\n", model='all')
    sel = SelectionEngine.execute("within 3.0 of organic", atoms)
    # Only Model 1 atoms (indices 0 and 1) should be selected; Model 2 atom (index 2) must not match Model 1's ligand
    assert sel == {0, 1}


def test_biophysical_analysis_ramachandran_and_binding_pockets():
    # Construct a 3-residue full-backbone peptide (ALA-GLY-VAL) + organic ligand + CU ion
    lines = [
        atom_line(1, 'N', 'ALA', 'A', 1, 0.0, 0.0, 0.0, elem='N'),
        atom_line(2, 'CA', 'ALA', 'A', 1, 1.46, 0.0, 0.0, elem='C'),
        atom_line(3, 'C', 'ALA', 'A', 1, 2.00, 1.42, 0.0, elem='C'),
        atom_line(4, 'N', 'GLY', 'A', 2, 3.30, 1.60, 0.0, elem='N'),
        atom_line(5, 'CA', 'GLY', 'A', 2, 3.95, 2.90, 0.0, elem='C'),
        atom_line(6, 'C', 'GLY', 'A', 2, 5.45, 2.80, 0.5, elem='C'),
        atom_line(7, 'N', 'VAL', 'A', 3, 6.10, 1.65, 0.5, elem='N'),
        atom_line(8, 'CA', 'VAL', 'A', 3, 7.55, 1.55, 0.5, elem='C'),
        atom_line(9, 'C', 'VAL', 'A', 3, 8.10, 0.15, 0.5, elem='C'),
        # Ligand near residue 2
        atom_line(10, 'C1', 'LIG', 'A', 100, 4.0, 4.5, 0.0, elem='C', het=True),
        atom_line(11, 'O1', 'LIG', 'A', 100, 5.2, 4.5, 0.0, elem='O', het=True),
        # Copper cofactor near residue 3
        atom_line(12, 'CU', 'CU', 'A', 101, 7.55, 1.55, 3.2, elem='CU', het=True),
    ]
    atoms = PDBParser.parse_text("\n".join(lines) + "\n")
    seqs = chain_sequences(atoms)
    assert seqs == {'A': 'AGV'}

    rama = compute_ramachandran(atoms)
    assert len(rama) == 1 and rama[0]['res_name'] == 'GLY'
    assert -180.0 <= rama[0]['phi'] <= 180.0
    assert -180.0 <= rama[0]['psi'] <= 180.0

    sites = find_binding_site_residues(atoms, cutoff=4.5)
    assert len(sites) == 2
    lig_names = {s['ligand_name'] for s in sites}
    assert lig_names == {'LIG', 'CU'}

    summary = analyze_structure(atoms)
    assert summary['n_atoms'] == 12
    assert summary['radius_of_gyration'] > 1.0
    assert summary['ramachandran_summary']['n_evaluated'] == 1
    assert summary['sequences'] == {'A': 'AGV'}


def test_nucleic_three_letter_codes_use_nuc3to1():
    """Regression (QW-4): 3-letter nucleic residue names (ADE/CYT/GUA/URA/THY) map via NUC3TO1."""
    from yoda_core.structure import extract_chain_residues

    res_names = ['ADE', 'CYT', 'GUA', 'URA', 'THY']
    lines = [
        atom_line(i + 1, "C4'", rname, 'A', i + 1, float(i * 6), 0.0, 0.0, elem='C')
        for i, rname in enumerate(res_names)
    ]
    atoms = PDBParser.parse_text("\n".join(lines) + "\n")
    assert chain_sequences(atoms) == {'A': 'ACGUT'}
    extracted = extract_chain_residues(atoms)
    assert [r['one_letter'] for r in extracted['A']] == ['A', 'C', 'G', 'U', 'T']


def test_mmcif_comment_inside_loop_and_missing_auth_fallback():
    """Regression (QW-4): '#' comments inside loop_ do not truncate rows, and '?'/'.' fall back to label_*."""
    cif_with_comments_and_missing = """data_TEST2
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.auth_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.B_iso_or_equiv
_atom_site.auth_asym_id
_atom_site.auth_comp_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
ATOM 1 C CA . ALA A 1 ? ? 1.000 2.000 3.000 10.00 ? ? ? 1
# inline comment inside loop_ must not abort parsing
ATOM 2 C CA . GLY A 2 . ? 4.000 5.000 6.000 12.00 . . . 1
#
"""
    atoms, rep = parse_mmcif_text(cif_with_comments_and_missing)
    assert len(atoms) == 2
    assert rep.bad_resi == 0
    assert atoms[0]['chain'] == 'A' and atoms[0]['resi'] == 1
    assert atoms[0]['res_name'] == 'ALA' and atoms[0]['name'] == 'CA'
    assert atoms[1]['chain'] == 'A' and atoms[1]['resi'] == 2
    assert atoms[1]['res_name'] == 'GLY' and atoms[1]['name'] == 'CA'

