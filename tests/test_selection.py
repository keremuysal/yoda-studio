import pytest

from yoda_core.selection import SelectionEngine, SelectionError


def mk(chain, resi, name, elem='C', category='polymer', res='ALA', icode='', het=False, nuc=False,
       xyz=(0.0, 0.0, 0.0)):
    return {'chain': chain, 'resi': resi, 'name': name, 'elem': elem, 'category': category,
            'res_name': res, 'icode': icode, 'is_het': het, 'is_nucleic': nuc,
            'x': xyz[0], 'y': xyz[1], 'z': xyz[2]}


@pytest.fixture
def atoms():
    return [
        mk('A', 12, "O5'", 'O', res='DG', nuc=True),                # 0
        mk('A', 55, 'CA'),                                         # 1
        mk('A', 60, 'CA'),                                         # 2
        mk('A', -3, 'CA'),                                         # 3
        mk('B', 52, 'CA', icode='A', xyz=(10, 0, 0)),              # 4
        mk('B', 52, 'N', 'N', icode='', xyz=(11, 0, 0)),           # 5
        mk('B', 70, 'CB', category='organic', het=True, res='LIG', xyz=(12, 0, 0)),   # 6
        mk('B', 80, 'O', 'O', category='solvent', het=True, res='HOH', xyz=(40, 0, 0)),  # 7
    ]


def sel(q, atoms):
    return SelectionEngine.select(q, atoms)


def test_resi_list_with_and_without_space_after_comma(atoms):
    assert sel("resi 10-50,60", atoms) == {0, 2}
    assert sel("resi 10-50, 60", atoms) == {0, 2}          # previously a syntax error
    assert sel("resi 10-50 , 60", atoms) == {0, 2}


def test_negative_residue_numbers(atoms):
    assert sel("resi -3", atoms) == {3}
    assert sel("resi -5--1", atoms) == {3}


def test_nucleic_acid_atom_names_with_prime(atoms):
    assert sel("name O5'", atoms) == {0}


def test_insertion_code(atoms):
    assert sel("resi 52A", atoms) == {4}
    assert sel("resi 52", atoms) == {4, 5}


def test_chain_is_case_sensitive_but_lists_work(atoms):
    assert sel("chain a", atoms) == set()
    assert sel("chain A,B", atoms) == set(range(8))


def test_boolean_precedence_and_parentheses(atoms):
    assert sel("chain A and name CA or chain B and name N", atoms) == {1, 2, 3, 5}
    assert sel("chain A and (name CA or name O5')", atoms) == {0, 1, 2, 3}
    assert sel("not chain A", atoms) == {4, 5, 6, 7}


def test_flags_and_resn(atoms):
    assert sel("organic", atoms) == {6}
    assert sel("solvent", atoms) == {7}
    assert sel("nucleic", atoms) == {0}
    assert sel("protein", atoms) == {1, 2, 3, 4, 5}
    assert sel("resn lig", atoms) == {6}
    assert sel("all", atoms) == set(range(8))
    assert sel("hetatm", atoms) == {6, 7}


def test_within_distance(atoms):
    assert sel("within 2.5 of resi 52A", atoms) == {4, 5, 6}
    assert sel("within 2.5 of resi 52A and not resi 52A", atoms) == {5, 6}


def test_empty_selection_selects_all(atoms):
    assert sel("", atoms) == set(range(8))
    assert sel("   ", atoms) == set(range(8))


@pytest.mark.parametrize("query,code", [
    ("resi abc", 'invalid_resi'),
    ("resi", 'missing_value'),
    ("chain A and", 'syntax'),
    ("(chain A", 'syntax'),
    ("CA", 'missing_keyword'),
    ("name C#", 'bad_char'),
    ("within x of all", 'invalid_number'),
])
def test_errors_are_structured(atoms, query, code):
    with pytest.raises(SelectionError) as e:
        sel(query, atoms)
    assert e.value.code == code


def test_legacy_execute_returns_string_on_error(atoms):
    assert isinstance(SelectionEngine.execute("resi abc", atoms), str)
    assert SelectionEngine.execute("chain A", atoms) == {0, 1, 2, 3}


def test_ampersand_and_pipe_boolean_operators(atoms):
    """Regression (QW-4): & and | operators work with or without surrounding spaces."""
    assert sel("chain A & name CA", atoms) == {1, 2, 3}
    assert sel("chain A&name CA", atoms) == {1, 2, 3}
    assert sel("chain A | chain B", atoms) == set(range(8))
    assert sel("(chain A & name CA) | (chain B & name N)", atoms) == {1, 2, 3, 5}


def test_quoted_matcher_values_strip_outer_quotes(atoms):
    """Regression (QW-4): Quoted values in _Matcher strip outer quotes while keeping nucleic primes."""
    assert sel('name "O5\'"', atoms) == {0}
    assert sel("name 'CA'", atoms) == {1, 2, 3, 4}
    assert sel('resn "LIG"', atoms) == {6}
    assert sel("chain 'A', \"B\"", atoms) == set(range(8))
