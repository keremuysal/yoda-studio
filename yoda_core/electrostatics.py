"""Electrostatic Surface Potential (ESP) calculation engine (pure Python/NumPy/SciPy, no Qt).

Provides:
- AMBER99 partial atomic charges for 20 standard amino acids and nucleic acids.
- Formal charges for ionic cofactors (MG2+, ZN2+, NA+, CL-, etc.).
- Coulombic electrostatic potential computation with solvent/protein dielectric or
  distance-dependent dielectric models.
- Thermal voltage normalization (k_B * T / e) and clamped output [-10, +10].
- Vectorized chunked evaluation with spatial cutoff (cKDTree-compatible).
"""
from __future__ import annotations

from itertools import chain

import numpy as np
from scipy.spatial import cKDTree

# Physical constants
# Coulomb constant k_e = 1 / (4 * pi * eps_0) ~= 8.9875517923e9 N m^2 / C^2
# Elementary charge e ~= 1.602176634e-19 C
# 1 Angstrom = 1e-10 m
# Boltzmann constant k_B = 1.380649e-23 J / K
# Temperature T = 298.15 K
# Thermal voltage V_th = k_B * T / e ~= 0.02569257 V
# Conversion factor C_THERMAL converts (q in e) / (r in Angstrom) into thermal voltage units (k_B * T / e):
# C_THERMAL = (k_e * e / 1e-10) / (k_B * T / e) = (8.98755e9 * 1.6021766e-19 / 1e-10) / 0.02569257 ~= 560.4583
C_THERMAL = 560.4583

DEFAULT_DIELECTRIC_SOLVENT = 78.5
DEFAULT_DIELECTRIC_PROTEIN = 4.0
DEFAULT_CUTOFF = 15.0
MIN_DISTANCE = 0.5
ESP_CLAMP_MIN = -10.0
ESP_CLAMP_MAX = 10.0

# ---------------------------------------------------------------------------
# AMBER99 Partial Charges Dictionary
# ---------------------------------------------------------------------------
AMBER_PARTIAL_CHARGES: dict[str, dict[str, float]] = {
    # 20 Standard Amino Acids (AMBER99 / ff14SB all-atom)
    'ALA': {
        'N': -0.4157, 'H': 0.2719, 'CA': 0.0337, 'HA': 0.0823, 'CB': -0.1825,
        'HB1': 0.0603, 'HB2': 0.0603, 'HB3': 0.0603, 'C': 0.5973, 'O': -0.5679
    },
    'ARG': {
        'N': -0.3479, 'H': 0.2747, 'CA': -0.2637, 'HA': 0.1560, 'CB': -0.0007,
        'HB2': 0.0327, 'HB3': 0.0327, 'CG': 0.0390, 'HG2': 0.0285, 'HG3': 0.0285,
        'CD': 0.0486, 'HD2': 0.0687, 'HD3': 0.0687, 'NE': -0.5295, 'HE': 0.3456,
        'CZ': 0.8076, 'NH1': -0.8627, 'HH11': 0.4478, 'HH12': 0.4478,
        'NH2': -0.8627, 'HH21': 0.4478, 'HH22': 0.4478, 'C': 0.7341, 'O': -0.5894
    },
    'ASN': {
        'N': -0.4157, 'H': 0.2719, 'CA': -0.0036, 'HA': 0.0934, 'CB': -0.2041,
        'HB2': 0.0797, 'HB3': 0.0797, 'CG': 0.5554, 'OD1': -0.5521, 'ND2': -0.6014,
        'HD21': 0.3496, 'HD22': 0.3496, 'C': 0.5973, 'O': -0.5679
    },
    'ASP': {
        'N': -0.5163, 'H': 0.2936, 'CA': 0.0387, 'HA': 0.0880, 'CB': -0.0303,
        'HB2': 0.0799, 'HB3': 0.0799, 'CG': 0.7994, 'OD1': -0.8014, 'OD2': -0.8014,
        'C': 0.5973, 'O': -0.5679
    },
    'CYS': {
        'N': -0.4157, 'H': 0.2719, 'CA': -0.0249, 'HA': 0.1130, 'CB': -0.1231,
        'HB2': 0.1112, 'HB3': 0.1112, 'SG': -0.3119, 'HG': 0.1933, 'C': 0.5973, 'O': -0.5679
    },
    'GLN': {
        'N': -0.4157, 'H': 0.2719, 'CA': 0.0166, 'HA': 0.0882, 'CB': 0.0034,
        'HB2': 0.0352, 'HB3': 0.0352, 'CG': -0.0645, 'HG2': 0.0452, 'HG3': 0.0452,
        'CD': 0.5554, 'OE1': -0.5521, 'NE2': -0.6014, 'HE21': 0.3496, 'HE22': 0.3496,
        'C': 0.5973, 'O': -0.5679
    },
    'GLU': {
        'N': -0.5163, 'H': 0.2936, 'CA': 0.0397, 'HA': 0.1105, 'CB': 0.0560,
        'HB2': -0.0173, 'HB3': -0.0173, 'CG': -0.0425, 'HG2': 0.0617, 'HG3': 0.0617,
        'CD': 0.8054, 'OE1': -0.8188, 'OE2': -0.8188, 'C': 0.5973, 'O': -0.5679
    },
    'GLY': {
        'N': -0.4157, 'H': 0.2719, 'CA': -0.0252, 'HA2': 0.0698, 'HA3': 0.0698,
        'C': 0.5973, 'O': -0.5679
    },
    'HIS': {
        'N': -0.4157, 'H': 0.2719, 'CA': 0.0189, 'HA': 0.0905, 'CB': -0.0538,
        'HB2': 0.0457, 'HB3': 0.0457, 'CG': -0.0274, 'ND1': -0.3811, 'HD1': 0.3649,
        'CD2': 0.1293, 'HD2': 0.1156, 'CE1': 0.2057, 'HE1': 0.1387, 'NE2': -0.5728,
        'C': 0.5973, 'O': -0.5679
    },
    'HID': {
        'N': -0.4157, 'H': 0.2719, 'CA': 0.0189, 'HA': 0.0905, 'CB': -0.0538,
        'HB2': 0.0457, 'HB3': 0.0457, 'CG': -0.0274, 'ND1': -0.3811, 'HD1': 0.3649,
        'CD2': 0.1293, 'HD2': 0.1156, 'CE1': 0.2057, 'HE1': 0.1387, 'NE2': -0.5728,
        'C': 0.5973, 'O': -0.5679
    },
    'HIE': {
        'N': -0.4157, 'H': 0.2719, 'CA': 0.0189, 'HA': 0.0905, 'CB': -0.0538,
        'HB2': 0.0457, 'HB3': 0.0457, 'CG': -0.0274, 'ND1': -0.5728, 'CD2': 0.1293,
        'HD2': 0.1156, 'CE1': 0.2057, 'HE1': 0.1387, 'NE2': -0.3811, 'HE2': 0.3649,
        'C': 0.5973, 'O': -0.5679
    },
    'HIP': {
        'N': -0.3479, 'H': 0.2747, 'CA': -0.1354, 'HA': 0.1212, 'CB': -0.0414,
        'HB2': 0.0810, 'HB3': 0.0810, 'CG': -0.0012, 'ND1': -0.1513, 'HD1': 0.3866,
        'CD2': -0.1141, 'HD2': 0.2317, 'CE1': -0.0170, 'HE1': 0.2681, 'NE2': -0.1718,
        'HE2': 0.3911, 'C': 0.7341, 'O': -0.5894
    },
    'ILE': {
        'N': -0.4157, 'H': 0.2719, 'CA': -0.0597, 'HA': 0.0869, 'CB': 0.1303,
        'HB': -0.0300, 'CG1': -0.0430, 'HG12': 0.0235, 'HG13': 0.0235, 'CG2': -0.3204,
        'HG21': 0.0880, 'HG22': 0.0880, 'HG23': 0.0880, 'CD1': -0.0683, 'HD11': 0.0235,
        'HD12': 0.0235, 'HD13': 0.0235, 'C': 0.5973, 'O': -0.5679
    },
    'LEU': {
        'N': -0.4157, 'H': 0.2719, 'CA': -0.0518, 'HA': 0.0922, 'CB': -0.1102,
        'HB2': 0.0458, 'HB3': 0.0458, 'CG': 0.3531, 'HG': -0.0361, 'CD1': -0.4121,
        'HD11': 0.1000, 'HD12': 0.1000, 'HD13': 0.1000, 'CD2': -0.4121, 'HD21': 0.1000,
        'HD22': 0.1000, 'HD23': 0.1000, 'C': 0.5973, 'O': -0.5679
    },
    'LYS': {
        'N': -0.3479, 'H': 0.2747, 'CA': -0.2400, 'HA': 0.1425, 'CB': -0.0094,
        'HB2': 0.0362, 'HB3': 0.0362, 'CG': 0.0187, 'HG2': 0.0103, 'HG3': 0.0103,
        'CD': -0.0479, 'HD2': 0.0621, 'HD3': 0.0621, 'CE': -0.0143, 'HE2': 0.1147,
        'HE3': 0.1147, 'NZ': -0.3854, 'HZ1': 0.3400, 'HZ2': 0.3400, 'HZ3': 0.3400,
        'C': 0.7341, 'O': -0.5894
    },
    'MET': {
        'N': -0.4157, 'H': 0.2719, 'CA': -0.0237, 'HA': 0.0883, 'CB': 0.0449,
        'HB2': 0.0292, 'HB3': 0.0292, 'CG': -0.0543, 'HG2': 0.0694, 'HG3': 0.0694,
        'SD': -0.2736, 'CE': -0.0536, 'HE1': 0.0684, 'HE2': 0.0684, 'HE3': 0.0684,
        'C': 0.5973, 'O': -0.5679
    },
    'PHE': {
        'N': -0.4157, 'H': 0.2719, 'CA': -0.0011, 'HA': 0.0978, 'CB': -0.0343,
        'HB2': 0.0295, 'HB3': 0.0295, 'CG': 0.0118, 'CD1': -0.1256, 'HD1': 0.1330,
        'CD2': -0.1256, 'HD2': 0.1330, 'CE1': -0.1704, 'HE1': 0.1430, 'CE2': -0.1704,
        'HE2': 0.1430, 'CZ': -0.1072, 'HZ': 0.1300, 'C': 0.5973, 'O': -0.5679
    },
    'PRO': {
        'N': -0.2548, 'CD': 0.0192, 'HD2': 0.0390, 'HD3': 0.0390, 'CG': 0.0189,
        'HG2': 0.0237, 'HG3': 0.0237, 'CB': -0.0253, 'HB2': 0.0287, 'HB3': 0.0287,
        'CA': -0.0334, 'HA': 0.0637, 'C': 0.5973, 'O': -0.5679
    },
    'SER': {
        'N': -0.4157, 'H': 0.2719, 'CA': -0.0249, 'HA': 0.0843, 'CB': 0.2117,
        'HB2': 0.0352, 'HB3': 0.0352, 'OG': -0.6546, 'HG': 0.4275, 'C': 0.5973, 'O': -0.5679
    },
    'THR': {
        'N': -0.4157, 'H': 0.2719, 'CA': -0.0389, 'HA': 0.1007, 'CB': 0.3654,
        'HB': 0.0043, 'OG1': -0.6761, 'HG1': 0.4102, 'CG2': -0.2438, 'HG21': 0.0642,
        'HG22': 0.0642, 'HG23': 0.0642, 'C': 0.5973, 'O': -0.5679
    },
    'TRP': {
        'N': -0.4157, 'H': 0.2719, 'CA': -0.0275, 'HA': 0.1123, 'CB': -0.0050,
        'HB2': 0.0339, 'HB3': 0.0339, 'CG': -0.1415, 'CD1': -0.0272, 'HD1': 0.2057,
        'NE1': -0.3418, 'HE1': 0.3412, 'CE2': 0.1380, 'CD2': -0.0450, 'CE3': -0.2314,
        'HE3': 0.1453, 'CZ3': -0.1866, 'HZ3': 0.1400, 'CH2': -0.1133, 'HH2': 0.1340,
        'CZ2': -0.1983, 'HZ2': 0.1444, 'C': 0.5973, 'O': -0.5679
    },
    'TYR': {
        'N': -0.4157, 'H': 0.2719, 'CA': -0.0014, 'HA': 0.0876, 'CB': -0.0174,
        'HB2': 0.0295, 'HB3': 0.0295, 'CG': -0.0011, 'CD1': -0.1906, 'HD1': 0.1699,
        'CD2': -0.1906, 'HD2': 0.1699, 'CE1': -0.2341, 'HE1': 0.1656, 'CE2': -0.2341,
        'HE2': 0.1656, 'CZ': 0.3276, 'OH': -0.5575, 'HH': 0.3995, 'C': 0.5973, 'O': -0.5679
    },
    'VAL': {
        'N': -0.4157, 'H': 0.2719, 'CA': -0.0875, 'HA': 0.0987, 'CB': 0.2985,
        'HB': -0.0297, 'CG1': -0.3164, 'HG11': 0.0787, 'HG12': 0.0787, 'HG13': 0.0787,
        'CG2': -0.3164, 'HG21': 0.0787, 'HG22': 0.0787, 'HG23': 0.0787, 'C': 0.5973, 'O': -0.5679
    },
    # Nucleic Acids (DNA: DA, DT, DG, DC; RNA: A, U, G, C)
    # Backbone phosphate has O1P, O2P ~= -0.78e, P ~= +1.166e; net residue charge = -1.0e
    'DA': {
        'P': 1.1659, 'O1P': -0.7761, 'OP1': -0.7761, 'O2P': -0.7761, 'OP2': -0.7761,
        'O5\'': -0.4954, 'C5\'': -0.0069, 'H5\'1': 0.0740, 'H5\'2': 0.0740,
        'C4\'': 0.1629, 'H4\'': 0.1129, 'O4\'': -0.3691, 'C1\'': 0.2015, 'H1\'': 0.1060,
        'C2\'': -0.0804, 'H2\'1': 0.0718, 'H2\'2': 0.0718, 'C3\'': 0.0713, 'H3\'': 0.0985,
        'O3\'': -0.5246, 'N9': -0.0519, 'C8': 0.1472, 'H8': 0.1500, 'N7': -0.6106,
        'C5': 0.0469, 'C6': 0.6976, 'N6': -0.7570, 'H61': 0.3950, 'H62': 0.3950,
        'N1': -0.7615, 'C2': 0.5739, 'H2': 0.0610, 'N3': -0.7072, 'C4': 0.3129
    },
    'DT': {
        'P': 1.1659, 'O1P': -0.7761, 'OP1': -0.7761, 'O2P': -0.7761, 'OP2': -0.7761,
        'O5\'': -0.4954, 'C5\'': -0.0069, 'H5\'1': 0.0740, 'H5\'2': 0.0740,
        'C4\'': 0.1629, 'H4\'': 0.1129, 'O4\'': -0.3691, 'C1\'': 0.2015, 'H1\'': 0.1060,
        'C2\'': -0.0804, 'H2\'1': 0.0718, 'H2\'2': 0.0718, 'C3\'': 0.0713, 'H3\'': 0.0985,
        'O3\'': -0.5246, 'N1': -0.1557, 'C2': 0.5846, 'O2': -0.6105, 'N3': -0.4124,
        'H3': 0.3644, 'C4': 0.6653, 'O4': -0.5985, 'C5': -0.1705, 'C5M': -0.2476,
        'H51': 0.0820, 'H52': 0.0820, 'H53': 0.0820, 'C6': 0.2520, 'H6': 0.1340
    },
    'DG': {
        'P': 1.1659, 'O1P': -0.7761, 'OP1': -0.7761, 'O2P': -0.7761, 'OP2': -0.7761,
        'O5\'': -0.4954, 'C5\'': -0.0069, 'H5\'1': 0.0740, 'H5\'2': 0.0740,
        'C4\'': 0.1629, 'H4\'': 0.1129, 'O4\'': -0.3691, 'C1\'': 0.2015, 'H1\'': 0.1060,
        'C2\'': -0.0804, 'H2\'1': 0.0718, 'H2\'2': 0.0718, 'C3\'': 0.0713, 'H3\'': 0.0985,
        'O3\'': -0.5246, 'N9': -0.0601, 'C8': 0.1578, 'H8': 0.1520, 'N7': -0.5872,
        'C5': 0.2319, 'C6': 0.5471, 'O6': -0.5714, 'N1': -0.4631, 'H1': 0.3664,
        'C2': 0.6542, 'N2': -0.7630, 'H21': 0.3950, 'H22': 0.3950, 'N3': -0.6276, 'C4': 0.1873
    },
    'DC': {
        'P': 1.1659, 'O1P': -0.7761, 'OP1': -0.7761, 'O2P': -0.7761, 'OP2': -0.7761,
        'O5\'': -0.4954, 'C5\'': -0.0069, 'H5\'1': 0.0740, 'H5\'2': 0.0740,
        'C4\'': 0.1629, 'H4\'': 0.1129, 'O4\'': -0.3691, 'C1\'': 0.2015, 'H1\'': 0.1060,
        'C2\'': -0.0804, 'H2\'1': 0.0718, 'H2\'2': 0.0718, 'C3\'': 0.0713, 'H3\'': 0.0985,
        'O3\'': -0.5246, 'N1': -0.1264, 'C2': 0.7027, 'O2': -0.6247, 'N3': -0.7381,
        'C4': 0.7424, 'N4': -0.7725, 'H41': 0.3970, 'H42': 0.3970, 'C5': -0.4285,
        'H5': 0.1820, 'C6': -0.0101, 'H6': 0.2030
    },
    'A': {
        'P': 1.1659, 'O1P': -0.7761, 'OP1': -0.7761, 'O2P': -0.7761, 'OP2': -0.7761,
        'O5\'': -0.4954, 'C5\'': -0.0069, 'H5\'1': 0.0740, 'H5\'2': 0.0740,
        'C4\'': 0.1629, 'H4\'': 0.1129, 'O4\'': -0.3691, 'C1\'': 0.2015, 'H1\'': 0.1060,
        'C2\'': 0.0679, 'H2\'': 0.0985, 'O2\'': -0.6139, 'HO2\'': 0.4186,
        'C3\'': 0.0713, 'H3\'': 0.0985, 'O3\'': -0.5246, 'N9': -0.0519, 'C8': 0.1472,
        'H8': 0.1500, 'N7': -0.6106, 'C5': 0.0469, 'C6': 0.6976, 'N6': -0.7570,
        'H61': 0.3950, 'H62': 0.3950, 'N1': -0.7615, 'C2': 0.5739, 'H2': 0.0610,
        'N3': -0.7072, 'C4': 0.3129
    },
    'U': {
        'P': 1.1659, 'O1P': -0.7761, 'OP1': -0.7761, 'O2P': -0.7761, 'OP2': -0.7761,
        'O5\'': -0.4954, 'C5\'': -0.0069, 'H5\'1': 0.0740, 'H5\'2': 0.0740,
        'C4\'': 0.1629, 'H4\'': 0.1129, 'O4\'': -0.3691, 'C1\'': 0.2015, 'H1\'': 0.1060,
        'C2\'': 0.0679, 'H2\'': 0.0985, 'O2\'': -0.6139, 'HO2\'': 0.4186,
        'C3\'': 0.0713, 'H3\'': 0.0985, 'O3\'': -0.5246, 'N1': -0.1557, 'C2': 0.5846,
        'O2': -0.6105, 'N3': -0.4124, 'H3': 0.3644, 'C4': 0.6653, 'O4': -0.5985,
        'C5': -0.3475, 'H5': 0.1730, 'C6': 0.2520, 'H6': 0.1340
    },
    'G': {
        'P': 1.1659, 'O1P': -0.7761, 'OP1': -0.7761, 'O2P': -0.7761, 'OP2': -0.7761,
        'O5\'': -0.4954, 'C5\'': -0.0069, 'H5\'1': 0.0740, 'H5\'2': 0.0740,
        'C4\'': 0.1629, 'H4\'': 0.1129, 'O4\'': -0.3691, 'C1\'': 0.2015, 'H1\'': 0.1060,
        'C2\'': 0.0679, 'H2\'': 0.0985, 'O2\'': -0.6139, 'HO2\'': 0.4186,
        'C3\'': 0.0713, 'H3\'': 0.0985, 'O3\'': -0.5246, 'N9': -0.0601, 'C8': 0.1578,
        'H8': 0.1520, 'N7': -0.5872, 'C5': 0.2319, 'C6': 0.5471, 'O6': -0.5714,
        'N1': -0.4631, 'H1': 0.3664, 'C2': 0.6542, 'N2': -0.7630, 'H21': 0.3950,
        'H22': 0.3950, 'N3': -0.6276, 'C4': 0.1873
    },
    'C': {
        'P': 1.1659, 'O1P': -0.7761, 'OP1': -0.7761, 'O2P': -0.7761, 'OP2': -0.7761,
        'O5\'': -0.4954, 'C5\'': -0.0069, 'H5\'1': 0.0740, 'H5\'2': 0.0740,
        'C4\'': 0.1629, 'H4\'': 0.1129, 'O4\'': -0.3691, 'C1\'': 0.2015, 'H1\'': 0.1060,
        'C2\'': 0.0679, 'H2\'': 0.0985, 'O2\'': -0.6139, 'HO2\'': 0.4186,
        'C3\'': 0.0713, 'H3\'': 0.0985, 'O3\'': -0.5246, 'N1': -0.1264, 'C2': 0.7027,
        'O2': -0.6247, 'N3': -0.7381, 'C4': 0.7424, 'N4': -0.7725, 'H41': 0.3970,
        'H42': 0.3970, 'C5': -0.4285, 'H5': 0.1820, 'C6': -0.0101, 'H6': 0.2030
    },
}

# Alias mapping for single-letter DNA nucleotides
AMBER_PARTIAL_CHARGES['T'] = AMBER_PARTIAL_CHARGES['DT']

# Heavy-atom condensed partial charges for structures lacking explicit hydrogens
AMBER_HEAVY_CHARGES: dict[str, dict[str, float]] = {
    'ASP': {'OD1': -0.50, 'OD2': -0.50},
    'GLU': {'OE1': -0.50, 'OE2': -0.50},
    'LYS': {'NZ': 1.00},
    'ARG': {'NH1': 0.50, 'NH2': 0.50},
    'HIP': {'ND1': 0.50, 'NE2': 0.50},
    'DA': {'O1P': -0.50, 'OP1': -0.50, 'O2P': -0.50, 'OP2': -0.50},
    'DT': {'O1P': -0.50, 'OP1': -0.50, 'O2P': -0.50, 'OP2': -0.50},
    'DG': {'O1P': -0.50, 'OP1': -0.50, 'O2P': -0.50, 'OP2': -0.50},
    'DC': {'O1P': -0.50, 'OP1': -0.50, 'O2P': -0.50, 'OP2': -0.50},
    'A': {'O1P': -0.50, 'OP1': -0.50, 'O2P': -0.50, 'OP2': -0.50},
    'U': {'O1P': -0.50, 'OP1': -0.50, 'O2P': -0.50, 'OP2': -0.50},
    'G': {'O1P': -0.50, 'OP1': -0.50, 'O2P': -0.50, 'OP2': -0.50},
    'C': {'O1P': -0.50, 'OP1': -0.50, 'O2P': -0.50, 'OP2': -0.50},
    'T': {'O1P': -0.50, 'OP1': -0.50, 'O2P': -0.50, 'OP2': -0.50},
}

# Formal charges for monatomic inorganic ions / cofactors
FORMAL_CHARGES: dict[str, float] = {
    'MG': 2.0, 'MG2+': 2.0, 'MG+2': 2.0,
    'ZN': 2.0, 'ZN2+': 2.0, 'ZN+2': 2.0,
    'CA': 2.0, 'CA2+': 2.0, 'CA+2': 2.0,
    'FE': 2.0, 'FE2': 2.0, 'FE2+': 2.0, 'FE3+': 3.0, 'FE3': 3.0,
    'CU': 2.0, 'CU2+': 2.0, 'CU1+': 1.0,
    'MN': 2.0, 'MN2+': 2.0, 'MN+2': 2.0,
    'CO': 2.0, 'CO2+': 2.0,
    'NI': 2.0, 'NI2+': 2.0,
    'NA': 1.0, 'NA+': 1.0, 'SOD': 1.0,
    'K': 1.0, 'K+': 1.0, 'POT': 1.0,
    'LI': 1.0, 'LI+': 1.0,
    'CL': -1.0, 'CL-': -1.0, 'CLA': -1.0,
    'BR': -1.0, 'BR-': -1.0,
    'I': -1.0, 'I-': -1.0,
    'F': -1.0, 'F-': -1.0,
}

# Atom-level partial charges for common polyatomic inorganic ions
POLYATOMIC_ION_CHARGES: dict[str, dict[str, float]] = {
    'PO4': {'P': 1.00, 'O1': -1.00, 'O2': -1.00, 'O3': -1.00, 'O4': -1.00, 'O': -1.00},
    'SO4': {'S': 1.20, 'O1': -0.80, 'O2': -0.80, 'O3': -0.80, 'O4': -0.80, 'O': -0.80},
}


def get_partial_charge(
    res_name: str,
    atom_name: str,
    elem: str = '',
    is_het: bool = False,
    has_hydrogens: bool = True
) -> float:
    """Lookup partial or formal charge for an atom.

    Guaranteed not to raise an exception: returns 0.0 for unknown residues/atoms.
    """
    res = (res_name or '').strip().upper()
    atom = (atom_name or '').strip().upper()
    el = (elem or '').strip().upper()

    # 1. Standard amino acids and nucleic acids (polymer residues)
    if not is_het and res in AMBER_PARTIAL_CHARGES:
        # Check heavy-atom condensed charges if structure has no explicit hydrogens
        if not has_hydrogens:
            if res in AMBER_HEAVY_CHARGES:
                if atom in AMBER_HEAVY_CHARGES[res]:
                    return AMBER_HEAVY_CHARGES[res][atom]
                if atom in ('O1P', 'OP1') and 'O1P' in AMBER_HEAVY_CHARGES[res]:
                    return AMBER_HEAVY_CHARGES[res]['O1P']
                if atom in ('O2P', 'OP2') and 'O2P' in AMBER_HEAVY_CHARGES[res]:
                    return AMBER_HEAVY_CHARGES[res]['O2P']
            return 0.0

        # With explicit hydrogens: use standard AMBER all-atom table
        res_table = AMBER_PARTIAL_CHARGES[res]
        if atom in res_table:
            return res_table[atom]
        if atom in ('O1P', 'OP1'):
            return res_table.get('O1P', res_table.get('OP1', 0.0))
        if atom in ('O2P', 'OP2'):
            return res_table.get('O2P', res_table.get('OP2', 0.0))
        return 0.0

    # 2. Polyatomic inorganic ions (per-atom partial charges, not full formal charge per atom)
    if res in POLYATOMIC_ION_CHARGES:
        ion_table = POLYATOMIC_ION_CHARGES[res]
        if atom in ion_table:
            return ion_table[atom]
        if el in ion_table:
            return ion_table[el]
        return 0.0

    # 3. Monatomic inorganic ions and formal charge check (match by residue or element, never by atom name)
    if is_het or res in FORMAL_CHARGES or el in FORMAL_CHARGES:
        if res in FORMAL_CHARGES and (not el or el == res or el in FORMAL_CHARGES):
            return FORMAL_CHARGES[res]
        if el in FORMAL_CHARGES:
            return FORMAL_CHARGES[el]

    # 4. Fallback for unknown residue/atom
    return 0.0


def assign_charges(atoms: list[dict], united_atom_fallback: bool = True) -> np.ndarray:
    """Assign atomic partial charges to a list of atom dictionaries.

    If ``united_atom_fallback`` is True and a residue contains no explicit hydrogen atoms,
    condensed heavy-atom charges are used for charged sidechains (ASP/GLU -> -1.0, LYS/ARG -> +1.0).
    """
    n = len(atoms)
    charges = np.zeros(n, dtype=np.float32)
    if n == 0:
        return charges

    # Check which residues have explicit hydrogens
    res_has_h: dict[tuple, bool] = {}
    for a in atoms:
        key = (a.get('model', 1), a.get('chain', ''), a.get('resi', 0), a.get('icode', ''))
        el = (a.get('elem') or '').strip().upper()
        nm = (a.get('name') or '').strip().upper()
        if el == 'H' or (nm.startswith('H') and not nm.startswith('HG') and not nm.startswith('HE') and len(nm) > 1 and nm[1].isdigit()):
            res_has_h[key] = True
        else:
            res_has_h.setdefault(key, False)

    for i, a in enumerate(atoms):
        if 'partial_charge' in a and a['partial_charge'] is not None:
            charges[i] = float(a['partial_charge'])
            continue
        key = (a.get('model', 1), a.get('chain', ''), a.get('resi', 0), a.get('icode', ''))
        has_h = res_has_h.get(key, True) if united_atom_fallback else True
        is_het = (a.get('category') in ('inorganic', 'organic', 'solvent')) or a.get('het', False)
        charges[i] = get_partial_charge(
            res_name=a.get('res_name', ''),
            atom_name=a.get('name', ''),
            elem=a.get('elem', ''),
            is_het=is_het,
            has_hydrogens=has_h
        )

    return charges


def compute_coulomb_potential(
    surface_points: np.ndarray,
    atom_coords: np.ndarray,
    charges: np.ndarray,
    dielectric: float | str = DEFAULT_DIELECTRIC_SOLVENT,
    cutoff: float | None = DEFAULT_CUTOFF,
    clamp: tuple[float, float] = (ESP_CLAMP_MIN, ESP_CLAMP_MAX),
    chunk_size: int = 1000,
    ionic_strength: float = 0.0,
) -> np.ndarray:
    """Compute normalized Coulombic electrostatic potential at surface vertices.

    Formula (with optional Debye-Huckel ionic screening):
        phi(r_s) = sum_{i=1}^N (q_i * exp(-kappa * r) / (4 * pi * eps_0 * eps_r * r))
    where ``kappa = sqrt(I) / 3.04`` (A^-1) for aqueous ionic strength ``I`` in Molar
    at 298.15 K (``kappa = 0`` when ``ionic_strength == 0.0``).

    When ``cutoff`` is specified, uses ``scipy.spatial.cKDTree`` spatial queries
    in ``O(M * K_cutoff)`` time and memory. When ``cutoff is None``, falls back
    to chunked full-range evaluation.

    Parameters
    ----------
    surface_points : np.ndarray, shape (M, 3)
        3D coordinates of surface vertices.
    atom_coords : np.ndarray, shape (N, 3)
        3D coordinates of charged source atoms.
    charges : np.ndarray, shape (N,)
        Partial or formal charges in elementary charge units (e).
    dielectric : float or str
        Relative dielectric permittivity. Defaults to 78.5 (water solvent).
        Pass 4.0 for protein interior, or 'distance_dependent' / '4r' for eps(r) = 4r.
    cutoff : float or None
        Spherical cutoff radius in Angstroms (default 15.0 A). Atoms beyond this
        distance from a surface point are excluded. Pass None to disable cutoff.
    clamp : tuple of (float, float)
        Clamping bounds in thermal voltage units [k_B * T / e], default (-10.0, 10.0).
    chunk_size : int
        Number of surface vertices evaluated per vectorized block.
    ionic_strength : float
        Ionic strength in Molar (e.g. 0.15 for physiological saline). Defaults to
        0.0 (unscreened Coulomb potential).

    Returns
    -------
    np.ndarray, shape (M,)
        Clamped electrostatic potential values in units of k_B * T / e.
    """
    if ionic_strength < 0.0:
        raise ValueError(f"ionic_strength must be >= 0.0, got {ionic_strength}")

    pts = np.asarray(surface_points, dtype=np.float32)
    coords = np.asarray(atom_coords, dtype=np.float32)
    q = np.asarray(charges, dtype=np.float32)

    m = len(pts)
    n = len(coords)
    if m == 0:
        return np.zeros(0, dtype=np.float32)
    if n == 0 or np.all(q == 0):
        return np.zeros(m, dtype=np.float32)

    is_dist_dep = isinstance(dielectric, str) and dielectric.lower() in ('distance_dependent', '4r', 'dist_dep')
    eps_const = float(dielectric) if not is_dist_dep else 1.0
    if not is_dist_dep and eps_const <= 0.0:
        raise ValueError(f"dielectric must be positive, got {dielectric}")

    if cutoff is not None and cutoff <= 0.0:
        return np.zeros(m, dtype=np.float32)

    # Filter out zero-charge atoms to accelerate distance evaluation
    non_zero = np.abs(q) > 1e-6
    if not np.any(non_zero):
        return np.zeros(m, dtype=np.float32)
    coords = coords[non_zero]
    q = q[non_zero]

    kappa = float(np.sqrt(ionic_strength) / 3.04) if ionic_strength > 0.0 else 0.0
    min_dist_sq = float(MIN_DISTANCE * MIN_DISTANCE)
    pot = np.zeros(m, dtype=np.float32)

    if cutoff is not None:
        # Spatial cutoff path: O(M * K_cutoff) via cKDTree
        atom_tree = cKDTree(coords)
        cutoff_f = float(cutoff)
        for i in range(0, m, chunk_size):
            chunk = pts[i:i + chunk_size]
            k_len = len(chunk)
            neighbors = atom_tree.query_ball_point(chunk, r=cutoff_f)
            lengths = np.fromiter((len(nb) for nb in neighbors), dtype=np.intp, count=k_len)
            total_pairs = int(lengths.sum())
            if total_pairs == 0:
                continue
            pt_idx = np.repeat(np.arange(k_len, dtype=np.intp), lengths)
            atom_idx = np.fromiter(chain.from_iterable(neighbors), dtype=np.intp, count=total_pairs)
            diff = chunk[pt_idx] - coords[atom_idx]
            dist_sq = np.einsum('ij,ij->i', diff, diff)
            eff_dist_sq = np.maximum(dist_sq, min_dist_sq)
            if is_dist_dep:
                term = q[atom_idx] / (4.0 * eff_dist_sq)
                if kappa > 0.0:
                    term = term * np.exp(-kappa * np.sqrt(eff_dist_sq))
            else:
                dist = np.sqrt(eff_dist_sq)
                term = q[atom_idx] / (eps_const * dist)
                if kappa > 0.0:
                    term = term * np.exp(-kappa * dist)
            chunk_pot = np.bincount(pt_idx, weights=term, minlength=k_len)
            pot[i:i + chunk_size] = (C_THERMAL * chunk_pot).astype(np.float32)
    else:
        # Full-range fallback (cutoff=None): chunked vectorized evaluation (M_chunk x N)
        for i in range(0, m, chunk_size):
            chunk = pts[i:i + chunk_size]  # (K, 3)
            diff = chunk[:, None, :] - coords[None, :, :]
            dist_sq = np.sum(diff * diff, axis=-1)  # (K, N)
            eff_dist_sq = np.maximum(dist_sq, min_dist_sq)
            if is_dist_dep:
                inv_eff = 1.0 / (4.0 * eff_dist_sq)
                if kappa > 0.0:
                    inv_eff = inv_eff * np.exp(-kappa * np.sqrt(eff_dist_sq))
            else:
                dist = np.sqrt(eff_dist_sq)
                inv_eff = 1.0 / (eps_const * dist)
                if kappa > 0.0:
                    inv_eff = inv_eff * np.exp(-kappa * dist)
            chunk_pot = C_THERMAL * (inv_eff @ q)
            pot[i:i + chunk_size] = chunk_pot

    # Clamp output into thermal voltage window [-10.0, +10.0] k_B*T/e
    lo, hi = clamp
    return np.clip(pot, lo, hi)


def esp_to_rgb(esp_values: np.ndarray, clamp: tuple[float, float] = (ESP_CLAMP_MIN, ESP_CLAMP_MAX)) -> np.ndarray:
    """Map scalar ESP values to uint8 RGB (N, 3) using symmetric red-white-blue colormap.

    Negative (-10.0) -> Red (#ef4444)
    Neutral (0.0)    -> White (#ffffff)
    Positive (+10.0) -> Blue (#3b82f6)
    """
    v = np.clip(np.asarray(esp_values, dtype=np.float32), clamp[0], clamp[1])
    n = len(v)
    if n == 0:
        return np.zeros((0, 3), dtype=np.uint8)

    # Base colors (RGB in 0..255)
    c_red = np.array([239.0, 68.0, 68.0], dtype=np.float32)      # #ef4444 (acidic / negative)
    c_white = np.array([255.0, 255.0, 255.0], dtype=np.float32)  # #ffffff (neutral / hydrophobic)
    c_blue = np.array([59.0, 130.0, 246.0], dtype=np.float32)    # #3b82f6 (basic / positive)

    out = np.empty((n, 3), dtype=np.float32)
    neg_mask = v <= 0.0

    # For v in [clamp[0], 0]: t = (v - clamp[0]) / -clamp[0] in [0, 1]
    # t=0 -> red, t=1 -> white
    denom_neg = max(1e-6, abs(clamp[0]))
    t_neg = (v[neg_mask] - clamp[0]) / denom_neg
    t_neg = np.clip(t_neg[:, None], 0.0, 1.0)
    out[neg_mask] = (1.0 - t_neg) * c_red + t_neg * c_white

    # For v in (0, clamp[1]]: t = v / clamp[1] in [0, 1]
    # t=0 -> white, t=1 -> blue
    pos_mask = ~neg_mask
    denom_pos = max(1e-6, abs(clamp[1]))
    t_pos = v[pos_mask] / denom_pos
    t_pos = np.clip(t_pos[:, None], 0.0, 1.0)
    out[pos_mask] = (1.0 - t_pos) * c_white + t_pos * c_blue

    return np.clip(np.rint(out), 0, 255).astype(np.uint8)
