"""Selection language (PyMOL-like subset) -- Qt-free.

Grammar::

    expr      := term ('or' term)*
    term      := factor ('and' factor)*
    factor    := 'not' factor | '(' expr ')' | criterion
    criterion := KEYWORD value-list | FLAG | 'within' NUMBER 'of' factor

Keywords with values: ``chain``, ``resi``, ``resn``, ``name``, ``elem``.
Value lists are comma separated and may contain spaces after the comma
(``resi 10-50, 60``).  Residue ranges accept negative numbers (``resi -5--1``)
and a single residue may carry an insertion code (``resi 52A``).
Flags: ``all``, ``hetatm``, ``polymer``, ``protein``, ``nucleic``, ``organic``,
``inorganic``, ``solvent``, ``backbone``, ``sidechain``.

Errors raise :class:`SelectionError` carrying a machine readable ``code`` so the UI
can translate the message.
"""
from __future__ import annotations

import re

import numpy as np
from scipy.spatial import cKDTree

from .constants import AA3TO1


class SelectionError(Exception):
    """Raised for syntax / value errors. ``code`` is a stable identifier."""

    def __init__(self, code, detail=""):
        self.code = code
        self.detail = detail
        super().__init__(f"{code}: {detail}" if detail else code)


import fnmatch

KEYWORDS_WITH_VALUE = {'CHAIN', 'RESI', 'RESN', 'NAME', 'ELEM'}
FLAG_KEYWORDS = {'ALL', 'HETATM', 'POLYMER', 'PROTEIN', 'NUCLEIC', 'ORGANIC',
                 'INORGANIC', 'SOLVENT', 'BACKBONE', 'SIDECHAIN',
                 'WATER', 'WATERS', 'LIGAND', 'LIGANDS', 'ION', 'IONS'}
BACKBONE_NAMES = {'N', 'CA', 'C', 'O', 'OXT', 'P', "O5'", "C5'", "C4'", "C3'", "O3'", "C2'", "C1'",
                  "O4'", "OP1", "OP2"}


class ASTNode:
    def evaluate(self, atoms):
        raise NotImplementedError()


def _strip_outer_quotes(s: str) -> str:
    s = s.strip()
    if len(s) >= 2 and s[0] == s[-1] and s[0] in ("'", '"'):
        return s[1:-1]
    return s


class _Matcher(ASTNode):
    """Matches atoms by comparing one dict key against a list of values."""
    key = ''
    case_insensitive = False

    def __init__(self, value):
        parts = [_strip_outer_quotes(p) for p in str(value).split(',')]
        parts = [p for p in parts if p]
        if not parts:
            raise SelectionError('empty_value', self.key)
        self.values = {p.upper() if self.case_insensitive else p for p in parts}

    def evaluate(self, atoms):
        has_wildcard = any('*' in v or '?' in v for v in self.values)
        if has_wildcard:
            out = set()
            for i, a in enumerate(atoms):
                target = str(a.get(self.key, ''))
                target_cmp = target.upper() if self.case_insensitive else target
                for v in self.values:
                    if ('*' in v or '?' in v) and fnmatch.fnmatch(target_cmp, v):
                        out.add(i)
                        break
                    elif target_cmp == v:
                        out.add(i)
                        break
            return out
        if self.case_insensitive:
            return {i for i, a in enumerate(atoms) if str(a.get(self.key, '')).upper() in self.values}
        return {i for i, a in enumerate(atoms) if str(a.get(self.key, '')) in self.values}


class ChainNode(_Matcher):
    key = 'chain'            # PDB chain identifiers are case sensitive


class NameNode(_Matcher):
    key = 'name'
    case_insensitive = True


class ElemNode(_Matcher):
    key = 'elem'
    case_insensitive = True


class ResnNode(_Matcher):
    key = 'res_name'
    case_insensitive = True


_RESI_RE = re.compile(r'^(-?\d+)([A-Za-z]?)(?:(?:-|:|\.\.)(-?\d+)([A-Za-z]?))?$')


class ResiNode(ASTNode):
    def __init__(self, value):
        self.ranges = []      # (start, end, icode_or_None)
        parts = [p.strip() for p in str(value).split(',') if p.strip()]
        if not parts:
            raise SelectionError('empty_value', 'resi')
        for part in parts:
            m = _RESI_RE.match(part)
            if not m:
                raise SelectionError('invalid_resi', part)
            start = int(m.group(1))
            if m.group(3) is None:
                self.ranges.append((start, start, m.group(2).upper() or None))
            else:
                end = int(m.group(3))
                if end < start:
                    start, end = end, start
                self.ranges.append((start, end, None))

    def evaluate(self, atoms):
        result = set()
        for i, a in enumerate(atoms):
            resi = a.get('resi', None)
            if resi is None:
                continue
            ic = (a.get('icode', '') or '').upper()
            for start, end, icode in self.ranges:
                if start <= resi <= end and (icode is None or icode == ic):
                    result.add(i)
                    break
        return result


class FlagNode(ASTNode):
    def __init__(self, flag):
        self.flag = flag

    def evaluate(self, atoms):
        f = self.flag
        out = set()
        for i, a in enumerate(atoms):
            cat = a.get('category')
            if f == 'ALL':
                ok = True
            elif f == 'HETATM':
                ok = bool(a.get('is_het'))
            elif f == 'POLYMER':
                ok = cat == 'polymer'
            elif f == 'PROTEIN':
                ok = cat == 'polymer' and not a.get('is_nucleic')
            elif f == 'NUCLEIC':
                ok = bool(a.get('is_nucleic'))
            elif f in ('ORGANIC', 'LIGAND', 'LIGANDS'):
                ok = cat == 'organic'
            elif f in ('INORGANIC', 'ION', 'IONS'):
                ok = cat == 'inorganic'
            elif f in ('SOLVENT', 'WATER', 'WATERS'):
                ok = cat == 'solvent'
            elif f == 'BACKBONE':
                ok = cat == 'polymer' and a.get('name') in BACKBONE_NAMES
            elif f == 'SIDECHAIN':
                ok = (cat == 'polymer' and not a.get('is_nucleic')
                      and a.get('name') not in BACKBONE_NAMES and a.get('elem') != 'H')
            else:                                       # pragma: no cover
                ok = False
            if ok:
                out.add(i)
        return out


class WithinNode(ASTNode):
    """``within <distance> of <expr>`` -- atoms within distance of the inner selection
    (the inner atoms themselves are included, as in PyMOL)."""

    def __init__(self, distance, child):
        self.distance = float(distance)
        self.child = child

    def evaluate(self, atoms):
        inner = self.child.evaluate(atoms)
        if not inner or not atoms:
            return set()
        coords = np.array([[a['x'], a['y'], a['z']] for a in atoms], dtype=float)
        models = np.array([a.get('model', 1) for a in atoms])
        inner_idx = np.fromiter(inner, dtype=int)
        out = set()
        for m in np.unique(models[inner_idx]):
            m_inner = inner_idx[models[inner_idx] == m]
            m_all = np.nonzero(models == m)[0]
            tree = cKDTree(coords[m_inner])
            d, _ = tree.query(coords[m_all], k=1)
            for idx in m_all[d <= self.distance]:
                out.add(int(idx))
        return out


class AndNode(ASTNode):
    def __init__(self, left, right):
        self.left, self.right = left, right

    def evaluate(self, atoms):
        return self.left.evaluate(atoms) & self.right.evaluate(atoms)


class OrNode(ASTNode):
    def __init__(self, left, right):
        self.left, self.right = left, right

    def evaluate(self, atoms):
        return self.left.evaluate(atoms) | self.right.evaluate(atoms)


class NotNode(ASTNode):
    def __init__(self, child):
        self.child = child

    def evaluate(self, atoms):
        return set(range(len(atoms))) - self.child.evaluate(atoms)


# ---------------------------------------------------------------------------
# Lexer / parser
# ---------------------------------------------------------------------------
_VALUE_CHAR = re.compile(r"[A-Za-z0-9_\-,'\"*.+:?]")


class Lexer:
    def __init__(self, text):
        self.text = text
        self.pos = 0
        self.current_char = self.text[0] if self.text else None

    def advance(self):
        self.pos += 1
        self.current_char = self.text[self.pos] if self.pos < len(self.text) else None

    def skip_whitespace(self):
        while self.current_char is not None and self.current_char.isspace():
            self.advance()

    def get_next_token(self):
        while self.current_char is not None:
            if self.current_char.isspace():
                self.skip_whitespace()
                continue
            if self.current_char == '(':
                self.advance()
                return ('LPAREN', '(')
            if self.current_char == ')':
                self.advance()
                return ('RPAREN', ')')
            if self.current_char == '&':
                self.advance()
                if self.current_char == '&':
                    self.advance()
                return ('AND', 'AND')
            if self.current_char == '|':
                self.advance()
                if self.current_char == '|':
                    self.advance()
                return ('OR', 'OR')
            if _VALUE_CHAR.match(self.current_char):
                value = ''
                while self.current_char is not None and _VALUE_CHAR.match(self.current_char):
                    value += self.current_char
                    self.advance()
                up = value.upper()
                if up in ('AND', '&'):
                    return ('AND', 'AND')
                if up in ('OR', '|'):
                    return ('OR', 'OR')
                if up == 'NOT':
                    return ('NOT', 'NOT')
                if up == 'WITHIN':
                    return ('WITHIN', 'WITHIN')
                if up == 'OF':
                    return ('OF', 'OF')
                if up in KEYWORDS_WITH_VALUE:
                    return ('KEYWORD', up)
                if up in FLAG_KEYWORDS:
                    return ('FLAG', up)
                return ('VALUE', value)
            raise SelectionError('bad_char', self.current_char)
        return ('EOF', None)


class Parser:
    def __init__(self, lexer):
        self.lexer = lexer
        self.current_token = self.lexer.get_next_token()

    def eat(self, token_type):
        if self.current_token[0] == token_type:
            self.current_token = self.lexer.get_next_token()
        else:
            raise SelectionError('syntax', f"{token_type} expected, found {self.current_token[0]}")

    def _collect_values(self, keyword):
        """Consume one or more VALUE tokens (``10-50,`` ``60`` -> ``10-50,60``)."""
        if self.current_token[0] != 'VALUE':
            raise SelectionError('missing_value', keyword)
        parts = []
        while self.current_token[0] == 'VALUE':
            parts.append(self.current_token[1])
            self.eat('VALUE')
            if keyword == 'RESI':
                # Allow continuing across hyphen in range e.g. "10 - 50" or "10- 50"
                if (parts[-1] == '-' or parts[-1].endswith('-') or
                    (self.current_token[0] == 'VALUE' and (self.current_token[1] == '-' or self.current_token[1].startswith('-')))):
                    continue
            # A VALUE sequence continues only across an explicit comma
            if not parts[-1].endswith(',') and not (self.current_token[0] == 'VALUE'
                                                     and self.current_token[1].startswith(',')):
                break
        return ''.join(parts)

    def parse_criterion(self):
        token = self.current_token
        if token[0] == 'KEYWORD':
            keyword = token[1]
            self.eat('KEYWORD')
            value = self._collect_values(keyword)
            return {'CHAIN': ChainNode, 'RESI': ResiNode, 'RESN': ResnNode,
                    'NAME': NameNode, 'ELEM': ElemNode}[keyword](value)
        if token[0] == 'FLAG':
            self.eat('FLAG')
            return FlagNode(token[1])
        if token[0] == 'WITHIN':
            self.eat('WITHIN')
            dist_tok = self.current_token
            if dist_tok[0] != 'VALUE':
                raise SelectionError('missing_value', 'within')
            try:
                dist = float(dist_tok[1])
            except ValueError:
                raise SelectionError('invalid_number', dist_tok[1])
            self.eat('VALUE')
            self.eat('OF')
            return WithinNode(dist, self.parse_factor())
        if token[0] == 'VALUE':
            raise SelectionError('missing_keyword', token[1])
        raise SelectionError('syntax', f"unexpected {token[0]}")

    def parse_factor(self):
        token = self.current_token
        if token[0] == 'NOT':
            self.eat('NOT')
            return NotNode(self.parse_factor())
        if token[0] == 'LPAREN':
            self.eat('LPAREN')
            node = self.parse_expression()
            self.eat('RPAREN')
            return node
        return self.parse_criterion()

    def parse_term(self):
        node = self.parse_factor()
        while self.current_token[0] == 'AND':
            self.eat('AND')
            node = AndNode(node, self.parse_factor())
        return node

    def parse_expression(self):
        node = self.parse_term()
        while self.current_token[0] == 'OR':
            self.eat('OR')
            node = OrNode(node, self.parse_term())
        return node

    def parse(self):
        if self.current_token[0] == 'EOF':
            return None
        node = self.parse_expression()
        if self.current_token[0] != 'EOF':
            raise SelectionError('syntax', f"unexpected {self.current_token[1] or self.current_token[0]}")
        return node


class SelectionEngine:
    @staticmethod
    def parse(selection_string):
        """Return the AST (or ``None`` for an empty string). Raises SelectionError."""
        if not selection_string or not str(selection_string).strip():
            return None
        return Parser(Lexer(str(selection_string))).parse()

    @staticmethod
    def select(selection_string, atoms):
        """Evaluate and return the set of selected atom indices.

        An empty / blank string selects *all* atoms.  Raises :class:`SelectionError`.
        """
        ast = SelectionEngine.parse(selection_string)
        if ast is None:
            return set(range(len(atoms)))
        return ast.evaluate(atoms)

    @staticmethod
    def execute(selection_string, atoms):
        """Backwards compatible API: returns a set, or an error *string*."""
        try:
            return SelectionEngine.select(selection_string, atoms)
        except SelectionError as e:
            return str(e)


def residue_one_letter(res_name):
    return AA3TO1.get(res_name, 'X')
