"""Mesh generation for the viewer (PyVista + trimesh, no Qt).

All geometry is produced with vectorised VTK filters (glyph / tube) instead of one
trimesh object per atom or bond, which keeps large structures tractable.
"""
from __future__ import annotations

import colorsys
from dataclasses import dataclass, field

import numpy as np
import pyvista as pv
import trimesh
from scipy.spatial import cKDTree

from .constants import CHAIN_COLORS, ELEMENTS, PLDDT_BINS
from .electrostatics import assign_charges, compute_coulomb_potential, esp_to_rgb
from .sasa import sasa_atom_colors

REP_CARTOON, REP_BALLSTICK, REP_SPACEFILL, REP_SURFACE, REP_WIRE = range(5)
COL_CPK, COL_RAINBOW, COL_CHAIN, COL_EMERALD, COL_BFACTOR, COL_PLDDT, COL_ESP, COL_SASA = range(8)

# Tube radii (Angstrom, before the thickness multiplier) per secondary structure
TUBE_RADIUS = {'C': 0.28, 'H': 0.62, 'E': 0.52, 'N': 0.45}


@dataclass
class MeshParams:
    rep: int = REP_CARTOON
    color_mode: int = COL_CPK
    thickness: float = 1.0
    saturation: float = 1.0
    smooth_iters: int = 6
    overrides: dict = field(default_factory=dict)     # atom index -> (r, g, b) 0..1


@dataclass
class MeshResult:
    poly: pv.PolyData            # for display; has uint8 point array 'RGB'
    centroid: np.ndarray         # model was translated by -centroid
    n_faces: int
    _tmesh: trimesh.Trimesh | None = field(default=None, repr=False)

    @property
    def tmesh(self) -> trimesh.Trimesh:
        """Lazily build and cache ``trimesh.Trimesh`` on first access (export/inspection)."""
        if self._tmesh is None:
            rgb = np.asarray(self.poly['RGB']) if 'RGB' in self.poly.point_data else None
            self._tmesh = polydata_to_trimesh(self.poly, rgb)
        return self._tmesh

    @tmesh.setter
    def tmesh(self, value: trimesh.Trimesh | None) -> None:
        self._tmesh = value


# ---------------------------------------------------------------------------
# Colours
# ---------------------------------------------------------------------------
def adjust_saturation_array(rgb, factor):
    """Vectorised version of the old ``adjust_saturation`` (unique-colour caching)."""
    rgb = np.asarray(rgb, float)
    if abs(factor - 1.0) < 1e-9 or len(rgb) == 0:
        return rgb
    uniq, inv = np.unique(np.round(rgb, 4), axis=0, return_inverse=True)
    out = np.empty_like(uniq)
    for k, c in enumerate(uniq):
        h, s, v = colorsys.rgb_to_hsv(*c)
        out[k] = colorsys.hsv_to_rgb(h, float(np.clip(s * factor, 0.0, 1.0)), v)
    return out[np.asarray(inv).reshape(-1)]


def residue_fraction(atoms):
    """Per atom position of its residue within its chain (0 = N-terminus, 1 = C-terminus),
    following file order."""
    order = {}
    for a in atoms:
        key = (a.get('model', 1), a['chain'])
        order.setdefault(key, {}).setdefault((a['resi'], a.get('icode', '')), len(order.get(key, {})))
    out = np.zeros(len(atoms))
    for k, a in enumerate(atoms):
        ranks = order[(a.get('model', 1), a['chain'])]
        n = len(ranks)
        out[k] = ranks[(a['resi'], a.get('icode', ''))] / max(1, n - 1)
    return out


def base_colors(all_atoms, mode):
    """Colour (N, 3) for *every* atom in ``all_atoms`` for the given scheme."""
    n = len(all_atoms)
    if mode == COL_CPK:
        return np.array([ELEMENTS.get(a['elem'], ELEMENTS['DEFAULT'])['color'] for a in all_atoms])
    if mode == COL_RAINBOW:
        t = residue_fraction(all_atoms)
        return np.array([colorsys.hsv_to_rgb((1.0 - v) * 0.666, 0.85, 0.95) for v in t])
    if mode == COL_CHAIN:
        chains = sorted({a['chain'] for a in all_atoms})
        idx = {c: i for i, c in enumerate(chains)}
        return np.array([CHAIN_COLORS[idx[a['chain']] % len(CHAIN_COLORS)] for a in all_atoms])
    if mode == COL_EMERALD:
        return np.tile((0.20, 0.72, 0.39), (n, 1))
    b = np.array([a.get('bfactor', 50.0) for a in all_atoms], float)
    if mode == COL_PLDDT:
        out = np.empty((n, 3))
        for k, v in enumerate(b):
            for thr, col in PLDDT_BINS:
                if v > thr:
                    out[k] = col
                    break
        return out
    if mode == COL_ESP:
        return np.tile((1.0, 1.0, 1.0), (n, 1))
    if mode == COL_SASA:
        return sasa_atom_colors(all_atoms)
    # B-factor: blue (rigid / low B) -> red (mobile / high B), robust 2..98 % range
    lo, hi = np.percentile(b, [2, 98]) if n else (0.0, 1.0)
    if hi - lo < 1e-6:
        t = np.zeros(n)
    else:
        t = np.clip((b - lo) / (hi - lo), 0.0, 1.0)
    return np.array([colorsys.hsv_to_rgb((1.0 - v) * 0.666, 0.85, 0.95) for v in t])


# ---------------------------------------------------------------------------
# Geometry helpers
# ---------------------------------------------------------------------------
def polydata_to_trimesh(poly, rgb=None):
    """Convert a PolyData to trimesh, optionally attaching uint8 vertex colours."""
    if poly is None or poly.n_points == 0 or poly.n_cells == 0:
        return trimesh.Trimesh()
    tri = poly.triangulate()
    try:
        faces = tri.regular_faces
    except Exception:
        faces = tri.faces.reshape(-1, 4)[:, 1:]
    m = trimesh.Trimesh(vertices=np.asarray(tri.points), faces=np.asarray(faces), process=False)
    if rgb is not None and len(rgb) == len(m.vertices):
        m.visual.vertex_colors = np.hstack([rgb, np.full((len(rgb), 1), 255, np.uint8)])
    if m.is_watertight and m.volume < 0:
        m.faces = np.fliplr(m.faces)
    return m


def _to_u8(rgb):
    return (np.clip(np.asarray(rgb), 0, 1) * 255).astype(np.uint8)


def sphere_glyphs(centers, radii, rgb01):
    """One merged PolyData of spheres (instanced via vtkGlyph3D)."""
    n = len(centers)
    if n == 0:
        return None
    res = 20 if n <= 3000 else 12 if n <= 15000 else 8 if n <= 60000 else 6
    geom = pv.Sphere(radius=1.0, theta_resolution=res, phi_resolution=res)
    pts = pv.PolyData(np.asarray(centers, float))
    pts['rad'] = np.asarray(radii, float)
    out = pts.glyph(scale='rad', factor=1.0, geom=geom, orient=False)
    per = geom.n_points
    colors = np.repeat(_to_u8(rgb01), per, axis=0)
    if out.n_points == per * n:
        out.point_data.clear()
        out['RGB'] = colors
        return out
    raise RuntimeError("Unexpected glyph output size")          # pragma: no cover


def bond_tubes(p1, p2, c1, c2, radius, n_sides=8):
    """Bonds as two half-tubes coloured by their end atoms (one vtkTubeFilter call)."""
    nb = len(p1)
    if nb == 0:
        return None
    pm = (p1 + p2) / 2.0
    pts = np.empty((nb * 4, 3))
    pts[0::4], pts[1::4], pts[2::4], pts[3::4] = p1, pm, pm, p2
    cols = np.empty((nb * 4, 3), np.uint8)
    u1, u2 = _to_u8(c1), _to_u8(c2)
    cols[0::4], cols[1::4], cols[2::4], cols[3::4] = u1, u1, u2, u2
    base = np.arange(nb) * 4
    cells = np.empty((nb * 2, 3), np.int64)
    cells[0::2] = np.c_[np.full(nb, 2), base, base + 1]
    cells[1::2] = np.c_[np.full(nb, 2), base + 2, base + 3]
    poly = pv.PolyData(pts)
    poly.lines = cells.ravel()
    poly['RGB'] = cols
    tube = poly.tube(radius=radius, n_sides=n_sides, capping=True)
    rgb = np.asarray(tube['RGB'])
    tube.point_data.clear()
    tube['RGB'] = np.clip(np.rint(rgb), 0, 255).astype(np.uint8)
    return tube


def _backbone_segments(atoms, active):
    """Yield (indices_into_atoms, kind) polylines for the cartoon representation.

    Proteins use C-alpha, nucleic acids C4'.  A new segment starts at chain / model
    boundaries and wherever consecutive backbone atoms are further apart than a
    peptide / nucleotide bond allows (missing residues), so no spurious tubes are
    drawn across gaps or between chains.
    """
    reps = {}
    seen = set()
    for i in active:
        a = atoms[i]
        if a['category'] != 'polymer':
            continue
        nuc = a.get('is_nucleic', False)
        if not ((a['name'] == "C4'") if nuc else a.get('is_ca', False)):
            continue
        key = (a.get('model', 1), a['chain'], a['resi'], a.get('icode', ''))
        if key in seen:
            continue
        seen.add(key)
        reps.setdefault((a.get('model', 1), a['chain'], nuc), []).append(i)
    for (_, _, nuc), idxs in reps.items():
        limit = 8.5 if nuc else 4.5
        xyz = np.array([[atoms[i]['x'], atoms[i]['y'], atoms[i]['z']] for i in idxs])
        brk = np.r_[False, np.linalg.norm(np.diff(xyz, axis=0), axis=1) > limit] if len(idxs) > 1 \
            else np.array([False])
        start = 0
        for k in range(1, len(idxs) + 1):
            if k == len(idxs) or brk[k]:
                seg = idxs[start:k]
                if len(seg) >= 2:
                    yield seg, 'nucleic' if nuc else 'protein'
                start = k


def _tube_for_points(pts, radius):
    if len(pts) == 2:
        line = pv.Line(pts[0], pts[1], resolution=4)
        return line.tube(radius=radius, n_sides=10, capping=True)
    spline = pv.Spline(pts, max(len(pts) * 6, 8))
    return spline.tube(radius=radius, n_sides=12, capping=True)


def cartoon_tubes(atoms, active, colors, centroid, thickness):
    tubes = []
    for seg, kind in _backbone_segments(atoms, active):
        if kind == 'nucleic':
            groups = [(list(range(len(seg))), 'N')]
        else:
            ss = [atoms[i].get('ss', 'C') for i in seg]
            groups, start = [], 0
            for k in range(1, len(seg) + 1):
                if k == len(seg) or ss[k] != ss[start]:
                    groups.append((list(range(start, k)), ss[start]))
                    start = k
        xyz = np.array([[atoms[i]['x'], atoms[i]['y'], atoms[i]['z']] for i in seg]) - centroid
        seg_cols = colors[np.array(seg)]
        tree = cKDTree(xyz)
        for g_idx, (members, ssk) in enumerate(groups):
            lo, hi = members[0], members[-1]
            sub = list(range(max(0, lo - 0), min(len(seg), hi + 2)))   # share a point with the next group
            if len(sub) < 2 and g_idx == 0:
                sub = list(range(max(0, lo - 1), hi + 1))
            if len(sub) < 2:
                continue
            tube = _tube_for_points(xyz[sub], TUBE_RADIUS.get(ssk, 0.28) * thickness)
            if tube.n_points == 0:
                continue
            _, nearest = tree.query(tube.points)
            tube.point_data.clear()
            tube['RGB'] = _to_u8(seg_cols[nearest])
            tubes.append(tube)
    return tubes


def surface_mesh(coords, radii, colors, thickness, probe=0.0):
    """VDW isosurface from the signed distance ``min_i(|x - c_i| - r_i)``.

    Uses narrow-band voxel splatting over each atom's local bounding box instead
    of a global KDTree query over all grid points, keeping peak RAM low while
    preserving at least 3 voxels of exterior padding for watertight Marching Cubes.
    """
    n = len(coords)
    if n == 0:
        return None
    coords_f = np.asarray(coords, dtype=np.float32)
    r = np.asarray(radii, dtype=np.float32) * np.float32(thickness) + np.float32(probe)
    max_r = float(r.max())
    c_min = coords_f.min(axis=0).astype(np.float64)
    c_max = coords_f.max(axis=0).astype(np.float64)

    raw_extent = (c_max - c_min) + 2.0 * (max_r + 2.5)
    spacing = float(np.clip(raw_extent.max() / 110.0, 0.5, 1.5))
    while True:
        # Keep >= 3 voxels of exterior padding outside max_r so boundary SDF > 0 (watertight)
        pad = max_r + max(2.5, 3.0 * spacing)
        mn = c_min - pad
        mx = c_max + pad
        extent = mx - mn
        dims = np.ceil(extent / spacing).astype(int) + 1
        if int(np.prod(dims)) <= 3_500_000:
            break
        spacing *= 1.15

    nx, ny, nz = int(dims[0]), int(dims[1]), int(dims[2])
    band = max(2.0 * spacing, 1.5)
    fill_val = np.float32(band + spacing)
    # C-order (nz, ny, nx) flattens with x fastest, matching VTK ImageData point ordering
    field = np.full((nz, ny, nx), fill_val, dtype=np.float32)

    inv_s = 1.0 / spacing
    ox, oy, oz = float(mn[0]), float(mn[1]), float(mn[2])
    xs_all = (ox + np.arange(nx, dtype=np.float64) * spacing).astype(np.float32)
    ys_all = (oy + np.arange(ny, dtype=np.float64) * spacing).astype(np.float32)
    zs_all = (oz + np.arange(nz, dtype=np.float64) * spacing).astype(np.float32)

    reach = r + np.float32(band)
    ix0 = np.maximum(0, np.floor((coords_f[:, 0] - reach - ox) * inv_s).astype(np.intp))
    ix1 = np.minimum(nx, np.ceil((coords_f[:, 0] + reach - ox) * inv_s).astype(np.intp) + 1)
    iy0 = np.maximum(0, np.floor((coords_f[:, 1] - reach - oy) * inv_s).astype(np.intp))
    iy1 = np.minimum(ny, np.ceil((coords_f[:, 1] + reach - oy) * inv_s).astype(np.intp) + 1)
    iz0 = np.maximum(0, np.floor((coords_f[:, 2] - reach - oz) * inv_s).astype(np.intp))
    iz1 = np.minimum(nz, np.ceil((coords_f[:, 2] + reach - oz) * inv_s).astype(np.intp) + 1)

    for i in range(n):
        x0, x1 = ix0[i], ix1[i]
        y0, y1 = iy0[i], iy1[i]
        z0, z1 = iz0[i], iz1[i]
        if x0 >= x1 or y0 >= y1 or z0 >= z1:
            continue
        dx = xs_all[x0:x1] - coords_f[i, 0]
        dy = ys_all[y0:y1] - coords_f[i, 1]
        dz = zs_all[z0:z1] - coords_f[i, 2]
        dist_sq = (dz * dz)[:, None, None] + (dy * dy)[None, :, None] + (dx * dx)[None, None, :]
        sdf = np.sqrt(dist_sq) - r[i]
        sub = field[z0:z1, y0:y1, x0:x1]
        np.minimum(sub, sdf, out=sub)

    grid = pv.ImageData(dimensions=(nx, ny, nz), spacing=(spacing,) * 3, origin=(ox, oy, oz))
    grid.point_data['values'] = field.ravel()
    surf = grid.contour(isosurfaces=[0.0], scalars='values')
    if surf.n_points == 0:
        return None
    tree = cKDTree(coords_f)
    _, near = tree.query(np.asarray(surf.points), k=1, workers=-1)
    surf.point_data.clear()
    surf['RGB'] = _to_u8(colors[near])
    return surf


# ---------------------------------------------------------------------------
# Main entry point
# ---------------------------------------------------------------------------
def build_mesh(atoms, bonds, active, params: MeshParams, centroid: np.ndarray | None = None) -> MeshResult | None:
    """Build the display / export mesh.

    ``atoms``  : full atom list, ``bonds``: list of (i, j) over ``atoms``,
    ``active`` : indices of atoms to draw (component filter / selection filter).
    The model is centred on the centroid of the active atoms (or fixed centroid).
    """
    active = list(active)
    if not active:
        return None
    thk, sat = params.thickness, params.saturation
    cols_all = base_colors(atoms, params.color_mode)
    cols_all = adjust_saturation_array(cols_all, sat)
    for i, c in params.overrides.items():
        if 0 <= i < len(cols_all):
            cols_all[i] = c

    coords_all = np.array([[a['x'], a['y'], a['z']] for a in atoms], float)
    if centroid is None:
        centroid = coords_all[active].mean(axis=0)
    else:
        centroid = np.asarray(centroid, float)
    xyz = coords_all - centroid
    act = np.array(active)
    active_set = set(active)
    elem = [ELEMENTS.get(atoms[i]['elem'], ELEMENTS['DEFAULT']) for i in range(len(atoms))]
    vdw = np.array([e['vdw'] for e in elem])
    stick = np.array([e['stick_r'] for e in elem])

    def bonds_for(subset_pred=None):
        b = [(i, j) for i, j in bonds if i in active_set and j in active_set]
        if subset_pred is not None:
            b = [(i, j) for i, j in b if subset_pred(i, j)]
        return np.array(b, dtype=int).reshape(-1, 2)

    parts = []
    if params.rep == REP_CARTOON:
        parts.extend(cartoon_tubes(atoms, active, cols_all, centroid, thk))
        lig = [i for i in active if atoms[i]['category'] == 'organic']
        ion = [i for i in active if atoms[i]['category'] == 'inorganic']
        lig_set = set(lig)
        if lig:
            la = np.array(lig)
            parts.append(sphere_glyphs(xyz[la], stick[la] * 1.25 * thk, cols_all[la]))
            b = bonds_for(lambda i, j: i in lig_set and j in lig_set)
            if len(b):
                parts.append(bond_tubes(xyz[b[:, 0]], xyz[b[:, 1]], cols_all[b[:, 0]],
                                        cols_all[b[:, 1]], 0.11 * thk))
        if ion:
            ia = np.array(ion)
            parts.append(sphere_glyphs(xyz[ia], vdw[ia] * 0.5 * thk, cols_all[ia]))
        sol = [i for i in active if atoms[i]['category'] == 'solvent']
        if sol:
            sa = np.array(sol)
            parts.append(sphere_glyphs(xyz[sa], np.full(len(sa), 0.35 * thk), cols_all[sa]))
    elif params.rep in (REP_BALLSTICK, REP_SPACEFILL):
        radii = vdw[act] * thk if params.rep == REP_SPACEFILL else stick[act] * 1.25 * thk
        parts.append(sphere_glyphs(xyz[act], radii, cols_all[act]))
        if params.rep == REP_BALLSTICK:
            b = bonds_for()
            if len(b):
                parts.append(bond_tubes(xyz[b[:, 0]], xyz[b[:, 1]], cols_all[b[:, 0]],
                                        cols_all[b[:, 1]], 0.11 * thk))
    elif params.rep == REP_SURFACE:
        parts.append(surface_mesh(xyz[act], vdw[act], cols_all[act], thk))
    else:                                                    # wireframe
        b = bonds_for()
        if len(b):
            parts.append(bond_tubes(xyz[b[:, 0]], xyz[b[:, 1]], cols_all[b[:, 0]],
                                    cols_all[b[:, 1]], 0.04 * thk, n_sides=6))

    parts = [p for p in parts if p is not None and p.n_points > 0]
    if not parts:
        return None
    for p in parts:
        p.cell_data.clear()
    merged = (
        parts[0]
        if len(parts) == 1
        else pv.merge(parts, merge_points=False).extract_surface(
            pass_pointid=False, pass_cellid=False, algorithm='dataset_surface'
        )
    )
    merged.cell_data.clear()
    if 'RGB' not in merged.point_data:                      # pragma: no cover - defensive
        merged['RGB'] = np.full((merged.n_points, 3), 200, np.uint8)
    rgb = np.asarray(merged['RGB'])

    tmesh: trimesh.Trimesh | None = None
    if params.rep == REP_SURFACE and params.smooth_iters > 0 and merged.n_points > 0:
        tmesh = polydata_to_trimesh(merged, rgb)
        if len(tmesh.vertices):
            try:
                trimesh.smoothing.filter_taubin(tmesh, iterations=params.smooth_iters)
                merged = merged.copy()
                merged.points = np.asarray(tmesh.vertices)
            except Exception:
                pass
    try:
        merged.compute_normals(cell_normals=False, point_normals=True, inplace=True, auto_orient_normals=True)
    except Exception:
        pass

    if params.color_mode == COL_ESP:
        charges = assign_charges(atoms)
        esp = compute_coulomb_potential(
            np.asarray(merged.points),
            xyz[act],
            charges[act],
            dielectric=78.5,
            cutoff=15.0,
            clamp=(-10.0, 10.0),
        )
        merged.point_data['ESP'] = esp
        rgb_esp = esp_to_rgb(esp)
        merged.point_data['RGB'] = rgb_esp
        if tmesh is not None and len(tmesh.vertices) == len(rgb_esp):
            tmesh.visual.vertex_colors = np.hstack([rgb_esp, np.full((len(rgb_esp), 1), 255, np.uint8)])

    n_faces = len(tmesh.faces) if tmesh is not None else int(merged.n_cells)
    return MeshResult(poly=merged, centroid=centroid, n_faces=n_faces, _tmesh=tmesh)
