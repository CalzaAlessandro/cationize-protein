"""Orientation-independent ranking of the remaining carboxyl groups.

Each group samples its own lattice, built in axes attached to the group (the
carboxyl carbon and its two oxygens). Rotating or translating the protein therefore
leaves every sample point, and the resulting order, unchanged. A point counts with a
weight between 0 and 1 that falls smoothly across the sphere edge and across each atom's
contact distance, so a small coordinate change moves a score a small amount.

The score of a group is minus the logarithm of the Boltzmann-weighted accessible
volume of a unit positive probe, in kBT. An open site with a favourable potential has
the lowest score; the single lowest sample point no longer decides. Sites whose scores
agree within a tolerance are ordered by residue ordinal and group name, never by the
text of an identifier.
"""
from __future__ import annotations

import csv
from dataclasses import dataclass
import io
import math
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from scipy.special import logsumexp

from .electrostatics import CandidateGrid

SITE_RULE = 'accessible-boltzmann-v1'
TOLERANCE_KBT = 1e-6   # Only exact symmetry copies fall inside; platform noise does not.
WINDOW_A = 0.25        # Half width of the smooth sphere edge and contact transition.


@dataclass(frozen=True)
class SiteSamples(CandidateGrid):
    """Sample points of all groups; ``weights`` are the accessibility of each point."""

    weights: np.ndarray


@dataclass(frozen=True)
class SiteRank:
    candidate_id: str
    score_kBT: float
    accessible_volume_A3: float
    accessible_points: int


def _smooth(x, half):
    """0 for x <= -half, 1 for x >= half, cubic in between."""
    t = np.clip((np.asarray(x) + half) / (2 * half), 0.0, 1.0)
    return t * t * (3 - 2 * t)


def _positive(value, name):
    if not math.isfinite(value) or value <= 0:
        raise ValueError(f'{name} must be finite and positive')


def sample_sites(coordinates, lj_radii_A, groups, probe_radius_A, *, spacing_A=1.0,
                 sphere_radius_A=5.0, window_A=WINDOW_A, tree=None):
    """Sample every group on a lattice fixed to its own frame.

    ``groups`` maps an identifier to ``(carbon, oxygen1, oxygen2)`` atom indices. The
    lattice is symmetric about the oxygen midpoint, so swapping the oxygens changes nothing.
    """
    xyz = np.asarray(coordinates, float)
    radii = np.asarray(lj_radii_A, float)
    if xyz.ndim != 2 or xyz.shape[1] != 3 or not np.isfinite(xyz).all() or radii.shape != (len(xyz),):
        raise ValueError('coordinates must be a finite N by 3 array with one radius per atom')
    if np.any(radii < 0) or not np.isfinite(radii).all() or not math.isfinite(probe_radius_A) or probe_radius_A < 0:
        raise ValueError('radii and probe radius must be finite and nonnegative')
    for value, name in ((spacing_A, 'spacing'), (sphere_radius_A, 'sphere radius'), (window_A, 'window')):
        _positive(value, name)
    contact = radii + probe_radius_A
    tree = cKDTree(xyz) if tree is None else tree
    reach = float(contact.max()) + window_A if len(contact) else window_A
    pieces, weights, indices, offset = [], [], {}, 0
    base_cache = {}
    for candidate_id, (carbon, first, second) in groups.items():
        mid = (xyz[first] + xyz[second]) / 2
        axis = mid - xyz[carbon]
        axis_norm = float(np.linalg.norm(axis))
        if not math.isfinite(axis_norm) or axis_norm <= 1e-12:
            raise ValueError(f'Degenerate carboxyl geometry for {candidate_id}')
        axis = axis / axis_norm
        side = xyz[first] - xyz[second]
        side = side - axis * (side @ axis)
        side_norm = float(np.linalg.norm(side))
        if not math.isfinite(side_norm) or side_norm <= 1e-12:
            raise ValueError(f'Degenerate carboxyl geometry for {candidate_id}')
        side = side / side_norm
        frame = np.array([axis, side, np.cross(axis, side)])
        extent = sphere_radius_A + window_A + max(np.linalg.norm(xyz[first] - mid), np.linalg.norm(xyz[second] - mid))
        n = int(math.ceil(extent / spacing_A))
        if (2 * n + 1) ** 3 > 50_000_000:
            raise ValueError('Candidate sphere exceeds the sample limit')
        base = base_cache.get(n)
        if base is None:
            axes = np.arange(-n, n + 1) * spacing_A
            base = np.stack(np.meshgrid(axes, axes, axes, indexing='ij'), axis=-1).reshape(-1, 3)
            base_cache[n] = base
        points = mid + base @ frame
        edge = np.minimum(np.linalg.norm(points - xyz[first], axis=1), np.linalg.norm(points - xyz[second], axis=1))
        weight = _smooth(sphere_radius_A - edge, window_A)
        keep = weight > 0
        points, weight = points[keep], weight[keep]
        pairs = cKDTree(points).sparse_distance_matrix(tree, reach, output_type='ndarray')
        factor = _smooth(pairs['v'] - contact[pairs['j']], window_A)
        blocked = np.bincount(pairs['i'][factor == 0], minlength=len(points)) > 0
        live = factor > 0
        log_factor = np.bincount(pairs['i'][live], weights=np.log(factor[live]), minlength=len(points))
        weight = np.where(blocked, 0.0, weight * np.exp(log_factor))
        keep = weight > 0
        pieces.append(points[keep])
        weights.append(weight[keep])
        indices[candidate_id] = np.arange(offset, offset + int(keep.sum()))
        offset += int(keep.sum())
    points = np.concatenate(pieces) if pieces else np.empty((0, 3))
    weight = np.concatenate(weights) if weights else np.empty(0)
    return SiteSamples(points, indices, np.zeros(len(points), dtype=bool), weight)


def rank_sites(potentials, samples, *, spacing_A=1.0):
    """Return ``(rows, unavailable)``; rows are not yet ordered."""
    phi = np.asarray(potentials, float)
    if phi.shape != (len(samples.points),) or not np.isfinite(phi).all():
        raise ValueError('potentials must be a finite vector with one value per sample point')
    rows, unavailable = [], []
    for candidate_id, index in samples.indices.items():
        if not len(index):
            unavailable.append(candidate_id)
            continue
        weight = samples.weights[index]
        volume = float(weight.sum()) * spacing_A ** 3
        score = -(logsumexp(-phi[index], b=weight) + 3 * math.log(spacing_A))
        rows.append(SiteRank(candidate_id, float(score), volume, int(len(index))))
    return rows, sorted(unavailable)


def site_key(candidate):
    return candidate.residue_ordinal, candidate.group


def order_sites(rows, candidates, tolerance=TOLERANCE_KBT):
    """Order by score; sites within ``tolerance`` of the best go by residue ordinal and group.

    Returns ``(ordered rows, ids of the tied sites in key order)``.
    """
    if not rows:
        return [], []
    keys = {candidate.candidate_id: site_key(candidate) for candidate in candidates}
    ordered = sorted(rows, key=lambda row: (row.score_kBT, keys[row.candidate_id]))
    tied = sorted((row for row in ordered if row.score_kBT <= ordered[0].score_kBT + tolerance),
                  key=lambda row: keys[row.candidate_id])
    winner = tied[0]
    ordered = [winner] + [row for row in ordered if row is not winner]
    return ordered, [row.candidate_id for row in tied]


SITE_ORDER_COLUMNS = ('step', 'candidate_id', 'chain', 'residue', 'residue_name', 'group',
                      'score_kBT', 'gap_to_next_kBT', 'tied_sites', 'replayed')


def render_site_order(records):
    """CSV text for committed steps; ``records`` are the per-step ``selection`` dictionaries."""
    buffer = io.StringIO()
    writer = csv.writer(buffer, lineterminator='\n')
    writer.writerow(SITE_ORDER_COLUMNS)
    for record in records:
        writer.writerow([record['step'], record['candidate_id'], record['chain'], record['residue'],
                         record['residue_name'], record['group'],
                         '' if record['score_kBT'] is None else f"{record['score_kBT']:.6f}",
                         '' if record['gap_to_next_kBT'] is None else f"{record['gap_to_next_kBT']:.6f}",
                         '' if record['tied_sites'] is None else record['tied_sites'],
                         'yes' if record['replayed'] else 'no'])
    return buffer.getvalue()


def read_site_order(path):
    """Identifiers of a saved order, one per consecutive step starting at 1."""
    with Path(path).open(newline='', encoding='utf-8') as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames or not {'step', 'candidate_id'} <= set(reader.fieldnames):
            raise ValueError('A site order file needs the columns step and candidate_id')
        rows = list(reader)
    try:
        steps = [int(row['step']) for row in rows]
    except ValueError as exc:
        raise ValueError('Site order steps must be integers') from exc
    if steps != list(range(1, len(rows) + 1)):
        raise ValueError('Site order steps must be consecutive from 1')
    ids = [row['candidate_id'] for row in rows]
    if len(set(ids)) != len(ids) or not all(ids):
        raise ValueError('Site order identifiers must be nonempty and unique')
    return ids
