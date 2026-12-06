"""Site ranking: rotation invariance, continuity, numeric tie order, replay files."""
from pathlib import Path
import tempfile
import unittest

import numpy as np
from scipy.spatial.transform import Rotation

from cationize_protein.potential_solvers import screened_coulomb
from cationize_protein.site_selection import (
    SiteRank, order_sites, rank_sites, read_site_order, render_site_order, sample_sites)
from cationize_protein.topology import Candidate


def carboxyl(origin, direction):
    """Carbon at ``origin``, two oxygens 1.25 Å away (O-C-O 124°)."""
    direction = np.asarray(direction, float) / np.linalg.norm(direction)
    helper = np.array([0., 0., 1.]) if abs(direction[2]) < .9 else np.array([1., 0., 0.])
    side = np.cross(direction, helper)
    side /= np.linalg.norm(side)
    tilt = np.deg2rad(62)
    first = origin + 1.25 * (np.cos(tilt) * direction + np.sin(tilt) * side)
    second = origin + 1.25 * (np.cos(tilt) * direction - np.sin(tilt) * side)
    return np.array([origin, first, second])


def system():
    """Two carboxylates plus a lone positive charge and a neutral obstacle."""
    xyz = np.vstack([carboxyl(np.array([0., 0., 0.]), [1, 0, 0]),
                     carboxyl(np.array([9., 3., 1.]), [0, 1, .3]),
                     [[4., 4., 4.], [1.5, -2.5, 1.]]])
    radii = np.array([1.9, 1.66, 1.66] * 2 + [1.9, 2.0])
    charges = np.array([.7, -.8, -.8, .7, -.8, -.8, 1.0, 0.])
    groups = {'r1:side': (0, 1, 2), 'r2:side': (3, 4, 5)}
    return xyz, radii, charges, groups


def scores(xyz, radii, charges, groups, **options):
    samples = sample_sites(xyz, radii, groups, 1.369, **options)
    phi = screened_coulomb(xyz, charges, samples.points)
    rows, unavailable = rank_sites(phi, samples)
    return {row.candidate_id: row.score_kBT for row in rows}, unavailable


class SamplingTests(unittest.TestCase):
    def test_scores_do_not_depend_on_orientation_or_position(self):
        xyz, radii, charges, groups = system()
        reference, _ = scores(xyz, radii, charges, groups)
        for seed in range(4):
            rotation = Rotation.random(random_state=seed).as_matrix()
            moved = xyz @ rotation.T + np.array([13., -7., 2.])
            result, _ = scores(moved, radii, charges, groups)
            for name, value in reference.items():
                self.assertAlmostEqual(result[name], value, places=7)

    def test_oxygen_order_does_not_matter(self):
        xyz, radii, charges, groups = system()
        swapped = {name: (c, o2, o1) for name, (c, o1, o2) in groups.items()}
        first, _ = scores(xyz, radii, charges, groups)
        second, _ = scores(xyz, radii, charges, swapped)
        for name in first:
            self.assertAlmostEqual(first[name], second[name], places=7)

    def test_a_tiny_move_changes_a_score_by_a_tiny_amount(self):
        xyz, radii, charges, groups = system()
        largest, previous = 0., None
        for shift in np.linspace(-.4, .4, 161):
            moved = xyz.copy()
            moved[-1] = [1.5 + shift * .3, -2.5 + shift, 1.]
            value, _ = scores(moved, radii, charges, groups)
            if previous is not None:
                largest = max(largest, abs(value['r1:side'] - previous))
            previous = value['r1:side']
        # Steps of 0.005 Å move the score by about 2e-4 kBT; a hard sphere edge jumps by about 9e-3.
        self.assertLess(largest, 2e-3)

    def test_covered_group_is_unavailable_and_open_one_scores(self):
        xyz, radii, charges, groups = system()
        wall = np.array([[x, y, z] for x in np.arange(-6, 6.1, 1.) for y in np.arange(-6, 6.1, 1.)
                         for z in np.arange(-6, 6.1, 1.) if np.linalg.norm([x, y, z] - xyz[0]) < 6.5])
        crowded = np.vstack([xyz, wall])
        extended = np.r_[radii, np.full(len(wall), 2.5)]
        ids, unavailable = scores(crowded, extended, np.r_[charges, np.zeros(len(wall))],
                                  {'r1:side': groups['r1:side']})
        self.assertEqual((ids, unavailable), ({}, ['r1:side']))
        both, unavailable = scores(xyz, radii, charges, groups)
        self.assertEqual(sorted(both), ['r1:side', 'r2:side'])
        self.assertEqual(unavailable, [])


class OrderTests(unittest.TestCase):
    def candidates(self, *specs):
        return [Candidate(f'r{ordinal}:chain=A:pdb={ordinal}:group={group}', ordinal, group, (0, 1), {})
                for ordinal, group in specs]

    def test_equal_scores_are_ordered_by_number_not_identifier_text(self):
        candidates = self.candidates((10, 'side'), (9, 'side'), (252, 'side'), (6, 'side'))
        rows = [SiteRank(c.candidate_id, -3.0 + (1e-12 if c.residue_ordinal == 9 else 0.), 1., 1) for c in candidates]
        ordered, tied = order_sites(rows, candidates)
        self.assertEqual(ordered[0].candidate_id.split(':')[0], 'r6')
        self.assertEqual([t.split(':')[0] for t in tied], ['r6', 'r9', 'r10', 'r252'])
        reverse, _ = order_sites(rows[::-1], candidates[::-1])
        self.assertEqual([r.candidate_id for r in reverse], [r.candidate_id for r in ordered])

    def test_a_clearly_better_score_wins_over_a_smaller_residue_number(self):
        candidates = self.candidates((1, 'side'), (300, 'side'))
        rows = [SiteRank(candidates[0].candidate_id, -1., 1., 1), SiteRank(candidates[1].candidate_id, -2., 1., 1)]
        ordered, tied = order_sites(rows, candidates)
        self.assertEqual(ordered[0].candidate_id, candidates[1].candidate_id)
        self.assertEqual(tied, [candidates[1].candidate_id])


class SiteOrderFileTests(unittest.TestCase):
    def record(self, step, name):
        return dict(step=step, candidate_id=name, chain='A', residue=str(step), residue_name='ASP', group='side',
                    score_kBT=-1.5, gap_to_next_kBT=None, tied_sites=1, replayed=False)

    def test_written_order_can_be_read_back(self):
        text = render_site_order([self.record(1, 'r5:chain=A:pdb=5:group=side'),
                                  self.record(2, 'r3:chain=A:pdb=3:group=side')])
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'SITE_ORDER.csv'
            path.write_text(text)
            self.assertEqual(read_site_order(path), ['r5:chain=A:pdb=5:group=side', 'r3:chain=A:pdb=3:group=side'])

    def test_malformed_orders_are_rejected(self):
        bad = {'gap': 'step,candidate_id\n1,a\n3,b\n', 'repeat': 'step,candidate_id\n1,a\n2,a\n',
               'columns': 'step,site\n1,a\n', 'text': 'step,candidate_id\none,a\n'}
        with tempfile.TemporaryDirectory() as tmp:
            for name, text in bad.items():
                with self.subTest(name):
                    path = Path(tmp) / f'{name}.csv'
                    path.write_text(text)
                    with self.assertRaises(ValueError):
                        read_site_order(path)


if __name__ == '__main__':
    unittest.main()
