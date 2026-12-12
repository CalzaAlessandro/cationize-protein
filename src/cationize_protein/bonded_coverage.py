"""Check that every bond and angle of a topology has a force-field term."""


def check_bonded_coverage(system, topology):
    """Raise ValueError when a bond or angle has no term in the OpenMM system.

    OpenMM leaves a bond or angle without parameters unrestrained and silent, so a
    missing term otherwise shows up only as a structure that falls apart.
    """
    bonds = sum(f.getNumBonds() for f in system.getForces() if type(f).__name__ == 'HarmonicBondForce')
    angles = sum(f.getNumAngles() for f in system.getForces() if type(f).__name__ == 'HarmonicAngleForce')
    degree = {}
    edges = list(topology.bonds())
    for first, second in edges:
        degree[first.index] = degree.get(first.index, 0) + 1
        degree[second.index] = degree.get(second.index, 0) + 1
    expected_angles = sum(d * (d - 1) // 2 for d in degree.values())
    if bonds != len(edges) or angles != expected_angles:
        raise ValueError(f'Force field lacks parameters: {bonds}/{len(edges)} bond and '
                         f'{angles}/{expected_angles} angle terms; check the atom types of the residue templates')
