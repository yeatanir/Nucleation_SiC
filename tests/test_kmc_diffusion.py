from sic_pvt.kmc.lattice import SquareLattice


def test_periodic_square_lattice_neighbors():
    lattice = SquareLattice(4, 4)
    assert set(lattice.neighbors4(0, 0)) == {(1, 0), (3, 0), (0, 1), (0, 3)}
