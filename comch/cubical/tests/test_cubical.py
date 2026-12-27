import unittest
from comch.cubical import Cube, CubicalElement, Cubical
from comch.simplicial import SimplicialElement
from comch.symmetric import SymmetricRing


class TestBarrattEcclesElement(unittest.TestCase):
    def setUp(self):
        self.x = CubicalElement({((0, 2, 1), (0, 1, 2)): 1,
                                 ((2, 1, 1), (1, 2, 0)): -1,
                                 ((0, 1, 0), (2, 2, 1)): 1})

    def test_arity(self):
        self.assertEqual(self.x.arity, 2)

    def test_degree(self):
        self.assertEqual(self.x.degree, 2)

    def test_boundary(self):
        self.assertEqual(self.x.boundary().boundary(), self.x.zero())

    def test_face(self):
        # the face 0 replaces the interval by 1, and the face 1 by 0
        x = Cube((1, 2, 0, 2))
        self.assertEqual(x.face(0, 0), (1, 1, 0, 2))
        self.assertEqual(x.face(0, 1), (1, 0, 0, 2))
        self.assertEqual(x.face(1, 0), (1, 2, 0, 1))
        self.assertEqual(x.face(1, 1), (1, 2, 0, 0))
        boundary = CubicalElement({
            (x.face(i, epsilon),): (-1) ** (i + epsilon)
            for i in range(2) for epsilon in (0, 1)})
        self.assertEqual(CubicalElement({(x,): 1}).boundary(), boundary)

    def test_rmul(self):
        rho = SymmetricRing.rotation_element(2)
        a, b = (rho * self.x).boundary(), rho * self.x.boundary()
        self.assertEqual(a, b)

    def test_iterated_diagonal(self):
        delta_d_x = self.x.boundary().iterated_diagonal(3, 2)
        d_delta_x = self.x.iterated_diagonal(3, 2).boundary()
        self.assertEqual(delta_d_x, d_delta_x)

    def test_iterated_diagonal_coord(self):
        # the tensor factors are counted from 1
        x = Cubical.standard_element(1, 2)
        for coord in (-1, 0, 3):
            with self.subTest(coord=coord):
                with self.assertRaisesRegex(TypeError, 'coord'):
                    x.iterated_diagonal(1, coord)

    def test_iterated_diagonal_zero(self):
        # the diagonal is linear, although zero has no degree
        for torsion in (0, 3):
            zero = CubicalElement(torsion=torsion)
            for times, coord in ((1, 1), (3, 2)):
                y = zero.iterated_diagonal(times, coord)
                self.assertEqual(y, zero)
                self.assertEqual(vars(y), vars(zero))
                self.assertIsNot(y, zero)

    def test_join(self):
        x, y = (2, 0), (0, 1)
        a = CubicalElement({(x,): 1})
        da = a.boundary()
        b = CubicalElement({(y,): 1})
        db = b.boundary()
        c = CubicalElement({(x, y): 1})
        da_b = CubicalElement({(p[0], y): r for p, r in da.items()})
        a_db = CubicalElement({(x, q[0]): r for q, r in db.items()})
        left = c.join().boundary() + da_b.join() + (-1) ** b.degree * a_db.join()
        self.assertEqual(left, - a)

    def test_negative_dimension(self):
        # there are no cubes of negative dimension
        for n in (-1, -2):
            for torsion in (0, 3):
                x = Cubical.standard_element(n, 2, torsion=torsion)
                self.assertEqual(x, CubicalElement(torsion=torsion))
                self.assertEqual(x.torsion, torsion)
            self.assertEqual(list(Cubical.basis(n)), [])

        # the 0-cube is not zero
        self.assertEqual(Cubical.standard_element(0),
                         CubicalElement({((),): 1}))
        self.assertEqual(list(Cubical.basis(0)),
                         [CubicalElement({((),): 1})])

    def test_latex(self):
        x = CubicalElement({((2, 0), (1, 2)): 10, ((0, 1), (2, 2)): -21,
                            ((1, 1), (0, 0)): 1})
        self.assertEqual(
            x._latex_(),
            r'10[01][0] \otimes [1][01] - 21[0][1] \otimes [01][01] '
            r'+ [1][1] \otimes [0][0]')
        self.assertEqual(CubicalElement({((2,),): -1})._latex_(), '- [01]')
        self.assertEqual(x.zero()._latex_(), '0')

    def test_cartan_serre_map(self):
        # the Cartan-Serre map is a chain map
        for n in range(7):
            for c in Cubical.basis(n):
                with self.subTest(c=c):
                    self.assertEqual(c.cartan_serre_map().boundary(),
                                     c.boundary().cartan_serre_map())

        # it sends the top cube to the top simplex
        self.assertEqual(Cubical.standard_element(3).cartan_serre_map(),
                         SimplicialElement({((0, 1, 2, 3),): 1}))


if __name__ == '__main__':
    unittest.main()
