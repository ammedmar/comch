import unittest
from comch.simplicial import Simplex, Simplicial, SimplicialElement
from comch.symmetric import SymmetricRing


class TestBarrattEcclesElement(unittest.TestCase):
    def setUp(self):
        self.x = SimplicialElement({((0,), (0, 1, 2)): 1,
                                    ((0, 1), (1, 2)): -1,
                                    ((0, 1, 2), (2,)): 1})

    def test_arity(self):
        self.assertEqual(self.x.arity, 2)

    def test_degree(self):
        self.assertEqual(self.x.degree, 2)

    def test_boundary(self):
        self.assertEqual(self.x.boundary().boundary(), self.x.zero())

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
        x = Simplicial.standard_element(1, 2)
        for coord in (-1, 0, 3):
            with self.subTest(coord=coord):
                with self.assertRaisesRegex(TypeError, 'coord'):
                    x.iterated_diagonal(1, coord)

    def test_iterated_diagonal_zero(self):
        # the diagonal is linear, although zero has no degree
        for torsion in (0, 3):
            zero = SimplicialElement(torsion=torsion)
            for times, coord in ((1, 1), (3, 2)):
                y = zero.iterated_diagonal(times, coord)
                self.assertEqual(y, zero)
                self.assertEqual(vars(y), vars(zero))
                self.assertIsNot(y, zero)

    def test_latex(self):
        x = SimplicialElement({((0,),): 1, ((1,), (0, 12)): -10,
                               ((0, 1), (2,)): 2})
        self.assertEqual(
            x._latex_(),
            r'[0] - 10[1] \otimes [0,12] + 2[0,1] \otimes [2]')
        self.assertEqual(x.zero()._latex_(), '0')


class TestSimplex(unittest.TestCase):
    def test_simplicial_operators(self):
        # the four operators return simplices, so they can be iterated
        x = Simplex((1, 3, 4, 5))
        for y, expected in ((x.face(2), (1, 3, 5)),
                            (x.degeneracy(2), (1, 3, 4, 4, 5)),
                            (x.coface(2), (1, 4, 5, 6)),
                            (x.codegeneracy(2), (1, 2, 3, 4))):
            self.assertIsInstance(y, Simplex)
            self.assertEqual(y, expected)
        for i in range(6):
            self.assertEqual(x.coface(i).codegeneracy(i), x)


if __name__ == '__main__':
    unittest.main()
