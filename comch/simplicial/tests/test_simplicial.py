import unittest
from comch.simplicial import SimplicialElement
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

    def test_iterated_diagonal_zero(self):
        # the diagonal is linear, although zero has no degree
        for torsion in (0, 3):
            zero = SimplicialElement(torsion=torsion)
            for times, coord in ((1, 1), (3, 2)):
                y = zero.iterated_diagonal(times, coord)
                self.assertEqual(y, zero)
                self.assertEqual(vars(y), vars(zero))
                self.assertIsNot(y, zero)


if __name__ == '__main__':
    unittest.main()
