import unittest
from itertools import product

from comch.barratt_eccles import BarrattEcclesElement
from comch.cubical import CubicalElement
from comch.simplicial import SimplicialElement
from comch.surjection import SurjectionElement
from comch.symmetric import (
    SymmetricGroup, SymmetricGroupElement, SymmetricRing,
    SymmetricRingElement)


class TestSymmetricGroup(unittest.TestCase):

    def setUp(self):
        self.x = SymmetricGroupElement((5, 2, 4, 3, 1))
        self.y = SymmetricGroupElement((1, 2, 3, 4, 5))

    def test_sign(self):
        self.assertEqual(self.x.sign, 1)

    def test_arity(self):
        self.assertEqual(self.x.arity, 5)

    def test_inverse(self):
        self.assertEqual(self.x.inverse(), self.x)

    def test_mul(self):
        self.assertEqual(self.x * self.y, self.x)

    def test_pow(self):
        self.assertEqual(self.x ** 2, self.y)

        # negative powers are powers of the inverse
        x = SymmetricGroupElement((2, 3, 1))
        self.assertEqual(x ** -1, SymmetricGroupElement((3, 1, 2)))
        for x in SymmetricGroup.all(4):
            identity = x ** 0
            for m, n in product(range(-4, 5), repeat=2):
                with self.subTest(x=x, m=m, n=n):
                    self.assertIsInstance(x ** n, SymmetricGroupElement)
                    self.assertEqual((x ** m) * (x ** n), x ** (m + n))
            self.assertEqual(x * x ** -1, identity)
            self.assertEqual(x ** -1, x.inverse())

    def test_compose(self):
        self.assertEqual(self.x.compose(SymmetricGroupElement((2, 1)), 3),
                         SymmetricGroupElement((6, 2, 5, 4, 3, 1)))


class TestSymmetricRing(unittest.TestCase):

    def setUp(self):
        self.x = SymmetricRingElement({(5, 2, 4, 3, 1): 1})
        self.y = SymmetricRingElement({(1, 2, 3, 4, 5): 1})

    def test_arity(self):
        self.assertEqual(self.x.arity, 5)

    def test_mul(self):
        self.assertEqual(3 * self.x,
                         SymmetricRingElement({(5, 2, 4, 3, 1): 3}))

        self.assertEqual(self.x * self.y, self.x)

        # the basis elements of a product are symmetric group elements, so
        # that it can act on elements of other classes
        for k in self.x * self.y:
            self.assertIsInstance(k, SymmetricGroupElement)
        rho = SymmetricRing.rotation_element(3)
        b = BarrattEcclesElement({((1, 2, 3), (2, 1, 3)): 1})
        self.assertEqual((rho * rho) * b, rho * (rho * b))
        self.assertEqual((rho ** 2) * b, rho * (rho * b))

    def test_mul_arity(self):
        # defined only if all basis elements have the same arity
        x = SymmetricRingElement({(2, 3, 1): 1})
        y = SymmetricRingElement({(2, 1): 1})
        mixed = SymmetricRingElement({(2, 3, 1): 1, (2, 1): 1})
        for a, b in ((x, y), (y, x), (x, mixed), (mixed, x), (y, mixed),
                     (mixed, y), (mixed, mixed)):
            with self.subTest(a=a, b=b):
                with self.assertRaises(TypeError):
                    a * b
        with self.assertRaises(TypeError):
            mixed ** 2

        # products with zero are zero, although zero has no arity
        zero = x.zero()
        for a in (x, y, mixed, zero):
            with self.subTest(a=a):
                self.assertEqual(a * zero, zero)
                self.assertEqual(zero * a, zero)

    def test_action_arity(self):
        # the action is only defined between elements of the same arity
        data = {
            BarrattEcclesElement: lambda r: (tuple(range(1, r + 1)),),
            SurjectionElement: lambda r: tuple(range(1, r + 1)),
            SimplicialElement: lambda r: ((0, 1),) * r,
            CubicalElement: lambda r: ((2, 0),) * r,
        }

        def ring(*arities):
            return SymmetricRingElement(
                {tuple(range(r, 0, -1)): 1 for r in arities})

        for cls, key in data.items():
            def element(*arities):
                return cls({key(r): 1 for r in arities})

            for a, b in product(((2,), (3,), (2, 3), (3, 4), (4, 5), (1, 2)),
                                repeat=2):
                with self.subTest(cls=cls.__name__, ring=a, element=b):
                    if a == b and len(a) == 1:
                        self.assertEqual((ring(*a) * element(*b)).arity, a[0])
                    else:
                        with self.assertRaises(TypeError):
                            ring(*a) * element(*b)

    def test_pow(self):
        self.assertEqual(self.x ** 2, self.y)

        # coefficients and cross terms
        self.assertEqual((2 * self.x) ** 2, 4 * self.y)
        p = SymmetricRingElement({(4, 3, 2, 1): 1, (1, 2, 3, 4): 2})
        self.assertEqual(p ** 2, SymmetricRingElement(
            {(4, 3, 2, 1): 4, (1, 2, 3, 4): 5}))

        # agrees with the iterated product, also for non-commuting summands
        data = {(2, 1, 3): 1, (2, 3, 1): 2, (1, 2, 3): -1}
        for torsion in (0, 2, 3):
            x = SymmetricRingElement(data, torsion=torsion)
            expected = SymmetricRing.identity_element(3, torsion=torsion)
            for times in range(5):
                with self.subTest(torsion=torsion, times=times):
                    self.assertEqual(x ** times, expected)
                    self.assertEqual((x ** times).torsion, torsion)
                expected = expected * x

        # in characteristic p, (rho - 1)^p = rho^p - 1 = 0 and
        # (rho - 1)^(p-1) is the norm element
        for prime in (2, 3, 5):
            t = SymmetricRing.transposition_element(prime, torsion=prime)
            with self.subTest(prime=prime):
                self.assertEqual(t ** (prime - 1),
                                 SymmetricRing.norm_element(
                                     prime, torsion=prime))
                self.assertFalse(t ** prime)

        # zero, and independence of the result from the original
        self.assertFalse(self.x.zero() ** 2)
        self.assertIsNot(self.x ** 1, self.x)

        # negative powers are not defined
        for times in (-1, -2):
            with self.subTest(times=times):
                with self.assertRaises(ValueError):
                    self.x ** times

    def test_compose(self):
        self.assertEqual(self.x.compose(SymmetricRingElement({(2, 1): 1}), 3),
                         SymmetricRingElement({(6, 2, 5, 4, 3, 1): 1}))


if __name__ == '__main__':
    unittest.main()
