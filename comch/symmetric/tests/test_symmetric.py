import unittest
from itertools import product

from comch.barratt_eccles import BarrattEcclesElement
from comch.cubical import CubicalElement
from comch.free_module import FreeModuleElement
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

    def test_mul_integer(self):
        # multiples are only defined in the group ring
        for c in (3, 0, -1, True, 1.5, (1, 2)):
            with self.subTest(c=c):
                with self.assertRaisesRegex(TypeError, 'not defined'):
                    c * self.x
                with self.assertRaisesRegex(TypeError, 'not defined'):
                    self.x * c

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

    def test_compose_position(self):
        x, y = SymmetricGroupElement((1, 3, 2)), SymmetricGroupElement((2, 1))
        for position in (-1, 0, 4, 1.5, '1', None):
            with self.subTest(position=position):
                message = (f'position = {position!r} must be an integer '
                           'between 1 and 3,')
                with self.assertRaisesRegex(TypeError, message):
                    x.compose(y, position)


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

    def test_compose_class(self):
        # defined only between elements of the same class, also for zero
        x = SymmetricRingElement({(2, 1): 1})
        for y in (SurjectionElement({(1, 2, 1): 1}), SurjectionElement(),
                  BarrattEcclesElement({((1, 2),): 1}),
                  FreeModuleElement({(1, 2): 1})):
            for z in (x, x.zero()):
                with self.subTest(x=z, y=y):
                    with self.assertRaisesRegex(TypeError, 'class'):
                        z.compose(y, 1)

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
                        with self.assertRaisesRegex(TypeError,
                                                    'Unequal arity'):
                            ring(*a) * element(*b)

    def test_action_zero(self):
        # the action is bilinear, although zero has no arity
        data = {
            BarrattEcclesElement: ((1, 2, 3), (2, 1, 3)),
            SurjectionElement: (1, 2, 3),
            SimplicialElement: ((0,), (0, 1), (1,)),
            CubicalElement: ((2,), (0,), (2,)),
        }
        for cls, key in data.items():
            for torsion in (0, 3):
                x = cls({key: 1}, torsion=torsion)
                mixed = x + cls({key[:2] if cls is not BarrattEcclesElement
                                 else ((1, 2),): 1}, torsion=torsion)
                rho = SymmetricRing.rotation_element(3, torsion=torsion)
                norm = SymmetricRing.norm_element(3, torsion=torsion)
                t = SymmetricRing.transposition_element(3, torsion=torsion)
                pairs = {
                    'r * 0': (rho, x.zero()),
                    'mixed * 0': (rho + rho.create({(2, 1): 1}), x.zero()),
                    '0 * x': (rho.zero(), x),
                    '0 * mixed': (rho.zero(), mixed),
                    '0 * 0': (rho.zero(), x.zero()),
                    'permutation * 0': (
                        SymmetricGroupElement((2, 3, 1)), x.zero()),
                }
                for name, (a, b) in pairs.items():
                    with self.subTest(cls=cls.__name__, torsion=torsion,
                                      pair=name):
                        y = a * b
                        self.assertIs(type(y), cls)
                        self.assertEqual(y, x.zero())
                        self.assertEqual(vars(y), vars(x.zero()))
                        self.assertIsNot(y, b)
                with self.subTest(cls=cls.__name__, torsion=torsion):
                    self.assertEqual((norm * t) * x, norm * (t * x))

                # the torsions must agree, also for zero
                with self.assertRaises(TypeError):
                    rho * cls(torsion=7)

    def test_mul_permutation(self):
        # permutations are identified with basis elements of the ring
        x = SymmetricRingElement({(2, 3, 1): 2, (2, 1, 3): -1}, torsion=5)
        pi = SymmetricGroupElement((1, 3, 2))
        as_ring = SymmetricRingElement({pi: 1}, torsion=5)
        self.assertEqual(x * pi, x * as_ring)
        self.assertEqual(pi * x, as_ring * x)
        self.assertEqual((x * pi).torsion, 5)
        for a, b in ((x, SymmetricGroupElement((2, 1))),
                     (SymmetricGroupElement((2, 1)), x)):
            with self.assertRaisesRegex(TypeError, 'Unequal arity'):
                a * b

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

        # the power 0 requires an arity
        for x in (self.x.zero(),
                  SymmetricRingElement({(1, 2): 1, (1, 2, 3): 1})):
            with self.assertRaisesRegex(TypeError, 'arity'):
                x ** 0

        # negative powers are not defined
        for times in (-1, -2):
            with self.subTest(times=times):
                with self.assertRaises(ValueError):
                    self.x ** times

    def test_compose(self):
        self.assertEqual(self.x.compose(SymmetricRingElement({(2, 1): 1}), 3),
                         SymmetricRingElement({(6, 2, 5, 4, 3, 1): 1}))

        # the torsions must agree, also for zero
        for x in (self.x, self.x.zero()):
            for y in (self.y, self.y.zero()):
                with self.assertRaisesRegex(TypeError, 'torsion'):
                    x.compose(y.create(y).set_torsion(5), 1)

    def test_compose_position(self):
        x = SymmetricRingElement({(1, 3, 2): 1, (1, 2, 3): 1})
        y = SymmetricRingElement({(2, 1): 1})
        for position in (-1, 0, 4, 1.5, '1', None):
            with self.subTest(position=position):
                message = (f'position = {position!r} must be an integer '
                           'between 1 and 3,')
                with self.assertRaisesRegex(TypeError, message):
                    x.compose(y, position)
                # no condition if one of the elements is zero
                self.assertEqual(x.compose(y.zero(), position), x.zero())
                self.assertEqual(x.zero().compose(y, position), x.zero())
        # each basis element is checked
        with self.assertRaisesRegex(TypeError, 'between 1 and 2'):
            (x + y).compose(y, 3)


if __name__ == '__main__':
    unittest.main()
