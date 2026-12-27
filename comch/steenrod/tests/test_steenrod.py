import unittest
from functools import partial
from itertools import combinations, product

from comch.barratt_eccles import BarrattEccles
from comch.cubical import CubicalElement
from comch.simplicial import SimplicialElement
from comch.steenrod import Steenrod
from comch.surjection import Surjection, SurjectionElement
from comch.symmetric import SymmetricRingElement


class TestSteenrod(unittest.TestCase):
    def test_chain_operations(self):
        x = Steenrod.chain_operations(2, -1, -2)
        y = SimplicialElement({
            ((0, 2, 3), (0, 1, 2)): 1,
            ((0, 1, 3), (1, 2, 3)): 1,
        }, torsion=2)
        self.assertEqual(x, y)

    def test_chain_operations_identity(self):
        # P_0 is the identity on the fundamental classes of the quotients of
        # the standard simplex and of the standard cube by their boundaries.
        # The coefficient is the Koszul sign (-1)^{n p(p-1)/2} of evaluating
        # the p-th tensor power of a cochain of degree n on that of a chain
        for shape in ('simplex', 'cube'):
            for convention in ('Berger-Fresse', 'McClure-Smith'):
                for p, n in ((2, 1), (2, 2), (3, 1), (3, 2), (3, 3)):
                    x = Steenrod.chain_operations(
                        p, 0, -n, shape=shape, convention=convention)
                    top = tuple(range(n + 1)) if shape == 'simplex' \
                        else (2,) * n
                    sign = (-1) ** (n * p * (p - 1) // 2)
                    with self.subTest(shape=shape, convention=convention,
                                      p=p, n=n):
                        self.assertEqual(x[(top,) * p], sign % p)

    def test_convention(self):
        # the values do not depend on the convention of the surjections, also
        # where the coefficients of the surjections do
        cases = [
            (Steenrod.chain_operations, (3, 0, -2, False, 'simplex')),
            (Steenrod.chain_operations, (3, 0, -2, True, 'simplex')),
            (Steenrod.chain_operations, (3, 0, -2, True, 'cube')),
            (partial(Steenrod.cartan_coboundaries, arity=3),
             (2, 3, 'simplex')),
            (Steenrod.adem_coboundaries, (1, 0, 2, 'simplex')),
        ]
        for method, args in cases:
            with self.subTest(method=method, args=args):
                x = method(*args)
                self.assertTrue(x)
                for convention in SurjectionElement.conventions:
                    self.assertEqual(method(*args, convention=convention), x)

    def test_chain_operations_negative_dimension(self):
        # the operation lands in the cochains of negative degree
        for shape in ('simplex', 'cube'):
            for p, s, q in ((2, 1, 1), (2, 1, 0), (3, 1, 0), (3, 1, 2)):
                with self.subTest(shape=shape, p=p, s=s, q=q):
                    x = Steenrod.chain_operations(p, s, q, shape=shape)
                    self.assertFalse(x)
                    self.assertEqual(x.torsion, p)

    def test_chain_operations_cubical_bockstein(self):
        # Example 31 of [KMM]: beta P_0 on classes of degree 1 for p = 3
        x = Steenrod.chain_operations(3, 0, -1, bockstein=True, shape='cube')
        y = CubicalElement({
            ((2, 1), (2, 0), (1, 2)): -1,
            ((0, 2), (2, 0), (1, 2)): -1,
            ((2, 1), (0, 2), (2, 1)): 1,
            ((0, 2), (0, 2), (2, 1)): 1,
        }, torsion=3)
        self.assertEqual(x, y)

    def test_cartan_coboundaries(self):
        x = Steenrod.cartan_coboundaries(0, 3)
        y = SimplicialElement({
            ((0, 1), (1, 2), (1, 2), (2, 3)): 1,
        }, torsion=2)
        self.assertEqual(x, y)

        odd = Steenrod.cartan_coboundaries(0, 5, arity=3)
        expected_odd = SimplicialElement({
            ((0, 1), (1, 2), (2, 3), (1, 3), (3, 4), (4, 5)): 2,
            ((0, 1), (2, 3), (3, 4), (1, 2), (3, 4), (4, 5)): 1,
        }, torsion=3)
        self.assertEqual(odd, expected_odd)

    def test_cartan_coboundaries_cubical(self):
        # the Cartan-Serre map preserves the Barratt-Eccles action
        for i, n, arity in ((0, 3, 2), (1, 4, 2), (0, 5, 3)):
            x = Steenrod.cartan_coboundaries(i, n, shape='cube', arity=arity)
            y = Steenrod.cartan_coboundaries(i, n, arity=arity)
            self.assertTrue(y)
            self.assertEqual(x.cartan_serre_map(), y)

    def test_cartan_relation_on_cubical_cochains(self):
        r"""End-to-end check of the Cartan relation on the 3-cube.

        For mod-2 cocycles a and b of degree 1, the coboundaries of two
        functions on the vertices, checks on the top cell that

            (delta zeta_1)(a, b) = (a cup_0 b) cup_1 (a cup_0 b)
            + (a cup_0 a) cup_0 (b cup_1 b) + (a cup_1 a) cup_0 (b cup_0 b).

        Both sides equal 1, so the check is not vacuous.

        """
        n = 3
        cells = list(product((0, 1, 2), repeat=n))

        def coboundary(vertices):
            return {c for c in cells if c.count(2) == 1
                    and sum(tuple(e if x == 2 else x for x in c) in vertices
                            for e in (0, 1)) % 2}

        def value(element, cochains, chain):
            return sum(v for k, v in element(chain).items()
                       if all(f in a for f, a in zip(k, cochains))) % 2

        def cup(i, a, b):
            element = BarrattEccles.may_steenrod_map(2, i, torsion=2)
            return {c for c in cells if value(
                element, (a, b), CubicalElement({(c,): 1}, torsion=2))}

        top = (2,) * n
        a = coboundary({(1, 0, 0)})
        b = coboundary({(1, 0, 1)})
        a_b = cup(0, a, b)
        rhs = [top in cup(1, a_b, a_b),
               top in cup(0, cup(0, a, a), cup(1, b, b)),
               top in cup(0, cup(1, a, a), cup(0, b, b))]
        zeta = BarrattEccles.cartan_homotopy(1)
        boundary = CubicalElement({(top,): 1}, torsion=2).boundary()
        self.assertEqual(rhs, [True, True, True])
        self.assertEqual(value(zeta, (a, a, b, b), boundary), 1)

    def test_cartan_relation_on_cochains(self):
        r"""End-to-end check of the Cartan relation on the 4-simplex.

        For the mod-2 cocycles a = delta(dual of vertex 1) and
        b = delta(dual of vertex 3), checks on the top cell that

            (delta zeta_0)(a, b) =
            (a cup_0 b) cup_0 (a cup_0 b) + (a cup_0 a) cup_0 (b cup_0 b),

        where the cup products on the right are computed pointwise as
        cochain operations. Both sides equal 1, so the check is not vacuous.

        """
        n = 4
        cells = {d: list(combinations(range(n + 1), d + 1))
                 for d in range(n + 1)}

        def faces(cell):
            return [cell[:t] + cell[t + 1:] for t in range(len(cell))]

        def value(surjection, cochains, cell):
            chain = surjection(SimplicialElement({(cell,): 1}, torsion=2))
            return sum(v for k, v in chain.items()
                       if all(f in a for f, a in zip(k, cochains))) % 2

        cup_0 = SurjectionElement({(1, 2): 1}, torsion=2,
                                  convention='Berger-Fresse')
        zeta_0 = Surjection.cartan_homotopy(0)

        a = {(0, 1), (1, 2), (1, 3), (1, 4)}  # coboundary of dual of (1,)
        b = {(0, 3), (1, 3), (2, 3), (3, 4)}  # coboundary of dual of (3,)
        a_b = {c for c in cells[2] if value(cup_0, (a, b), c)}
        a_a = {c for c in cells[2] if value(cup_0, (a, a), c)}
        b_b = {c for c in cells[2] if value(cup_0, (b, b), c)}

        top = tuple(range(n + 1))
        rhs = (value(cup_0, (a_b, a_b), top)
               + value(cup_0, (a_a, b_b), top)) % 2
        lhs = sum(value(zeta_0, (a, a, b, b), face)
                  for face in faces(top)) % 2
        self.assertEqual(rhs, 1)
        self.assertEqual(lhs, rhs)

    def test_odd_cartan_relation_on_cochains(self):
        r"""End-to-end check of the Cartan relation for p = 3 and i = 1.

        For explicit mod-3 cocycles a and b of degree 1 on the standard
        5-simplex, checks that the coboundary of the Cartan 1-coboundary is
        the difference between the cup-(3,1) product of three copies of ab
        and the corresponding sum of products of those of a and b.

        """
        n, p = 5, 3
        top = tuple(range(n + 1))

        def element(data):
            return SurjectionElement(data, torsion=p,
                                     convention='Berger-Fresse')

        def value(surjection, cochains, cell):
            chain = surjection(SimplicialElement({(cell,): 1}, torsion=p))
            answer = 0
            for simplices, coefficient in chain.items():
                for simplex, cochain in zip(simplices, cochains):
                    coefficient *= cochain.get(tuple(simplex), 0)
                answer += coefficient
            return answer % p

        def coboundary(vertices):
            return {(i, j): vertices[j] - vertices[i]
                    for i, j in combinations(range(n + 1), 2)}

        a = coboundary((2, 1, 2, 0, 1, 1))
        b = coboundary((0, 2, 1, 2, 1, 0))
        cup = element({(1, 2): 1})
        a_b = {cell: value(cup, (a, b), cell)
               for cell in combinations(range(n + 1), 3)}

        def cup_3(i):
            return Surjection.may_steenrod_map(
                3, i, torsion=p, convention='Berger-Fresse')

        # the diagonal of e_1 is e_0 x e_1 + e_1 x rho e_0
        rho = SymmetricRingElement({(2, 3, 1): 1}, torsion=p)
        products = (cup.compose(cup_3(0), 1).compose(cup_3(1), 4)
                    + cup.compose(cup_3(1), 1).compose(rho * cup_3(0), 4))
        # exchanging three pairs of cochains of degree 1 gives a sign
        split = value(products, (a, a, a, b, b, b), top)
        interleaved = value(cup_3(1), (a_b, a_b, a_b), top)
        self.assertEqual((split, interleaved), (1, 1))
        zeta = Surjection.cartan_homotopy(
            1, convention='Berger-Fresse', arity=p)
        lhs = sum((-1) ** t * value(zeta, (a, a, a, b, b, b),
                                    top[:t] + top[t + 1:])
                  for t in range(n + 1)) % p
        self.assertEqual(lhs, -(split + interleaved) % p)

    def test_adem_coboundaries(self):
        x = Steenrod.adem_coboundaries(2, 1, 4)
        y = SimplicialElement({
            ((0, 1, 3), (1, 2, 3), (0, 3, 4), (0, 1, 3)): 1,
            ((0, 1, 3), (1, 2, 3), (0, 1, 4), (1, 3, 4)): 1,
            ((0, 2, 4), (2, 3, 4), (0, 1, 4), (1, 2, 4)): 1,
            ((0, 2, 4), (2, 3, 4), (0, 2, 4), (0, 1, 2)): 1,
            ((0, 1, 4), (0, 1, 4), (1, 2, 3), (1, 3, 4)): 1,
            ((0, 1, 4), (0, 1, 4), (2, 3, 4), (1, 2, 4)): 1,
            ((0, 1, 4), (0, 1, 4), (1, 3, 4), (1, 2, 3)): 1,
            ((0, 1, 4), (0, 1, 4), (1, 2, 4), (2, 3, 4)): 1,
            ((0, 3, 4), (0, 3, 4), (0, 2, 3), (0, 1, 2)): 1,
            ((0, 3, 4), (0, 3, 4), (0, 1, 3), (1, 2, 3)): 1,
            ((0, 3, 4), (0, 2, 3), (2, 3, 4), (0, 1, 2)): 1,
            ((0, 2, 3), (0, 1, 2), (0, 3, 4), (0, 2, 3)): 1,
            ((0, 3, 4), (1, 2, 3), (0, 1, 4), (1, 3, 4)): 1,
            ((0, 1, 2), (2, 3, 4), (0, 2, 3), (0, 1, 2)): 1,
            ((0, 1, 2), (2, 3, 4), (0, 3, 4), (0, 1, 3)): 1,
            ((0, 1, 2), (2, 3, 4), (0, 1, 3), (1, 2, 3)): 1,
            ((0, 1, 2), (2, 3, 4), (0, 1, 4), (1, 3, 4)): 1,
            ((0, 1, 2), (2, 3, 4), (1, 3, 4), (1, 2, 3)): 1,
            ((0, 1, 2), (2, 3, 4), (1, 2, 4), (2, 3, 4)): 1,
            ((0, 1, 2), (2, 3, 4), (0, 1, 4), (0, 1, 4)): 1,
            ((0, 1, 2), (2, 3, 4), (1, 2, 4), (1, 2, 4)): 1,
            ((0, 1, 2), (2, 3, 4), (2, 3, 4), (2, 3, 4)): 1,
        }, torsion=2)
        self.assertEqual(x, y)

        self.assertEqual(Steenrod.adem_coboundaries(1, 0, 3),
                         SimplicialElement(torsion=2))

    def test_adem_coboundaries_cubical(self):
        # the Cartan-Serre map preserves the Barratt-Eccles action
        for q, p, n in ((3, 1, 3), (3, 0, 4), (2, 1, 4)):
            x = Steenrod.adem_coboundaries(q, p, n, shape='cube')
            y = Steenrod.adem_coboundaries(q, p, n)
            self.assertTrue(y)
            self.assertEqual(x.cartan_serre_map(), y)

    def test_adem_relation_on_cochains(self):
        r"""End-to-end check of the Adem relation for (q, p) = (3, 1).

        For an explicit mod-2 cocycle alpha of degree 2 on the standard
        5-simplex, checks on a 4-cell where the left-hand side is nonzero
        that

            Sq^1 Sq^1 (alpha) = delta(A_{3,1}(alpha)),

        the (q, p) = (3, 1) instance of the cochain-level Adem relation of
        [BMM]. Here A_{3,1} is the action on alpha^{otimes 4} of the
        complete element returned by Surjection.adem_coboundary, including
        the homotopy component and both non-symmetric corrections.

        """

        def theta(i):
            key = tuple(1 if j % 2 == 0 else 2 for j in range(i + 2))
            return SurjectionElement({key: 1}, torsion=2,
                                     convention='Berger-Fresse')

        def value(surjection, cochains, cell):
            chain = surjection(SimplicialElement({(cell,): 1}, torsion=2))
            return sum(v for k, v in chain.items()
                       if all(f in a for f, a in zip(k, cochains))) % 2

        q, p = 3, 1
        cells = {d: list(combinations(range(6), d + 1)) for d in range(6)}
        # coboundary of the dual of {03, 04, 12, 14, 15, 34}
        alpha = {(0, 1, 2), (0, 1, 3), (0, 1, 5), (0, 2, 3), (0, 2, 4),
                 (0, 3, 4), (0, 3, 5), (0, 4, 5), (1, 2, 3), (1, 3, 5),
                 (2, 3, 4), (3, 4, 5)}
        top = (0, 1, 3, 4, 5)

        # left-hand side: Sq^1 Sq^1 at cochain level
        sq1 = {c for c in cells[3] if value(theta(1), (alpha, alpha), c)}
        sq1sq1 = {c for c in cells[4] if value(theta(2), (sq1, sq1), c)}
        lhs = int(top in sq1sq1)
        self.assertEqual(lhs, 1)

        coboundary = Surjection.adem_coboundary(q, p)
        rhs = 0
        for t in range(len(top)):
            face = top[:t] + top[t + 1:]
            rhs += value(coboundary, (alpha,) * 4, face)
        self.assertEqual(lhs, rhs % 2)

    def test_inputs(self):
        with self.assertRaises(ValueError):
            Steenrod.chain_operations(2, -1, -2, shape='not-a-shape')

        with self.assertRaises(ValueError):
            Steenrod.cartan_coboundaries(0, 3, shape='not-a-shape')

        with self.assertRaises(ValueError):
            Steenrod.adem_coboundaries(1, 0, 3, shape='not-a-shape')


if __name__ == '__main__':
    unittest.main()
