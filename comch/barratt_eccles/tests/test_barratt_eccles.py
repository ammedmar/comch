import unittest
from itertools import permutations, product
from math import comb

from comch.barratt_eccles import BarrattEccles, BarrattEcclesElement
from comch.cubical import Cubical, CubicalElement
from comch.free_module import FreeModuleElement
from comch.simplicial import Simplicial, SimplicialElement
from comch.symmetric import (
    SymmetricGroupElement, SymmetricRing, SymmetricRingElement)


def basis(arity, degree):
    """Nondegenerate basis elements of the given arity and degree."""
    group = list(permutations(range(1, arity + 1)))
    return [k for k in product(group, repeat=degree + 1)
            if all(a != b for a, b in zip(k, k[1:]))]


class TestBarrattEcclesElement(unittest.TestCase):
    def setUp(self):
        self.x = BarrattEcclesElement({((1, 3, 2), (2, 3, 1)): 1})

    def test_arity(self):
        self.assertEqual(self.x.arity, 3)

    def test_complexity(self):
        self.assertEqual(self.x.complexity, 1)

        # the maximum over i < j of the number of variations in the order in
        # which i and j occur ([BF] Section 1.6), here computed by hand
        values = {
            ((1, 2, 3),): 0,
            ((1, 2), (2, 1), (1, 2)): 2,
            ((1, 2, 3), (2, 1, 3), (2, 3, 1)): 1,
            ((1, 2, 3), (2, 1, 3), (1, 2, 3)): 2,
            ((1, 2, 3), (2, 1, 3), (2, 3, 1), (2, 1, 3)): 2,
            ((1, 2, 3, 4), (2, 1, 3, 4), (2, 1, 4, 3), (4, 2, 1, 3)): 1,
        }
        for key, value in values.items():
            with self.subTest(key=key):
                self.assertEqual(BarrattEcclesElement({key: 1}).complexity,
                                 value)

        # the maximum over basis elements, also if not homogeneous
        mixed = BarrattEcclesElement({((1, 2, 3),): 1, ((1, 2), (2, 1)): 1,
                                      ((1, 2), (2, 1), (1, 2)): 1})
        self.assertIsNone(mixed.arity)
        self.assertIsNone(mixed.degree)
        self.assertEqual(mixed.complexity, 2)
        self.assertEqual(BarrattEcclesElement().complexity, 0)

    def test_complexity_filtration(self):
        # the filtration is preserved by the boundary, by the symmetric
        # action, and by composition ([BF] Section 1.6)
        elements = [BarrattEcclesElement({k: 1}) for arity, degree in
                    ((2, 1), (2, 2), (3, 1), (3, 2))
                    for k in basis(arity, degree)]
        for x in elements:
            self.assertLessEqual(x.boundary().complexity, x.complexity)
            for p in permutations(range(1, x.arity + 1)):
                rho = SymmetricRingElement({p: 1})
                self.assertEqual((rho * x).complexity, x.complexity)

        # up to the actions, the initial permutations are the identity
        elements = [x for x in elements
                    if all(k[0] == tuple(sorted(k[0])) for k in x)]
        for x, y in product(elements, repeat=2):
            for i in range(1, x.arity + 1):
                self.assertLessEqual(x.compose(y, i).complexity,
                                     max(x.complexity, y.complexity))

    def test_degree(self):
        self.assertEqual(self.x.degree, 1)

    def test_boundary(self):
        self.assertEqual(self.x.boundary().boundary(), self.x.zero())

    def test_rmul(self):
        rho = SymmetricRing.rotation_element(3)
        a, b = (rho * self.x).boundary(), rho * self.x.boundary()
        self.assertEqual(a, b)

    def test_orbit(self):
        y = self.x.boundary().orbit(representation='trivial')
        z = self.x.orbit(representation='trivial').boundary()
        self.assertEqual(y, z.orbit('trivial'))

        y = self.x.boundary().orbit(representation='sign')
        z = self.x.orbit(representation='sign').boundary()
        self.assertEqual(y, z.orbit('sign'))

    def test_compose(self):
        i = 2
        x = BarrattEcclesElement({((1, 2, 3), (3, 2, 1), (1, 3, 2)): 1})
        y = BarrattEcclesElement({((1, 2, 3, 4), (4, 3, 2, 1), (4, 1, 3, 2)): 1})
        d_xy = x.compose(y, i).boundary()
        dx_y = x.boundary().compose(y, i)
        x_dy = x.compose(y.boundary(), i)
        self.assertEqual(d_xy, dx_y + (-1)**(x.degree) * x_dy)

    def test_compose_zero(self):
        # the composition is bilinear, although zero has no arity
        mixed = {((1, 2),): 1, ((1, 2, 3), (2, 1, 3)): 1}
        for torsion in (0, 3):
            x = BarrattEcclesElement({((1, 2), (2, 1)): 1}, torsion=torsion)
            zero = x.zero()
            for a, b in ((x, zero), (zero, x), (zero, zero),
                         (x.create(mixed), zero), (zero, x.create(mixed))):
                with self.subTest(a=a, b=b, torsion=torsion):
                    y = a.compose(b, 1)
                    self.assertEqual(y, zero)
                    self.assertEqual(vars(y), vars(zero))
                    self.assertIsNot(y, a)
            # the boundary of a permutation is zero
            y = BarrattEcclesElement({((1, 2),): 1}, torsion=torsion)
            self.assertEqual(x.compose(y, 1).boundary(),
                             x.boundary().compose(y, 1)
                             - x.compose(y.boundary(), 1))

            # the torsions must agree, also for zero
            for a, b in ((x, zero), (zero, x), (zero, zero)):
                with self.assertRaisesRegex(TypeError, 'torsion'):
                    a.compose(b.create(b).set_torsion(7), 1)
        with self.assertRaisesRegex(TypeError, 'homogeneous'):
            x.create(mixed).compose(x, 1)

    def test_compose_position(self):
        x = BarrattEcclesElement({((1, 2, 3), (2, 1, 3)): 1})
        y = BarrattEcclesElement({((1, 2), (2, 1)): 1})
        for position in (-1, 0, 4, 1.5, '1', None):
            with self.subTest(position=position):
                message = (f'position = {position!r} must be an integer '
                           'between 1 and 3,')
                with self.assertRaisesRegex(TypeError, message):
                    x.compose(y, position)
                # no condition if one of the elements is zero
                self.assertEqual(x.compose(y.zero(), position), x.zero())
                self.assertEqual(x.zero().compose(y, position), x.zero())

    def test_compose_class(self):
        # defined only between elements of the same class, also for zero
        x = BarrattEcclesElement({((1, 2), (2, 1)): 1})
        for y in (x.table_reduction(), SymmetricRingElement({(1, 2): 1}),
                  CubicalElement({((2, 1), (1, 0)): 1}), CubicalElement(),
                  FreeModuleElement(x)):
            for z in (x, x.zero()):
                with self.subTest(x=z, y=y):
                    with self.assertRaisesRegex(TypeError, 'class'):
                        z.compose(y, 1)

    def test_suspension(self):
        def suspension(k):
            return BarrattEcclesElement({k: 1}).suspension()

        # the first values do not form a permutation
        self.assertFalse(suspension(((1, 2, 3), (1, 3, 2), (2, 1, 3))))
        # the degree is less than the arity minus one
        self.assertFalse(suspension(((1, 2),)))
        self.assertFalse(suspension(((1, 2, 3), (2, 1, 3))))
        # nonzero values
        self.assertEqual(suspension(((1, 2), (2, 1))), {((2, 1),): 1})
        self.assertEqual(suspension(((2, 1), (1, 2), (2, 1))),
                         {((1, 2), (2, 1)): -1})
        self.assertEqual(
            suspension(((1, 2, 3), (3, 1, 2), (2, 1, 3), (1, 2, 3))),
            {((2, 1, 3), (1, 2, 3)): -1})

        # only defined for homogeneous elements
        x = BarrattEcclesElement({((1, 2),): 1, ((1, 2), (2, 1)): 1})
        with self.assertRaises(TypeError):
            x.suspension()

    def test_suspension_torsion(self):
        a, b, c = (1, 2, 3), (2, 1, 3), (3, 1, 2)
        # the first values are (1,2,3), (2,1,3), (2,1,3) and (1,3,2)
        data = {(a, b, c): 1, (b, a, c): 2, ((2, 3, 1), a, c): 1,
                (a, c, b): 3}
        expected = {0: {(c,): -2, (b,): -3},
                    2: {(b,): 1},
                    3: {(c,): 1}}
        for torsion, value in expected.items():
            x = BarrattEcclesElement(data, torsion=torsion)
            with self.subTest(torsion=torsion):
                self.assertEqual(x.suspension(), value)
                self.assertEqual(x.suspension().torsion, x.torsion)
                self.assertEqual(x.table_reduction().suspension(),
                                 x.suspension().table_reduction())

    def test_suspension_morphism(self):
        # chain map, equivariant up to the signature, and compatible with
        # table reduction
        for arity, degree in ((2, 1), (2, 2), (2, 3), (3, 1), (3, 2), (3, 3)):
            chain_sign = (-1) ** (arity - 1)
            for k in basis(arity, degree):
                x = BarrattEcclesElement({k: 1})
                sx = x.suspension()
                with self.subTest(x=k):
                    self.assertEqual(x.boundary().suspension(),
                                     chain_sign * sx.boundary())
                    self.assertEqual(x.table_reduction().suspension(),
                                     sx.table_reduction())
                    for p in permutations(range(1, arity + 1)):
                        rho = SymmetricRingElement({p: 1})
                        sign = SymmetricGroupElement(p).sign
                        expected = sign * (rho * sx) if sx else sx
                        self.assertEqual((rho * x).suspension(), expected)

    def test_suspension_compose(self):
        # x o_i y is sent to (-1)^((s-1)(|x|+i-1)) times the composition of
        # the images, where s is the arity of y
        nonzero_signs = set()
        for (r, dx), (s, dy) in product(((2, 1), (2, 2), (3, 2)), repeat=2):
            # up to the actions, the initial permutation of y is the identity
            for k1, k2 in product(basis(r, dx), basis(s, dy)):
                if k2[0] != tuple(range(1, s + 1)):
                    continue
                x = BarrattEcclesElement({k1: 1})
                y = BarrattEcclesElement({k2: 1})
                sx, sy = x.suspension(), y.suspension()
                for i in range(1, r + 1):
                    sign = (-1) ** ((s - 1) * (dx + i - 1))
                    expected = x.zero()
                    if sx and sy:
                        expected = sign * sx.compose(sy, i)
                    if expected:
                        nonzero_signs.add(sign)
                    with self.subTest(x=k1, y=k2, position=i):
                        self.assertEqual(
                            x.compose(y, i).suspension(), expected)
        self.assertEqual(nonzero_signs, {1, -1})

    def test_table_reduction(self):
        # chain map
        b = BarrattEcclesElement({((1, 2, 3, 4), (1, 4, 3, 2)): 1,
                                  ((1, 2, 4, 3), (3, 4, 2, 1)): 2})
        dtr_b = b.table_reduction().boundary()
        trd_b = b.boundary().table_reduction()
        self.assertEqual(dtr_b, trd_b)

        # equivariant
        sym = SymmetricRingElement({(1, 3, 2, 4): 1,
                                    (2, 1, 3, 4): -1})
        sym_tr_b = sym * (b.table_reduction())
        tr_sym_b = (sym * b).table_reduction()
        self.assertEqual(sym_tr_b, tr_sym_b)

        a = BarrattEcclesElement({((1, 2, 3), (1, 3, 2)): 1,
                                  ((2, 1, 3), (1, 2, 3)): 2})
        tr_ab = a.compose(b, 2).table_reduction()
        tra_trb = a.table_reduction().compose(b.table_reduction(), 2)
        self.assertEqual(tr_ab, tra_trb)

    def test_alexander_whitney(self):
        # the diagonal is a coassociative and counital chain map
        def boundary(element):
            answer = element.zero()
            for (a, b), v in element.items():
                left = BarrattEcclesElement({a: 1}, torsion=element.torsion)
                right = BarrattEcclesElement({b: 1}, torsion=element.torsion)
                sign = (-1) ** left.degree
                answer += answer.create(
                    {(k, b): v * c for k, c in left.boundary().items()})
                answer += answer.create(
                    {(a, k): v * sign * c
                     for k, c in right.boundary().items()})
            return answer

        x = BarrattEcclesElement({((1, 2), (2, 1)): 2, ((2, 1), (1, 2)): -1})
        self.assertEqual(x.diagonal(), FreeModuleElement({
            (((1, 2),), ((1, 2), (2, 1))): 2,
            (((1, 2), (2, 1)), ((2, 1),)): 2,
            (((2, 1),), ((2, 1), (1, 2))): -1,
            (((2, 1), (1, 2)), ((1, 2),)): -1,
        }))

        permutations_3 = tuple(permutations((1, 2, 3)))
        for degree in range(4):
            repeat = [permutations_3] * min(degree + 1, 3) + [
                permutations_3[:2]] * (degree - 2)
            for key in product(*repeat):
                x = BarrattEcclesElement({key: 1}, torsion=5)
                if not x:
                    continue
                with self.subTest(x=key):
                    diagonal = x.diagonal()
                    self.assertEqual(boundary(diagonal),
                                     x.boundary().diagonal())

                    left, right = FreeModuleElement(torsion=5), x.zero()
                    iterated = FreeModuleElement(torsion=5)
                    for (a, b), v in diagonal.items():
                        for (c, d), w in BarrattEcclesElement(
                                {a: v}, torsion=5).diagonal().items():
                            iterated += iterated.create({(c, d, b): w})
                        if len(a) == 1:
                            right += right.create({b: v})
                        if len(b) == 1:
                            left += left.create({a: v})
                    self.assertEqual(x.diagonal(2), iterated)
                    self.assertEqual(right, x)
                    self.assertEqual(dict(left), dict(x))

    def test_table_reduction_filtration(self):
        # TR preserves the little-cubes filtration ([BF] Section 1.6): an
        # element of complexity n - 1 lies in F_n E and its table reduction
        # lies in F_n X, formed by surjections of complexity at most n. The
        # anchor examples are those of [BF]: ((1,2),(2,1),(1,2)) in F_3 E
        # and its table reduction (1,2,1,2) in F_3 X.
        b = BarrattEcclesElement({((1, 2), (2, 1), (1, 2)): 1})
        self.assertEqual(b.complexity, 2)
        self.assertEqual(b.table_reduction().complexity, 3)

        keys = [((1, 2, 3), (2, 1, 3), (3, 1, 2), (3, 2, 1)),
                ((2, 3, 1), (3, 1, 2)),
                ((1, 2, 3, 4), (1, 4, 3, 2), (1, 2, 4, 3))]
        for key in keys:
            b = BarrattEcclesElement({key: 1})
            tr = b.table_reduction()
            if tr:
                self.assertLessEqual(tr.complexity, b.complexity + 1)

    def test_call_simplicial_chain_map(self):
        x = BarrattEcclesElement({((1, 2, 3), (1, 3, 2), (2, 3, 1)): 1})
        c = Simplicial.standard_element(3)
        dx_c = x.boundary()(c)
        d_xc = x(c).boundary()
        x_dc = x(c.boundary())
        self.assertEqual(d_xc - ((-1) ** x.degree) * x_dc, dx_c)

    def test_call_simplicial_factors_through_table_reduction(self):
        x = BarrattEcclesElement({((1, 2), (2, 1), (1, 2)): 1})
        c = SimplicialElement({((0, 1, 2), (3, 4, 5)): 1})
        for coord in (1, 2):
            self.assertEqual(x(c, coord),
                             x.table_reduction()(c, coord))

    def test_call_coord(self):
        # the tensor factors are counted from 1, also if the table reduction
        # is zero
        x = BarrattEcclesElement({((1, 2), (2, 1)): 1})
        y = BarrattEcclesElement({((1, 2, 3), (1, 3, 2), (3, 1, 2)): 1})
        self.assertFalse(y.table_reduction())
        for standard in (Simplicial, Cubical):
            c = standard.standard_element(2, 2)
            for u, coord in product((x, y), (-1, 0, 3)):
                with self.subTest(standard=standard.__name__, u=u,
                                  coord=coord):
                    with self.assertRaisesRegex(TypeError, 'coord'):
                        u(c, coord)
                    self.assertEqual(u.zero()(c, coord), c.zero())

    def test_call_cubical(self):
        # on the interval, the coefficient is the sign sorting the entries
        # selected in the rows
        interval = Cubical.standard_element(1)
        x = BarrattEcclesElement({((1, 2, 3), (3, 1, 2)): 1})
        self.assertEqual(x(interval), CubicalElement({
            ((2,), (1,), (2,)): 1, ((0,), (2,), (2,)): 1}))
        y = BarrattEcclesElement({((2, 1, 3), (1, 2, 3)): 1})
        self.assertEqual(y(interval), CubicalElement({
            ((2,), (2,), (1,)): -1}))
        # not determined by the table reduction, which is zero
        z = BarrattEcclesElement({((1, 2, 3), (1, 3, 2), (3, 1, 2)): 1})
        self.assertFalse(z.table_reduction())
        self.assertEqual(z(Cubical.standard_element(2)), CubicalElement({
            ((0, 2), (2, 1), (2, 2)): -1}))

    def test_call_cubical_degree_zero(self):
        c = Cubical.standard_element(3)
        x = BarrattEcclesElement({((1, 2, 3),): 1})
        self.assertEqual(x(c), c.iterated_diagonal(2))

    def test_call_cubical_chain_map(self):
        c = CubicalElement({((2, 1, 2),): 1, ((2, 2, 0),): 2})
        cases = [(r, d, c) for r, d in ((2, 1), (2, 2), (3, 1))]
        cases += [(2, 3, Cubical.standard_element(3)),
                  (3, 2, Cubical.standard_element(2))]
        for r, d, c in cases:
            for k in basis(r, d):
                x = BarrattEcclesElement({k: 1})
                with self.subTest(k=k):
                    self.assertEqual(
                        x(c).boundary() - (-1) ** d * x(c.boundary()),
                        x.boundary()(c))

    def test_call_cubical_equivariance(self):
        c = Cubical.standard_element(2)
        for r, d in ((2, 2), (3, 1)):
            for k in basis(r, d):
                x = BarrattEcclesElement({k: 1})
                for pi in permutations(range(1, r + 1)):
                    rho = SymmetricRingElement({pi: 1})
                    self.assertEqual((rho * x)(c), rho * x(c))

    def test_call_cubical_composition(self):
        c = Cubical.standard_element(2)
        for r, d, s, e in ((2, 1, 2, 0), (2, 1, 2, 1), (2, 2, 2, 1),
                           (2, 1, 3, 1), (3, 1, 2, 1)):
            for k1, k2 in product(basis(r, d)[:12], basis(s, e)[:6]):
                x = BarrattEcclesElement({k1: 1})
                y = BarrattEcclesElement({k2: 1})
                for i in range(1, r + 1):
                    with self.subTest(x=k1, y=k2, i=i):
                        self.assertEqual(x.compose(y, i)(c),
                                         (-1) ** (d * e) * y(x(c), i))

    def test_call_cubical_table_reduction(self):
        for n, d in product(range(4), range(5)):
            c = Cubical.standard_element(n)
            for k in basis(2, d):
                x = BarrattEcclesElement({k: 1})
                self.assertEqual(x(c), x.table_reduction()(c))
        # it does not hold in greater arities
        x = BarrattEcclesElement({((1, 2, 3), (3, 1, 2)): 1}, torsion=2)
        c = Cubical.standard_element(2, torsion=2)
        self.assertNotEqual(x(c), x.table_reduction()(c))

    def test_call_cubical_cartan_serre_map(self):
        for r, d, n in ((2, 1, 3), (2, 2, 3), (3, 1, 3), (3, 2, 2)):
            for k, cube in product(basis(r, d)[::7],
                                   product((0, 1, 2), repeat=n)):
                x = BarrattEcclesElement({k: 1})
                c = CubicalElement({(cube,): 1})
                self.assertEqual(x(c).cartan_serre_map(),
                                 x(c.cartan_serre_map()))

    def test_call_cubical_on_factor(self):
        x = BarrattEcclesElement({((1, 2), (2, 1)): 1}, torsion=3)
        c = CubicalElement({((2,), (2,), (1,)): 1}, torsion=3)
        self.assertEqual(x(c, 1), CubicalElement(
            {((2,), (2,), (2,), (1,)): 1}, torsion=3))
        # the element of degree 1 passes the first factor
        self.assertEqual(x(c, 2), CubicalElement(
            {((2,), (2,), (2,), (1,)): -1}, torsion=3))
        self.assertFalse(x(c, 3))

    def test_call_cubical_input(self):
        x = BarrattEcclesElement({((1, 2), (2, 1)): 1})
        c = Cubical.standard_element(2)
        self.assertEqual(x.zero()(c), c.zero())
        self.assertEqual(x(c.zero()), c.zero())
        with self.assertRaises(TypeError):
            x(c, 2)
        with self.assertRaises(TypeError):
            x(Cubical.standard_element(2, torsion=3))
        with self.assertRaises(TypeError):
            (x + BarrattEcclesElement({((1, 2),): 1}))(c)


class TestBarrattEccles(unittest.TestCase):
    def test_deprecated_aliases(self):
        with self.assertWarns(DeprecationWarning):
            old_map = BarrattEccles.may_steenrod_structure(3, 2, torsion=3)
        self.assertEqual(
            old_map,
            BarrattEccles.may_steenrod_map(3, 2, torsion=3),
        )

        with self.assertWarns(DeprecationWarning):
            old_operation = BarrattEccles.steenrod_operation(3, 2, 3)
        self.assertEqual(
            old_operation,
            BarrattEccles.steenrod_operation_representative(3, 2, 3),
        )

    def test_cartan_homotopy(self):
        identity = (1, 2, 3, 4)
        transposition_23 = (1, 3, 2, 4)
        transposition_34 = (1, 2, 4, 3)
        double_transposition = (2, 1, 4, 3)
        conjugated_transposition = (2, 4, 1, 3)

        expected_0 = BarrattEcclesElement({
            (transposition_23, identity): 1,
        }, torsion=2)
        self.assertEqual(BarrattEccles.cartan_homotopy(0), expected_0)

        expected_1 = BarrattEcclesElement({
            (transposition_23, identity, double_transposition): 1,
            (transposition_23, conjugated_transposition,
             double_transposition): 1,
            (identity, transposition_34, double_transposition): 1,
        }, torsion=2)
        self.assertEqual(BarrattEccles.cartan_homotopy(1), expected_1)

        expected_table_reduction_2 = {
            (1, 3, 2, 3, 4, 3, 4),
            (1, 2, 4, 1, 4, 3, 4),
            (1, 2, 1, 3, 2, 3, 4),
            (1, 3, 2, 3, 2, 3, 4),
        }
        self.assertEqual(
            set(BarrattEccles.cartan_homotopy(2).table_reduction()),
            expected_table_reduction_2,
        )

        with self.assertRaises(TypeError):
            BarrattEccles.cartan_homotopy(1.0)
        with self.assertRaises(TypeError):
            BarrattEccles.cartan_homotopy(True)
        with self.assertRaises(ValueError):
            BarrattEccles.cartan_homotopy(-1)
        with self.assertRaises(TypeError):
            BarrattEccles.cartan_homotopy(0, arity=True)
        with self.assertRaises(ValueError):
            BarrattEccles.cartan_homotopy(0, arity=1)

        odd = BarrattEccles.cartan_homotopy(2, arity=3)
        self.assertEqual(odd.torsion, 3)
        self.assertEqual(odd.arity, 6)
        self.assertEqual(odd.degree, 3)
        self.assertEqual(len(odd), 16)
        self.assertEqual(len(odd.table_reduction()), 25)

    def test_cartan_relator_identity(self):
        # tau acts on the product of cochains so that, for example,
        # (a, a, a, b, b, b) is evaluated as a b a b a b
        cases = [
            (3, (2, 3, 1), (2, 3, 1, 5, 6, 4), (1, 4, 2, 5, 3, 6)),
            (4, (2, 3, 4, 1), (2, 3, 4, 1, 6, 7, 8, 5),
             (1, 5, 2, 6, 3, 7, 4, 8)),
        ]
        for arity, *data in cases:
            self.check_cartan_relator_identity(
                arity, *map(SymmetricGroupElement, data))

    def check_cartan_relator_identity(
            self, arity, rotation, block_rotation, tau):
        product = BarrattEccles.may_steenrod_map(
            2, 0, torsion=arity)

        def action(element, permutation, exponent=1):
            return SymmetricRingElement(
                {permutation ** exponent: 1}, torsion=arity) * element

        def interleaved_product(element):
            answer = element
            for position in range(1, 2 * arity, 2):
                answer = answer.compose(product, position)
            return answer

        def reordered_product(degree):
            source = BarrattEccles.may_steenrod_map(
                arity, degree, torsion=arity)
            return action(interleaved_product(source), tau)

        def cyclic_diagonal_product(degree):
            half_degree = degree // 2
            terms = []
            if degree % 2 == 0:
                terms.extend(
                    (2 * j, 2 * (half_degree - j), 0, 0)
                    for j in range(half_degree + 1)
                )
                terms.extend(
                    (2 * j + 1, 2 * (half_degree - 1 - j) + 1,
                     left_action, right_action_power)
                    for j in range(half_degree)
                    for left_action in range(arity)
                    for right_action_power in range(
                        left_action + 1, arity)
                )
            else:
                for j in range(half_degree + 1):
                    terms.extend((
                        (2 * j, 2 * (half_degree - j) + 1, 0, 0),
                        (2 * j + 1, 2 * (half_degree - j), 0, 1),
                    ))

            answer = BarrattEcclesElement(torsion=arity)
            for left_degree, right_degree, left_power, right_power in terms:
                left = action(
                    BarrattEccles.may_steenrod_map(
                        arity, left_degree, torsion=arity),
                    rotation, left_power)
                right = action(
                    BarrattEccles.may_steenrod_map(
                        arity, right_degree, torsion=arity),
                    rotation, right_power)
                answer += product.compose(left, 1).compose(
                    right, arity + 1)
            return answer

        for degree in range(4):
            homotopy = BarrattEccles.cartan_homotopy(
                degree, arity=arity)
            left_hand_side = homotopy.boundary()
            if degree:
                previous = BarrattEccles.cartan_homotopy(
                    degree - 1, arity=arity)
                if degree % 2:
                    left_hand_side += (
                        action(previous, block_rotation) - previous)
                else:
                    for exponent in range(arity):
                        left_hand_side += action(
                            previous, block_rotation, exponent)

            right_hand_side = (
                cyclic_diagonal_product(degree)
                - reordered_product(degree)
            )
            with self.subTest(arity=arity, degree=degree):
                self.assertEqual(left_hand_side, right_hand_side)

    def test_cartan_homotopy_boundary(self):
        x_0 = BarrattEcclesElement({((1, 2),): 1}, torsion=2)
        transposition_23 = SymmetricRingElement(
            {(1, 3, 2, 4): 1}, torsion=2)
        double_transposition_plus_identity = SymmetricRingElement({
            (2, 1, 4, 3): 1,
            (1, 2, 3, 4): 1,
        }, torsion=2)

        for i in range(5):
            x_i = BarrattEccles.may_steenrod_map(2, i, torsion=2)
            first = transposition_23 * x_i.compose(x_0, 1).compose(x_0, 3)

            second = BarrattEcclesElement(torsion=2)
            for (left, right), coefficient in x_i.diagonal().items():
                left = BarrattEcclesElement({left: 1}, torsion=2)
                right = BarrattEcclesElement({right: 1}, torsion=2)
                second += coefficient * x_0.compose(left, 1).compose(right, 3)

            boundary = BarrattEccles.cartan_homotopy(i).boundary()
            if i > 0:
                boundary += double_transposition_plus_identity * (
                    BarrattEccles.cartan_homotopy(i - 1))
            self.assertEqual(boundary, first + second)

    def test_adem_homotopy(self):
        identity = (1, 2, 3, 4)
        transposition_23 = (1, 3, 2, 4)
        transposition_34 = (1, 2, 4, 3)
        double_transposition = (2, 1, 4, 3)
        d8_rotation = (3, 4, 1, 2)
        transposition_13_24_34 = (3, 1, 4, 2)

        expected = BarrattEcclesElement({
            (identity, transposition_34, double_transposition): 1,
            (identity, transposition_23, transposition_13_24_34): 1,
            (identity, d8_rotation, transposition_13_24_34): 1,
        }, torsion=2)
        self.assertEqual(BarrattEccles.adem_homotopy(1, 0), expected)

        expected_table_reduction = {
            (1, 2, 3, 2, 4, 2),
            (1, 3, 4, 1, 4, 2),
        }
        self.assertEqual(
            set(BarrattEccles.adem_homotopy(1, 0).table_reduction()),
            expected_table_reduction,
        )

        for q, p in ((1, 0), (2, 1)):
            homotopy = BarrattEccles.adem_homotopy(q, p)
            self.assertEqual(homotopy.arity, 4)
            self.assertEqual(homotopy.degree, p + q + 1)
            self.assertEqual(homotopy.boundary().boundary(), homotopy.zero())
            self.assertEqual(
                homotopy.table_reduction().boundary(),
                homotopy.boundary().table_reduction(),
            )

        with self.assertRaises(TypeError):
            BarrattEccles.adem_homotopy(1.0, 0)
        with self.assertRaises(TypeError):
            BarrattEccles.adem_homotopy(True, 0)
        with self.assertRaises(ValueError):
            BarrattEccles.adem_homotopy(0, 0)
        with self.assertRaises(ValueError):
            BarrattEccles.adem_homotopy(1, -1)

    def test_adem_coboundary(self):
        def theta(degree):
            return BarrattEccles.may_steenrod_map(
                2, degree, torsion=2)

        def symmetric_adem_term(outer_index, inner_index):
            answer = BarrattEcclesElement(torsion=2)
            for ell in range(inner_index // 2 + 1):
                coefficient = comb(
                    inner_index - ell, inner_index - 2 * ell) % 2
                outer_degree = outer_index - inner_index + 2 * ell
                if coefficient == 0 or outer_degree < 0:
                    continue
                inner = theta(inner_index - ell)
                answer += theta(outer_degree).compose(
                    inner, 1).compose(inner, 3)
            return answer

        homotopy = BarrattEccles.adem_homotopy(1, 0)
        theta_0 = theta(0)
        theta_1 = theta(1)
        correction = theta_1.compose(theta_0, 1).compose(theta_1, 3)
        self.assertEqual(
            BarrattEccles.adem_coboundary(1, 0),
            homotopy + correction,
        )

        for q, p in ((1, 0), (2, 1), (3, 1)):
            coboundary = BarrattEccles.adem_coboundary(q, p)
            self.assertEqual(coboundary.arity, 4)
            self.assertEqual(coboundary.degree, p + q + 1)
            self.assertEqual(
                coboundary.table_reduction().boundary(),
                coboundary.boundary().table_reduction(),
            )
            residual = coboundary.boundary()
            residual += symmetric_adem_term(q, p)
            residual += symmetric_adem_term(p, q)
            self.assertFalse(residual.orbit(), msg=(q, p))

        with self.assertRaises(TypeError):
            BarrattEccles.adem_coboundary(1.0, 0)
        with self.assertRaises(TypeError):
            BarrattEccles.adem_coboundary(True, 0)
        with self.assertRaises(ValueError):
            BarrattEccles.adem_coboundary(0, 0)
        with self.assertRaises(ValueError):
            BarrattEccles.adem_coboundary(1, -1)

    def test_may_steenrod_map(self):
        t = SymmetricRing.transposition_element(6)
        x = BarrattEccles.may_steenrod_map(6, 3).boundary()
        y = t * BarrattEccles.may_steenrod_map(6, 2)
        self.assertEqual(x, y)

        n = SymmetricRing.norm_element(5, torsion=7)
        x = BarrattEccles.may_steenrod_map(5, 6, torsion=7).boundary()
        y = n * BarrattEccles.may_steenrod_map(5, 5, torsion=7)
        self.assertEqual(x, y)

        self.assertEqual(BarrattEccles.may_steenrod_map(2, 1, torsion=0).torsion,
                         0)
        self.assertFalse(BarrattEccles.may_steenrod_map(2, 1, torsion=1))
        self.assertEqual(BarrattEccles.may_steenrod_map(2, 1, torsion=-5),
                         BarrattEccles.may_steenrod_map(2, 1, torsion=5))
        with self.assertRaises(TypeError):
            BarrattEccles.may_steenrod_map(2, 1, torsion=False)

    def test_may_steenrod_map_negative_degree(self):
        for degree in (-1, -2):
            x = BarrattEccles.may_steenrod_map(3, degree, torsion=3)
            self.assertEqual(x, BarrattEcclesElement(torsion=3))
            self.assertEqual(x.torsion, 3)

    def test_steenrod_operation_representative(self):
        x = BarrattEccles.steenrod_operation_representative(3, 2, 3)
        y = BarrattEcclesElement({
            ((1, 2, 3), (2, 3, 1), (3, 1, 2)): 2,
            ((1, 2, 3), (3, 1, 2), (1, 2, 3)): 2,
        }, torsion=3)
        self.assertEqual(x, y)

        self.assertEqual(
            BarrattEccles.steenrod_operation_representative(2, 0, 1),
            BarrattEcclesElement(torsion=2),
        )
        with self.assertRaises(TypeError):
            BarrattEccles.steenrod_operation_representative(
                2, 0, 0, bockstein=True)
        with self.assertRaises(TypeError):
            BarrattEccles.steenrod_operation_representative(
                2, 0, 0, bockstein=1)
        with self.assertRaises(TypeError):
            BarrattEccles.steenrod_operation_representative(
                2, 0, 0, convention='McClure-Smith')


if __name__ == '__main__':
    unittest.main()
