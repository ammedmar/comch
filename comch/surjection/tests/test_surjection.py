import copy
import operator
import pickle
import unittest
from itertools import combinations, permutations, product
from math import comb
from unittest import mock

from comch.barratt_eccles import BarrattEccles
from comch.free_module import FreeModuleElement
from comch.surjection import (
    Surjection, SurjectionElement, SurjectionTensorElement)
from comch.symmetric import (
    SymmetricGroupElement, SymmetricRing, SymmetricRingElement)
from comch.simplicial import SimplicialElement, Simplicial
from comch.cubical import Cubical, CubicalElement


def to_mcclure_smith(x):
    """Image of *x* under the isomorphism of operads from the Berger-Fresse
    to the McClure-Smith convention."""
    answer = SurjectionElement(torsion=x.torsion, convention='McClure-Smith')
    for k, v in x.items():
        values = [i for idx, i in enumerate(k) if i in k[idx + 1:]]
        kappa = sum(i > j for i, j in combinations(values, 2))
        answer += answer.create({k: (-1) ** kappa * v})
    return answer


class TestSurjectionElement(unittest.TestCase):

    def setUp(self):
        self.x = SurjectionElement({(1, 3, 1, 2, 1): 1})

    def test_arity(self):
        self.assertEqual(self.x.arity, 3)

    def test_degree(self):
        self.assertEqual(self.x.degree, 2)

    def test_complexity(self):
        self.assertEqual(self.x.complexity, 2)

        # the maximum over basis elements, also if not homogeneous
        mixed = SurjectionElement({(1, 2, 3): 1, (1, 2): 1, (1, 2, 1, 2): 1})
        self.assertIsNone(mixed.arity)
        self.assertIsNone(mixed.degree)
        self.assertEqual(mixed.complexity, 3)
        self.assertEqual(SurjectionElement().complexity, 0)

    def test_boundary(self):
        self.assertEqual(self.x.boundary().boundary(), self.x.zero())

        self.x.convention = 'Berger-Fresse'
        self.assertEqual(self.x.boundary().boundary(), self.x.zero())

        self.x.set_torsion(2)
        self.assertEqual(self.x.boundary().boundary(), self.x.zero())

    def test_convention(self):
        # only the two supported conventions are accepted
        for convention in ('BF', 'berger-fresse', '', 0, ['Berger-Fresse']):
            with self.subTest(convention=convention):
                with self.assertRaisesRegex(ValueError, 'convention'):
                    SurjectionElement({(1, 2, 1): 1}, convention=convention)
                with self.assertRaisesRegex(ValueError, 'convention'):
                    SurjectionElement(convention=convention)
                with self.assertRaisesRegex(ValueError, 'convention'):
                    self.x.convention = convention
                self.assertEqual(self.x.convention, 'Berger-Fresse')
                with self.assertRaisesRegex(ValueError, 'convention'):
                    Surjection.may_steenrod_map(2, 1, convention=convention)
                with mock.patch.object(
                        SurjectionElement, 'default_convention', convention):
                    with self.assertRaisesRegex(ValueError, 'convention'):
                        SurjectionElement()

        for convention in ('Berger-Fresse', 'McClure-Smith'):
            x = SurjectionElement({(1, 2, 1): 1}, convention=convention)
            self.assertEqual(x.convention, convention)
            self.assertEqual(x.boundary().convention, convention)
            self.assertEqual(vars(x),
                             {'convention': convention, 'torsion': 0})

    def test_mixed_attributes(self):
        # sums and compositions require equal torsion and convention, also
        # for zero and over Z/2, where the signs of the conventions agree
        operations = {
            'add': operator.add, 'sub': operator.sub,
            'iadd': operator.iadd, 'isub': operator.isub,
            'compose': lambda x, y: x.compose(y, 1),
        }
        attributes = list(product((0, 2, 3),
                                  ('Berger-Fresse', 'McClure-Smith')))
        data = ({(1, 2, 1): 1}, {})
        for (a, b), (d, e) in product(product(attributes, repeat=2),
                                      product(data, repeat=2)):
            for name, operation in operations.items():
                x = SurjectionElement(d, *a)
                y = SurjectionElement(e, *b)
                with self.subTest(x=a, y=b, data=(d, e), operation=name):
                    if a != b:
                        attribute = 'torsion' if a[0] != b[0] else 'convention'
                        with self.assertRaisesRegex(TypeError, attribute):
                            operation(x, y)
                        self.assertEqual(dict(x), d)
                    else:
                        self.assertEqual(vars(operation(x, y)), vars(y))

    def test_rmul(self):
        rho = SymmetricRing.rotation_element(3)
        a, b = (rho * self.x).boundary(), rho * self.x.boundary()
        self.assertEqual(a, b)

        self.x.convention = 'Berger-Fresse'
        a, b = (rho * self.x).boundary(), rho * self.x.boundary()
        self.assertEqual(a, b)

        self.assertEqual(3 * self.x, SurjectionElement({(1, 3, 1, 2, 1): 3}))

    def test_orbit(self):
        for conv in ['McClure-Smith', 'Berger-Fresse']:
            x = SurjectionElement({(1, 3, 1, 2, 1): 1}, convention=conv)
            a = x.orbit(representation='trivial')
            self.assertEqual(a, SurjectionElement({(1, 2, 1, 3, 1): 1},
                                                  convention=conv))

            b = x.orbit(representation='sign')
            self.assertEqual(b, SurjectionElement({(1, 2, 1, 3, 1): -1},
                                                  convention=conv))

    def test_call_simplicial(self):
        s = self.x
        s.convention = 'McClure-Smith'
        x = Simplicial.standard_element(3)
        ds_x = s.boundary()(x)
        d_sx = s(x).boundary()
        s_dx = s(x.boundary())
        self.assertEqual(d_sx - ((-1) ** s.degree) * s_dx, ds_x)

        x = SimplicialElement({((0, 1, 2), (3, 4), (5, 6)): 1})
        ds_x = s.boundary()(x, 2)
        d_sx = s(x, 2).boundary()
        s_dx = s(x.boundary(), 2)
        self.assertEqual(d_sx - ((-1) ** s.degree) * s_dx, ds_x)

    def test_boundary_berger_fresse_example(self):
        # worked example in Section 1.2.3 of Berger-Fresse
        u = SurjectionElement({(1, 3, 2, 1, 4, 2, 1): 1},
                              convention='Berger-Fresse')
        expected = SurjectionElement({
            (3, 2, 1, 4, 2, 1): 1,
            (1, 3, 1, 4, 2, 1): -1,
            (1, 3, 2, 4, 2, 1): 1,
            (1, 3, 2, 1, 4, 1): 1,
            (1, 3, 2, 1, 4, 2): -1,
        }, convention='Berger-Fresse')
        self.assertEqual(u.boundary(), expected)

    def test_compose_berger_fresse_example(self):
        # worked example in Section 1.2.6 of Berger-Fresse
        a = SurjectionElement({(1, 2, 1, 3): 1},
                              convention='Berger-Fresse')
        b = SurjectionElement({(1, 2, 1): 1},
                              convention='Berger-Fresse')
        expected = SurjectionElement({
            (1, 3, 1, 2, 1, 4): 1,
            (1, 2, 3, 2, 1, 4): -1,
            (1, 2, 1, 3, 1, 4): -1,
        }, convention='Berger-Fresse')
        self.assertEqual(a.compose(b, 1), expected)

    def test_compose_mcclure_smith_example(self):
        # computed by hand from Definition 2.25 of McClure-Smith; the signs
        # differ from those of Berger-Fresse
        cases = [
            ((1, 2, 1), (2, 1, 2), {
                (2, 3, 2, 1, 2): 1,
                (2, 1, 3, 1, 2): 1,
                (2, 1, 2, 3, 2): -1}),
            ((1, 2, 1, 2), (1, 2, 1), {
                (1, 3, 1, 2, 1, 3): -1,
                (1, 2, 3, 2, 1, 3): 1,
                (1, 2, 1, 3, 1, 3): 1}),
        ]
        for k1, k2, expected in cases:
            x = SurjectionElement({k1: 1}, convention='McClure-Smith')
            y = SurjectionElement({k2: 1}, convention='McClure-Smith')
            with self.subTest(x=k1, y=k2):
                self.assertEqual(dict(x.compose(y, 1)), expected)

    def test_compose_conventions(self):
        # u -> (-1)^kappa(u) u, where kappa(u) is the number of pairs of
        # caesuras of u with decreasing values, preserves compositions
        for (r, d), (s, e) in product(
                ((1, 0), (2, 1), (2, 2), (2, 3), (3, 1), (3, 2)), repeat=2):
            if d + e > 4:
                continue
            for k1, k2 in product(Surjection.basis(r, d),
                                  Surjection.basis(s, e)):
                x = SurjectionElement({k1: 1}, convention='Berger-Fresse')
                y = SurjectionElement({k2: 1}, convention='Berger-Fresse')
                for i in range(1, r + 1):
                    with self.subTest(x=k1, y=k2, position=i):
                        self.assertEqual(
                            to_mcclure_smith(x.compose(y, i)),
                            to_mcclure_smith(x).compose(
                                to_mcclure_smith(y), i))

    def test_compose_associativity(self):
        keys = [(1, 2, 1), (2, 1, 2, 1), (1, 3, 1, 2), (3, 1, 2, 3, 1)]
        for convention in SurjectionElement.conventions:
            basis = [SurjectionElement({k: 1}, convention=convention)
                     for k in keys]
            for x, y, z in product(basis, repeat=3):
                for i, j in product(range(1, x.arity + 1),
                                    range(1, y.arity + 1)):
                    with self.subTest(convention=convention, x=x, y=y, z=z,
                                      positions=(i, j)):
                        self.assertEqual(
                            x.compose(y, i).compose(z, i + j - 1),
                            x.compose(y.compose(z, j), i))
                sign = (-1) ** (y.degree * z.degree)
                for i, j in combinations(range(1, x.arity + 1), 2):
                    with self.subTest(convention=convention, x=x, y=y, z=z,
                                      parallel=(i, j)):
                        self.assertEqual(
                            x.compose(y, i).compose(z, j + y.arity - 1),
                            sign * x.compose(z, j).compose(y, i))

    def test_compose_derivation(self):
        for convention in SurjectionElement.conventions:
            x = SurjectionElement({(1, 2, 1, 3, 1): 1}, convention=convention)
            y = SurjectionElement({(2, 1, 2): 1}, convention=convention)
            for k in (1, 2, 3):
                d_xy = x.compose(y, k).boundary()
                dx_y = x.boundary().compose(y, k)
                x_dy = x.compose(y.boundary(), k)
                with self.subTest(convention=convention, position=k):
                    self.assertEqual(d_xy, dx_y + (-1) ** x.degree * x_dy)

    def test_call_simplicial_equivariance(self):
        # (sigma u)(x) = sigma u(x), permuting the output tensor factors
        # with the Koszul sign
        def permute_factors(element, sigma):
            answer = element.zero()
            for key, v in element.items():
                degrees = [len(spx) - 1 for spx in key]
                new_key = [None] * len(key)
                for idx, spx in enumerate(key):
                    new_key[sigma[idx] - 1] = spx
                sign_exp = sum(degrees[i] * degrees[j]
                               for i in range(len(key))
                               for j in range(i + 1, len(key))
                               if sigma[i] > sigma[j])
                answer += answer.create(
                    {tuple(new_key): (-1) ** (sign_exp % 2) * v})
            return answer

        x = Simplicial.standard_element(3)
        for convention in ('Berger-Fresse', 'McClure-Smith'):
            u = SurjectionElement({(1, 2, 3, 1, 2): 1},
                                  convention=convention)
            for sigma in ((2, 3, 1), (3, 1, 2), (2, 1, 3)):
                su = SymmetricRingElement({sigma: 1}) * u
                self.assertEqual(su(x), permute_factors(u(x), sigma))

    def test_call_simplicial_naturality(self):
        # the action commutes with the simplicial map relabeling vertices
        u = SurjectionElement({(1, 2, 1, 3): 1},
                              convention='Berger-Fresse')
        labels = (0, 2, 5, 6)
        pushed = SimplicialElement()
        for k, v in u(Simplicial.standard_element(3)).items():
            new_k = tuple(tuple(labels[i] for i in spx) for spx in k)
            pushed += pushed.create({new_k: v})
        self.assertEqual(pushed, u(SimplicialElement({(labels,): 1})))

    def test_call_simplicial_iterated_diagonal(self):
        # AW(1, 2, ..., r) is the (r-1)-fold Alexander-Whitney diagonal
        x = Simplicial.standard_element(3)
        for r in (2, 3, 4):
            u = SurjectionElement({tuple(range(1, r + 1)): 1},
                                  convention='Berger-Fresse')
            self.assertEqual(u(x), x.iterated_diagonal(r - 1))

    def test_call_simplicial_berger_fresse(self):
        s = SurjectionElement({(1, 3, 1, 2, 1): 1},
                              convention='Berger-Fresse')
        x = Simplicial.standard_element(3)
        ds_x = s.boundary()(x)
        d_sx = s(x).boundary()
        s_dx = s(x.boundary())
        self.assertEqual(d_sx - ((-1) ** s.degree) * s_dx, ds_x)

        x = SimplicialElement({((0, 1, 2), (3, 4), (5, 6)): 1})
        ds_x = s.boundary()(x, 2)
        d_sx = s(x, 2).boundary()
        s_dx = s(x.boundary(), 2)
        self.assertEqual(d_sx - ((-1) ** s.degree) * s_dx, ds_x)

    def test_call_simplicial_berger_fresse_cup_products(self):
        # closed formulas at the end of Section 2.2 of Berger-Fresse
        n = 4
        x = Simplicial.standard_element(n)

        cup_1 = SurjectionElement({(1, 2, 1): 1},
                                  convention='Berger-Fresse')
        expected = SimplicialElement()
        for i in range(n + 1):
            for j in range(i + 1, n + 1):
                key = (tuple(range(i + 1)) + tuple(range(j, n + 1)),
                       tuple(range(i, j + 1)))
                sign = (-1) ** (((n - j) * (j - i) + i) % 2)
                expected += expected.create({key: sign})
        self.assertEqual(cup_1(x), expected)

        cup_2 = SurjectionElement({(1, 2, 1, 2): 1},
                                  convention='Berger-Fresse')
        expected = SimplicialElement()
        for i in range(n + 1):
            for j in range(i + 1, n + 1):
                for k in range(j + 1, n + 1):
                    key = (tuple(range(i + 1)) + tuple(range(j, k + 1)),
                           tuple(range(i, j + 1)) + tuple(range(k, n + 1)))
                    sign = (-1) ** (((k - j) * (j - i + 1) + i + j) % 2)
                    expected += expected.create({key: sign})
        self.assertEqual(cup_2(x), expected)

    def test_call_simplicial_conventions_agree_mod_two(self):
        for key in [(1, 2, 1), (2, 1, 3, 1), (1, 2, 3, 1, 2)]:
            bf = SurjectionElement({key: 1}, torsion=2,
                                   convention='Berger-Fresse')
            ms = SurjectionElement({key: 1}, torsion=2,
                                   convention='McClure-Smith')
            x = Simplicial.standard_element(3, torsion=2)
            self.assertEqual(bf(x), ms(x))

    def test_call_simplicial_operadic(self):
        # (u o_k v)(x) = (-1)^{|u||v|} v(u(x), k), the Koszul sign of the
        # coendomorphism operad composition
        x = Simplicial.standard_element(3)
        keys = [(2, 1, 2), (1, 2, 1), (1, 2, 1, 2), (2, 3, 1, 2)]
        for convention in SurjectionElement.conventions:
            for k1, k2 in product(keys, repeat=2):
                u = SurjectionElement({k1: 1}, convention=convention)
                v = SurjectionElement({k2: 1}, convention=convention)
                sign = (-1) ** (u.degree * v.degree)
                for k in range(1, u.arity + 1):
                    with self.subTest(convention=convention, u=k1, v=k2, k=k):
                        self.assertEqual(
                            u.compose(v, k)(x), sign * v(u(x), k))

    def test_call_cubical(self):
        s = self.x
        y = Cubical.standard_element(3)
        ds_y = s.boundary()(y)
        d_sy = s(y).boundary()
        sdy = s(y.boundary())
        self.assertEqual(d_sy - ((-1) ** s.degree) * sdy, ds_y)

        y = Cubical.standard_element(3, 2)
        ds_y = s.boundary()(y, 2)
        d_sy = s(y, 2).boundary()
        sdy = s(y.boundary(), 2)
        self.assertEqual(d_sy - ((-1) ** s.degree) * sdy, ds_y)

    def test_call_coord(self):
        # the tensor factors are counted from 1
        for standard in (Simplicial, Cubical):
            c = standard.standard_element(2, 2)
            for convention in SurjectionElement.conventions:
                u = SurjectionElement({(1, 2, 1): 1}, convention=convention)
                for coord in (-1, 0, 3):
                    with self.subTest(standard=standard.__name__,
                                      convention=convention, coord=coord):
                        with self.assertRaisesRegex(TypeError, 'coord'):
                            u(c, coord)
                        self.assertEqual(u.zero()(c, coord), c.zero())

    def test_call_cubical_chain_map(self):
        # (du)(x) = d(u(x)) - (-1)^{|u|} u(dx)
        def check(u, x, coord=1):
            sign = (-1) ** u.degree
            self.assertEqual(
                u.boundary()(x, coord),
                u(x, coord).boundary() - sign * u(x.boundary(), coord))

        # largest dimension of the cubes over Z for each arity and degree;
        # over Z/3 only the interval is used
        cases = {(2, 0): 3, (2, 1): 3, (2, 2): 3, (2, 3): 3, (2, 4): 2,
                 (3, 0): 2, (3, 1): 2, (3, 2): 2, (3, 3): 1, (4, 1): 1}
        for convention in ('Berger-Fresse', 'McClure-Smith'):
            for torsion in (0, 3):
                for (arity, degree), n in cases.items():
                    for k in Surjection.basis(arity, degree):
                        u = SurjectionElement({k: 1}, torsion=torsion,
                                              convention=convention)
                        with self.subTest(convention=convention,
                                          torsion=torsion, surjection=k):
                            for m in range(1, (1 if torsion else n) + 1):
                                check(u, Cubical.standard_element(
                                    m, torsion=torsion))

            # on a factor other than the first
            x = CubicalElement({((2, 0), (2, 2), (1, 2)): 1})
            for k in ((1, 2, 1), (1, 2, 1, 3), (2, 1, 3, 1, 2)):
                u = SurjectionElement({k: 1}, convention=convention)
                for coord in (2, 3):
                    with self.subTest(convention=convention, surjection=k,
                                      coord=coord):
                        check(u, x, coord)

    def test_call_cubical_equivariance(self):
        # (sigma u)(x) = sigma u(x)
        x = Cubical.standard_element(2)
        for convention in ('Berger-Fresse', 'McClure-Smith'):
            for arity, degree in ((2, 1), (2, 2), (2, 3), (3, 1), (3, 2)):
                for k in Surjection.basis(arity, degree):
                    u = SurjectionElement({k: 1}, convention=convention)
                    ux = u(x)
                    if not ux:
                        continue
                    for p in permutations(range(1, arity + 1)):
                        sigma = SymmetricRingElement({p: 1})
                        with self.subTest(convention=convention,
                                          surjection=k, sigma=p):
                            self.assertEqual((sigma * u)(x), sigma * ux)

    def test_call_cubical_iterated_diagonal(self):
        # (1, 2, ..., r) acts as the (r-1)-fold Serre diagonal
        x = Cubical.standard_element(2)
        for convention in ('Berger-Fresse', 'McClure-Smith'):
            for r in (2, 3, 4):
                u = SurjectionElement({tuple(range(1, r + 1)): 1},
                                      convention=convention)
                self.assertEqual(u(x), x.iterated_diagonal(r - 1))

    def test_call_cubical_conventions(self):
        # the two actions differ by the parity of the number of pairs of
        # caesuras whose order by position and by value disagree
        x = Cubical.standard_element(2)
        for k in Surjection.basis(3, 2):
            values = [i for idx, i in enumerate(k) if i in k[idx + 1:]]
            inverted = sum(1 for i, j in combinations(values, 2) if i > j)
            bf = SurjectionElement({k: 1}, convention='Berger-Fresse')
            ms = SurjectionElement({k: 1}, convention='McClure-Smith')
            with self.subTest(surjection=k):
                self.assertEqual(bf(x), (-1) ** inverted * ms(x))

    def test_compose_bf(self):
        i = 3
        x = SurjectionElement({(3, 2, 1, 2, 1, 3): 1},
                              convention='Berger-Fresse')
        y = SurjectionElement({(3, 1, 2, 1, 4, 3): 1},
                              convention='Berger-Fresse')
        dx, dy = x.boundary(), y.boundary()
        dx_y, x_dy = dx.compose(y, i), x.compose(dy, i)
        xy = x.compose(y, i)
        d_xy = xy.boundary()
        self.assertEqual(d_xy - dx_y - (-1) ** (x.degree) * x_dy, x.zero())

    def test_compose_class(self):
        for y in (BarrattEccles.may_steenrod_map(2, 1),
                  SymmetricRingElement({(1, 2): 1}),
                  FreeModuleElement({(1, 2): 1}), FreeModuleElement()):
            with self.subTest(y=y):
                with self.assertRaisesRegex(TypeError, 'class'):
                    self.x.compose(y, 1)

    def test_compose_position(self):
        for convention in ('Berger-Fresse', 'McClure-Smith'):
            x = SurjectionElement({(1, 2, 1, 3): 1}, convention=convention)
            y = SurjectionElement({(1, 2, 1): 1}, convention=convention)
            for position in (-1, 0, 4, 1.5, '1', None):
                with self.subTest(convention=convention, position=position):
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
            # also if *other* has mixed arity, in any order
            u = SurjectionElement({(1, 2, 3, 4): 1}, convention=convention)
            v = SurjectionElement({(1, 2): 1}, convention=convention)
            mixed = v + SurjectionElement({(1,): 1}, convention=convention)
            for x in (u + v, v + u):
                with self.assertRaisesRegex(TypeError, 'between 1 and 2'):
                    x.compose(mixed, 3)

    def test_compose_mixed_arity(self):
        # bilinear, also if the elements are not homogeneous
        coefficients = {(1,): 2, (2, 1): -1, (1, 2, 1): 3, (2, 1, 2): 1,
                        (1, 3, 2, 1): 1, (2, 3, 1, 2, 1): -2}
        for convention, torsion in product(
                ('Berger-Fresse', 'McClure-Smith'), (None, 2, 5)):
            def element(data):
                return SurjectionElement(
                    data, torsion=torsion, convention=convention)

            y = element(coefficients)
            for x in (element({(1, 2, 1, 3): 1}),
                      element({(3, 1, 2, 1, 3): 1, (1, 2, 1): -2}),
                      element({(1, 2, 1): 1, (3, 1, 2, 1, 3): 2})):
                for position in (1, 2):
                    with self.subTest(x=x, position=position,
                                      convention=convention, torsion=torsion):
                        expected = x.zero()
                        for (k1, v1), (k2, v2) in product(
                                x.items(), y.items()):
                            expected += v1 * v2 * element({k1: 1}).compose(
                                element({k2: 1}), position)
                        self.assertEqual(x.compose(y, position), expected)
        # the sign depends on the convention
        for convention, sign in (('Berger-Fresse', 1), ('McClure-Smith', -1)):
            x = SurjectionElement({(2, 1, 2): 1}, convention=convention)
            y = x.create({(1,): 1, (1, 2, 1): 1})
            self.assertEqual(x.compose(y, 1), x.create(
                {(2, 1, 2): 1, (3, 1, 2, 1, 3): sign}))

    def test_suspension(self):
        def suspension(k):
            return SurjectionElement(
                {k: 1}, convention='Berger-Fresse').suspension()

        # the first values do not form a permutation
        self.assertFalse(suspension((1, 2, 1, 3)))
        # the last values miss the arity
        self.assertFalse(suspension((2, 1)))
        self.assertFalse(suspension((3, 2, 1, 2)))
        self.assertFalse(suspension((1, 3, 2, 1, 2)))
        # the last values miss a smaller value
        self.assertFalse(suspension((1, 2, 3, 2)))
        # nonzero values
        self.assertEqual(suspension((1, 2, 1)), {(2, 1): 1})
        self.assertEqual(suspension((2, 1, 2)), {(1, 2): -1})
        self.assertEqual(suspension((1, 3, 2, 1, 2, 3)), {(2, 1, 2, 3): -1})
        self.assertEqual(suspension((2, 3, 1, 3, 2)), {(1, 3, 2): 1})

    def test_suspension_mcclure_smith(self):
        def suspension(k):
            return SurjectionElement(
                {k: 1}, convention='McClure-Smith').suspension()

        self.assertFalse(suspension((1, 2, 1, 3)))
        self.assertFalse(suspension((2, 1)))
        self.assertFalse(suspension((1, 2, 3, 2)))
        self.assertEqual(suspension((1, 2, 1)), {(2, 1): 1})
        self.assertEqual(suspension((2, 1, 2)), {(1, 2): -1})
        self.assertEqual(suspension((1, 3, 2, 1, 2, 3)), {(2, 1, 2, 3): 1})
        self.assertEqual(suspension((2, 3, 1, 3, 2)), {(1, 3, 2): 1})

    def test_suspension_conventions(self):
        for arity, degree in ((1, 0), (2, 1), (2, 2), (2, 3), (3, 2), (3, 3),
                              (4, 3)):
            for k in Surjection.basis(arity, degree):
                x = SurjectionElement({k: 1}, convention='Berger-Fresse')
                with self.subTest(x=k):
                    self.assertEqual(to_mcclure_smith(x.suspension()),
                                     to_mcclure_smith(x).suspension())

    def test_suspension_torsion(self):
        data = {(1, 3, 2, 1, 2, 3): 1, (3, 1, 2, 1, 2, 3): 1,
                (2, 3, 1, 2, 3, 1): 2, (3, 2, 1, 2, 3, 1): 1,
                (2, 1, 3, 1, 2, 3): 1, (3, 1, 2, 3, 1, 2): 3}
        expected = {0: {(1, 2, 3, 1): 1, (3, 1, 2, 3): -1, (2, 3, 1, 2): 3},
                    2: {(1, 2, 3, 1): 1, (3, 1, 2, 3): 1, (2, 3, 1, 2): 1},
                    3: {(1, 2, 3, 1): 1, (3, 1, 2, 3): 2}}
        for torsion, value in expected.items():
            x = SurjectionElement(data, torsion=torsion,
                                  convention='Berger-Fresse')
            with self.subTest(torsion=torsion):
                self.assertEqual(x.suspension(), value)
                self.assertEqual(x.suspension().torsion, x.torsion)

    def test_suspension_chain_map(self):
        for arity, degree in product(range(2, 5), range(1, 5)):
            sign = (-1) ** (arity - 1)
            for k, convention in product(Surjection.basis(arity, degree),
                                         SurjectionElement.conventions):
                x = SurjectionElement({k: 1}, convention=convention)
                with self.subTest(x=k, convention=convention):
                    self.assertEqual(x.boundary().suspension(),
                                     sign * x.suspension().boundary())

    def test_suspension_equivariance(self):
        for arity, degree in ((2, 0), (2, 1), (2, 2), (3, 1), (3, 2), (3, 3)):
            for k, convention in product(Surjection.basis(arity, degree),
                                         SurjectionElement.conventions):
                x = SurjectionElement({k: 1}, convention=convention)
                for p in permutations(range(1, arity + 1)):
                    rho = SymmetricRingElement({p: 1})
                    sign = SymmetricGroupElement(p).sign
                    sx = x.suspension()
                    expected = sign * (rho * sx) if sx else sx
                    with self.subTest(x=k, convention=convention,
                                      permutation=p):
                        self.assertEqual((rho * x).suspension(), expected)

    def test_suspension_compose(self):
        # x o_i y is sent to (-1)^((s-1)(|x|+i-1)) times the composition of
        # the images, where s is the arity of y
        nonzero_signs = set()
        for (r, dx), (s, dy) in product(((2, 1), (2, 2), (3, 2)), repeat=2):
            for k1, k2, convention in product(Surjection.basis(r, dx),
                                              Surjection.basis(s, dy),
                                              SurjectionElement.conventions):
                x = SurjectionElement({k1: 1}, convention=convention)
                y = SurjectionElement({k2: 1}, convention=convention)
                sx, sy = x.suspension(), y.suspension()
                for i in range(1, r + 1):
                    sign = (-1) ** ((s - 1) * (dx + i - 1))
                    expected = x.zero()
                    if sx and sy:
                        expected = sign * sx.compose(sy, i)
                    if expected:
                        nonzero_signs.add((convention, sign))
                    with self.subTest(x=k1, y=k2, position=i,
                                      convention=convention):
                        self.assertEqual(
                            x.compose(y, i).suspension(), expected)
        self.assertEqual(nonzero_signs, set(
            product(SurjectionElement.conventions, (1, -1))))


class TestSurjectionTensorElement(unittest.TestCase):

    @staticmethod
    def elements(*bounds):
        """All basis elements, in both conventions, for each given pair of an
        arity and a maximal degree."""
        for convention in SurjectionElement.conventions:
            for arity, top in bounds:
                for degree in range(top + 1):
                    for k in Surjection.basis(arity, degree):
                        yield SurjectionElement({k: 1}, convention=convention)

    @staticmethod
    def cuts(arity):
        """All values of position and arity for the given total arity."""
        for s in range(1, arity + 1):
            for i in range(1, arity - s + 2):
                yield i, s

    @staticmethod
    def act(permutation, x, coord):
        """Action of a permutation on a tensor factor of *x*."""
        answer = x.zero()
        permutation = SymmetricRingElement({permutation: 1})
        for k, v in x.items():
            acted = permutation * SurjectionElement(
                {k[coord - 1]: v}, convention=x.convention)
            for new_k, new_v in acted.items():
                answer += x.create(
                    {k[:coord - 1] + (new_k,) + k[coord:]: new_v})
        return answer

    def test_attributes(self):
        x = SurjectionTensorElement({((1, 2, 1), (2, 1, 3)): 1})
        self.assertEqual(x.convention, SurjectionElement.default_convention)
        self.assertEqual(x.arities, (2, 3))
        self.assertEqual(x.degree, 1)
        self.assertIsNone(x.zero().arities)
        self.assertIsNone(x.zero().degree)
        self.assertIsNone((x + x.create({((1,), (1,)): 1})).arities)
        self.assertIsNone((x + x.create({((1, 2), (1, 2)): 1})).degree)
        self.assertEqual(str(x - x.create({((1,), (1, 2)): 2})),
                         '((1,2,1),(2,1,3)) - 2((1,),(1,2))')
        # degenerate factors
        for k in (((1, 2), (1, 1)), ((1, 3), (1,)), ((1,), (2, 1, 1))):
            self.assertFalse(x.create({k: 1}))

        y = SurjectionTensorElement(x, convention='McClure-Smith')
        self.assertNotEqual(x, y)
        self.assertEqual(dict(x), dict(y))
        self.assertEqual(copy.deepcopy(y), y)
        self.assertEqual(pickle.loads(pickle.dumps(y)), y)
        self.assertEqual(y.create().convention, 'McClure-Smith')
        for operation in (operator.add, operator.sub,
                          operator.iadd, operator.isub):
            with self.assertRaises(TypeError):
                operation(x.copy(), y)
        with self.assertRaises(ValueError):
            SurjectionTensorElement(convention='unknown')

    def test_boundary(self):
        for convention in SurjectionElement.conventions:
            x = SurjectionTensorElement(
                {((1, 2, 1, 3, 1), (2, 1, 2), (1, 2, 1, 2)): 1},
                convention=convention)
            self.assertTrue(x.boundary())
            self.assertFalse(x.boundary().boundary())

    def test_cocompose_values(self):
        def tensor(x, convention):
            return SurjectionTensorElement(x, convention=convention)

        # the third and fourth are Example A.8 in [BCN]
        same = (
            ((2, 1, 3), 2, {((2, 1), (1, 2)): 1}),
            ((2, 1, 3, 2), 2,
             {((2, 1), (1, 2, 1)): 1, ((2, 1, 2), (2, 1)): 1}),
            ((1, 2, 3, 1, 2, 3), 2, {((1, 2, 1), (1, 2, 1, 2)): 1}),
            ((1, 2, 1, 3, 1, 2, 3), 2,
             {((1, 2, 1, 2, 1), (2, 1, 2)): 1,
              ((1, 2, 1, 2, 1, 2), (1, 2)): 1}))
        for k, position, expected in same:
            for convention in SurjectionElement.conventions:
                x = SurjectionElement({k: 1}, convention=convention)
                self.assertEqual(x.cocompose(position, 2),
                                 tensor(expected, convention))

        different = (
            ((2, 3, 1, 2, 1), ((1, 2), (2, 1, 2, 1)),
             ((1, 2, 1), (1, 2, 1)), (1, 1), (1, -1)),
            ((3, 1, 3, 2, 1), ((2, 1, 2), (1, 2, 1)),
             ((2, 1, 2, 1), (2, 1)), (1, 1), (-1, 1)))
        for k, k1, k2, *signs in different:
            for convention, (v1, v2) in zip(
                    ('Berger-Fresse', 'McClure-Smith'), signs):
                x = SurjectionElement({k: 1}, convention=convention)
                self.assertEqual(x.cocompose(1, 2),
                                 tensor({k1: v1, k2: v2}, convention))

    def test_cocompose_not_dual_to_compose(self):
        x = SurjectionElement({(2, 1, 3): 1})
        self.assertEqual(x.cocompose(2, 2), {((2, 1), (1, 2)): 1})
        for k1, k2 in product(permutations((1, 2)), repeat=2):
            composition = x.create({k1: 1}).compose(x.create({k2: 1}), 2)
            self.assertNotIn((2, 1, 3), composition)

    def test_cocompose_conventions(self):
        """The isomorphism between conventions preserves cocompositions."""
        for x in self.elements((2, 4), (3, 3), (4, 2)):
            if x.convention != 'Berger-Fresse':
                continue
            for i, s in self.cuts(x.arity):
                expected = SurjectionTensorElement(convention='McClure-Smith')
                for (k1, k2), v in x.cocompose(i, s).items():
                    (y1, v1), = to_mcclure_smith(x.create({k1: 1})).items()
                    (y2, v2), = to_mcclure_smith(x.create({k2: 1})).items()
                    expected += expected.create({(y1, y2): v * v1 * v2})
                self.assertEqual(
                    to_mcclure_smith(x).cocompose(i, s), expected)

    def test_cocompose_chain_map(self):
        for x in self.elements((2, 4), (3, 3), (4, 2)):
            for i, s in self.cuts(x.arity):
                self.assertEqual(x.boundary().cocompose(i, s),
                                 x.cocompose(i, s).boundary(), msg=(x, i, s))

    def test_cocompose_counit(self):
        for x in self.elements((1, 0), (2, 4), (3, 3), (4, 2)):
            (k, _), = x.items()
            self.assertEqual(x.cocompose(1, x.arity), {((1,), k): 1})
            for i in range(1, x.arity + 1):
                self.assertEqual(x.cocompose(i, 1), {(k, (1,)): 1})

    def test_cocompose_coassociativity(self):
        def swap(x):
            """Transposition of the last two of three factors."""
            answer = x.zero()
            for (k1, k2, k3), v in x.items():
                sign_exp = (len(k2) - max(k2)) * (len(k3) - max(k3))
                answer += x.create({(k1, k3, k2): (-1) ** sign_exp * v})
            return answer

        for x in self.elements((2, 3), (3, 3), (4, 1)):
            for i, s in self.cuts(x.arity):
                y = x.cocompose(i, s)
                # nested blocks
                for j, t in self.cuts(s):
                    self.assertEqual(
                        y.cocompose(j, t, coord=2),
                        x.cocompose(i + j - 1, t).cocompose(i, s - t + 1),
                        msg=(x, i, s, j, t))
                # disjoint blocks, the second one after the first
                for j, t in self.cuts(x.arity):
                    if j >= i + s:
                        self.assertEqual(
                            swap(y.cocompose(j - s + 1, t)),
                            x.cocompose(j, t).cocompose(i, s),
                            msg=(x, i, s, j, t))

    def test_cocompose_equivariance(self):
        for x in self.elements((2, 3), (3, 2), (4, 1)):
            for i, s in self.cuts(x.arity):
                r = x.arity - s + 1
                y = x.cocompose(i, s)
                # permutations of the block
                for p in permutations(range(1, s + 1)):
                    rho = SymmetricRingElement({
                        tuple(range(1, i)) + tuple(j + i - 1 for j in p)
                        + tuple(range(i + s, x.arity + 1)): 1})
                    self.assertEqual((rho * x).cocompose(i, s),
                                     self.act(p, y, 2), msg=(x, i, s, p))
                # permutations of the inputs, with the block as one of them
                for p in permutations(range(1, r + 1)):
                    image = p[i - 1]
                    rho = []
                    for j in p:
                        if j == image:
                            rho += range(image, image + s)
                        else:
                            rho.append(j if j < image else j + s - 1)
                    rho = SymmetricRingElement({tuple(rho): 1})
                    self.assertEqual((rho * x).cocompose(image, s),
                                     self.act(p, y, 1), msg=(x, i, s, p))

    def test_cocompose_linear(self):
        data = {(2, 3, 1, 2, 1): 4, (3, 1, 3, 2, 1): -5, (1, 2, 3, 1, 2): 3,
                (1, 2, 1, 3): 2}
        for convention in SurjectionElement.conventions:
            x = SurjectionElement(data, convention=convention)
            for i, s in self.cuts(3):
                y = x.cocompose(i, s)
                expected = y.zero()
                for k, v in data.items():
                    expected += v * x.create({k: 1}).cocompose(i, s)
                self.assertEqual(y, expected)
                for torsion in (2, 3, 4):
                    z = SurjectionElement(
                        data, torsion=torsion, convention=convention)
                    self.assertEqual(z.cocompose(i, s),
                                     y.copy().set_torsion(torsion))

    def test_cocompose_errors(self):
        x = SurjectionElement({(1, 2, 3): 1})
        for i, s in ((0, 1), (4, 1), (3, 2), (0, 3), (2, 3),
                     (1, 0), (1, 4), (1, -1)):
            with self.assertRaises(TypeError):
                x.cocompose(i, s)
            self.assertEqual(x.zero().cocompose(i, s),
                             SurjectionTensorElement())
        # each basis element is checked
        with self.assertRaises(TypeError):
            (x + x.create({(1, 2): 1})).cocompose(2, 2)
        for coord in (-1, 0, 3):
            with self.assertRaises(TypeError):
                x.cocompose(1, 2).cocompose(1, 1, coord=coord)


class TestSurjection(unittest.TestCase):
    def test_deprecated_aliases(self):
        with self.assertWarns(DeprecationWarning):
            old_map = Surjection.may_steenrod_structure(
                3, 2, torsion=3, convention='Berger-Fresse')
        self.assertEqual(
            old_map,
            Surjection.may_steenrod_map(
                3, 2, torsion=3, convention='Berger-Fresse'),
        )

        with self.assertWarns(DeprecationWarning):
            old_operation = Surjection.steenrod_operation(
                3, 2, 3, convention='Berger-Fresse')
        self.assertEqual(
            old_operation,
            Surjection.steenrod_operation_representative(
                3, 2, 3, convention='Berger-Fresse'),
        )

    def test_may_steenrod_map(self):
        arity = 6
        t = SymmetricRing.transposition_element(arity)
        x = Surjection.may_steenrod_map(arity, 3).boundary()
        y = t * Surjection.may_steenrod_map(arity, 2)
        self.assertEqual(x, y)

        arity = 5
        n = SymmetricRing.norm_element(arity, torsion=7)
        x = Surjection.may_steenrod_map(arity, 4, torsion=7).boundary()
        y = n * Surjection.may_steenrod_map(arity, 3, torsion=7)
        self.assertEqual(x, y)

        t = SymmetricRing.transposition_element(arity)
        x = Surjection.may_steenrod_map(
            arity, 3, convention='McClure-Smith').boundary()
        y = t * Surjection.may_steenrod_map(
            arity, 2, convention='McClure-Smith')
        self.assertEqual(x, y)

        self.assertEqual(Surjection.may_steenrod_map(2, 1, torsion=0).torsion,
                         0)
        self.assertFalse(Surjection.may_steenrod_map(2, 1, torsion=1))
        self.assertEqual(Surjection.may_steenrod_map(2, 1, torsion=-5),
                         Surjection.may_steenrod_map(2, 1, torsion=5))
        with self.assertRaises(TypeError):
            Surjection.may_steenrod_map(2, 1, torsion=False)

    def test_may_steenrod_map_negative_degree(self):
        for degree in (-1, -2):
            x = Surjection.may_steenrod_map(
                3, degree, torsion=3, convention='McClure-Smith')
            self.assertEqual(x, SurjectionElement(
                torsion=3, convention='McClure-Smith'))
            self.assertEqual(vars(x),
                             {'torsion': 3, 'convention': 'McClure-Smith'})

    def test_steenrod_operation_representative(self):
        for convention in SurjectionElement.conventions:
            x = Surjection.steenrod_operation_representative(
                3, 2, 3, convention=convention)
            y = SurjectionElement({
                (1, 2, 3, 1, 2): 2,
                (1, 3, 1, 2, 3): 2,
                (1, 2, 3, 2, 3): 2,
            }, torsion=3, convention=convention)
            self.assertEqual(x, y)

        x = Surjection.steenrod_operation_representative(
            2, 3, 2, convention='Berger-Fresse')
        self.assertEqual(x.convention, 'Berger-Fresse')

        self.assertEqual(
            Surjection.steenrod_operation_representative(2, 0, 1),
            SurjectionElement(torsion=2),
        )
        with self.assertRaises(TypeError):
            Surjection.steenrod_operation_representative(2, 0, 0,
                                                         bockstein=True)
        with self.assertRaises(TypeError):
            Surjection.steenrod_operation_representative(2, 0, 0,
                                                         bockstein=1)

    def test_steenrod_operation_representative_table_reduction(self):
        # in the default convention it is the table reduction of the
        # representative in the Barratt-Eccles operad
        cases = [(2, s, 0, False) for s in range(-1, 5)]
        cases += [(3, s, q, bockstein) for s, q, bockstein
                  in product((0, 1), (-1, 0, 1), (False, True))]
        cases += [(5, 0, -1, False), (5, 0, -1, True)]
        for case in cases:
            with self.subTest(case=case):
                x = Surjection.steenrod_operation_representative(*case)
                y = BarrattEccles.steenrod_operation_representative(*case)
                self.assertEqual(x, y.table_reduction())

    def test_default_convention(self):
        # all methods have the same default
        methods = {
            'may_steenrod_map':
            lambda **kw: Surjection.may_steenrod_map(3, 3, torsion=3, **kw),
            'may_steenrod_map, zero':
            lambda **kw: Surjection.may_steenrod_map(3, -1, torsion=3, **kw),
            'steenrod_operation_representative':
            lambda **kw: Surjection.steenrod_operation_representative(
                3, 1, 0, bockstein=True, **kw),
            'steenrod_operation_representative, zero':
            lambda **kw: Surjection.steenrod_operation_representative(
                3, 0, 1, **kw),
            'cartan_homotopy':
            lambda **kw: Surjection.cartan_homotopy(2, arity=3, **kw),
            'adem_homotopy':
            lambda **kw: Surjection.adem_homotopy(1, 0, **kw),
            'adem_coboundary':
            lambda **kw: Surjection.adem_coboundary(1, 0, **kw),
        }
        self.assertEqual(SurjectionElement.default_convention,
                         'Berger-Fresse')
        for (name, method), convention in product(
                methods.items(), SurjectionElement.conventions):
            with self.subTest(method=name, convention=convention):
                with mock.patch.object(
                        SurjectionElement, 'default_convention', convention):
                    x = method()
                self.assertEqual(x.convention, convention)
                self.assertEqual(x, method(convention=convention))

    def test_cartan_homotopy(self):
        expected_0 = SurjectionElement({
            (1, 3, 2, 3, 4): 1,
        }, torsion=2, convention='Berger-Fresse')
        self.assertEqual(Surjection.cartan_homotopy(0), expected_0)

        for convention in ('Berger-Fresse', 'McClure-Smith'):
            for i in range(4):
                answer = Surjection.cartan_homotopy(i, convention=convention)
                expected = BarrattEccles.cartan_homotopy(i).table_reduction()
                expected.convention = convention
                self.assertEqual(answer, expected)
                self.assertEqual(answer.convention, convention)

        with self.assertRaises(TypeError):
            Surjection.cartan_homotopy(1.0)
        with self.assertRaises(TypeError):
            Surjection.cartan_homotopy(True)
        with self.assertRaises(ValueError):
            Surjection.cartan_homotopy(-1)
        with self.assertRaises(ValueError):
            Surjection.cartan_homotopy(0, convention='unknown')

        odd = Surjection.cartan_homotopy(
            2, convention='Berger-Fresse', arity=3)
        self.assertEqual(
            odd,
            BarrattEccles.cartan_homotopy(
                2, arity=3).table_reduction(),
        )
        self.assertEqual(odd.torsion, 3)
        self.assertEqual(odd.arity, 6)
        self.assertEqual(odd.degree, 3)

        for i in range(3):
            with self.subTest(i=i):
                expected = to_mcclure_smith(Surjection.cartan_homotopy(
                    i, convention='Berger-Fresse', arity=3))
                self.assertEqual(
                    Surjection.cartan_homotopy(
                        i, convention='McClure-Smith', arity=3), expected)

    def test_may_steenrod_map_conventions(self):
        for arity, degree in product(range(2, 5), range(4)):
            x = Surjection.may_steenrod_map(
                arity, degree, torsion=0, convention='Berger-Fresse')
            y = Surjection.may_steenrod_map(
                arity, degree, torsion=0, convention='McClure-Smith')
            with self.subTest(arity=arity, degree=degree):
                self.assertEqual(to_mcclure_smith(x), y)

    def test_odd_cartan_relation(self):
        # the Cartan relation for p = 3 in the surjection operad, using its
        # compositions, action and May-Steenrod map in each convention
        def act(permutation, element):
            return SymmetricRingElement({permutation: 1}, torsion=3) * element

        rotation, block_rotation = (2, 3, 1), (2, 3, 1, 5, 6, 4)
        tau = (1, 4, 2, 5, 3, 6)
        for convention in SurjectionElement.conventions:
            def psi(i):
                return Surjection.may_steenrod_map(
                    3, i, torsion=3, convention=convention)

            def zeta(i):
                return Surjection.cartan_homotopy(
                    i, convention=convention, arity=3)

            def times(left, right):
                return cup.compose(left, 1).compose(right, 4)

            def interleaved(i):
                answer = psi(i)
                for position in (1, 3, 5):
                    answer = answer.compose(cup, position)
                return act(tau, answer)

            cup = SurjectionElement(
                {(1, 2): 1}, torsion=3, convention=convention)
            r1 = SymmetricGroupElement(rotation)
            diagonal = {
                0: times(psi(0), psi(0)),
                1: times(psi(0), psi(1)) + times(psi(1), act(r1, psi(0))),
                2: times(psi(0), psi(2)) + times(psi(2), psi(0))
                + times(psi(1), act(r1, psi(1)))
                + times(psi(1), act(r1 ** 2, psi(1)))
                + times(act(r1, psi(1)), act(r1 ** 2, psi(1))),
            }
            rho = SymmetricGroupElement(block_rotation)
            correction = {
                0: zeta(0).zero(),
                1: act(rho, zeta(0)) - zeta(0),
                2: zeta(1) + act(rho, zeta(1)) + act(rho ** 2, zeta(1)),
            }
            for i in range(3):
                with self.subTest(convention=convention, i=i):
                    self.assertEqual(
                        zeta(i).boundary() + correction[i],
                        diagonal[i] - interleaved(i))

    def test_adem_homotopy(self):
        expected = SurjectionElement({
            (1, 2, 3, 2, 4, 2): 1,
            (1, 3, 4, 1, 4, 2): 1,
        }, torsion=2, convention='Berger-Fresse')
        self.assertEqual(Surjection.adem_homotopy(1, 0), expected)

        for convention in ('Berger-Fresse', 'McClure-Smith'):
            for q, p in ((1, 0), (2, 1)):
                answer = Surjection.adem_homotopy(
                    q, p, convention=convention)
                expected = BarrattEccles.adem_homotopy(q, p).table_reduction()
                expected.convention = convention
                self.assertEqual(answer, expected)
                self.assertEqual(answer.convention, convention)

        with self.assertRaises(TypeError):
            Surjection.adem_homotopy(1.0, 0)
        with self.assertRaises(TypeError):
            Surjection.adem_homotopy(True, 0)
        with self.assertRaises(ValueError):
            Surjection.adem_homotopy(0, 0)
        with self.assertRaises(ValueError):
            Surjection.adem_homotopy(1, -1)
        with self.assertRaises(ValueError):
            Surjection.adem_homotopy(1, 0, convention='unknown')

    def test_adem_coboundary(self):
        expected = SurjectionElement({
            (1, 2, 3, 2, 4, 2): 1,
            (1, 3, 4, 1, 4, 2): 1,
            (1, 3, 4, 3, 1, 2): 1,
            (1, 2, 3, 4, 3, 2): 1,
        }, torsion=2, convention='Berger-Fresse')
        self.assertEqual(Surjection.adem_coboundary(1, 0), expected)

        for convention in ('Berger-Fresse', 'McClure-Smith'):
            for q, p in ((1, 0), (2, 1)):
                answer = Surjection.adem_coboundary(
                    q, p, convention=convention)
                expected = BarrattEccles.adem_coboundary(
                    q, p).table_reduction()
                expected.convention = convention
                self.assertEqual(answer, expected)
                self.assertEqual(answer.convention, convention)

        with self.assertRaises(TypeError):
            Surjection.adem_coboundary(1.0, 0)
        with self.assertRaises(TypeError):
            Surjection.adem_coboundary(True, 0)
        with self.assertRaises(ValueError):
            Surjection.adem_coboundary(0, 0)
        with self.assertRaises(ValueError):
            Surjection.adem_coboundary(1, -1)
        with self.assertRaises(ValueError):
            Surjection.adem_coboundary(1, 0, convention='unknown')

    def test_adem_coboundary_identity(self):
        r"""The complete element has the boundary asserted in [BMM].

        The equality is in coinvariants because evaluation on
        alpha^{otimes 4} is invariant under the Sigma_4 action.
        """

        def theta(degree):
            return Surjection.may_steenrod_map(
                2, degree, torsion=2, convention='Berger-Fresse')

        def symmetric_adem_term(outer_index, inner_index):
            answer = SurjectionElement(
                torsion=2, convention='Berger-Fresse')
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

        for q, p in ((1, 0), (2, 1), (3, 1)):
            coboundary = Surjection.adem_coboundary(
                q, p, convention='Berger-Fresse')
            residual = coboundary.boundary()
            residual += symmetric_adem_term(q, p)
            residual += symmetric_adem_term(p, q)
            self.assertFalse(residual.orbit(), msg=(q, p))


if __name__ == '__main__':
    unittest.main()
