import copy
import operator
import pickle
import unittest
from collections import Counter
from itertools import product
from unittest import mock

from comch.barratt_eccles import BarrattEccles, BarrattEcclesElement
from comch.cubical import CubicalElement
from comch.free_module import FreeModuleElement
from comch.simplicial import SimplicialElement
from comch.steenrod import Steenrod
from comch.surjection import Surjection, SurjectionElement
from comch.symmetric import SymmetricRingElement


class TestModule(unittest.TestCase):

    def setUp(self):
        self.x = FreeModuleElement({'a': 3, 'b': 1})
        self.y = FreeModuleElement({'a': 2, 'b': -1})

    def test_hash(self):
        a = {self.x, self.x}
        b = {self.x}
        self.assertEqual(a, b)

    def test_eq(self):
        # the torsion and the convention are part of the value
        def check(x, y, equal):
            self.assertIs(x == y, equal)
            self.assertIs(y == x, equal)
            self.assertIs(x != y, not equal)
            self.assertIs(y != x, not equal)
            if equal:
                self.assertEqual(hash(x), hash(y))
                self.assertEqual(len({x, y}), 1)

        for cls, data in ((FreeModuleElement, {'a': 1}),
                          (SymmetricRingElement, {(2, 1): 1}),
                          (BarrattEcclesElement, {((1, 2), (2, 1)): 1}),
                          (SurjectionElement, {(1, 2, 1): 1}),
                          (SimplicialElement, {((0, 1),): 1}),
                          (CubicalElement, {((2,),): 1})):
            for d in (data, {}):
                for m, n in ((0, 0), (0, 2), (2, 3), (3, 3), (3, -3)):
                    with self.subTest(cls=cls.__name__, data=d, torsions=(m, n)):
                        check(cls(d, torsion=m), cls(d, torsion=n),
                              m == abs(n))
            x = cls(data, torsion=3)
            check(x, x.zero(), False)
            check(x, 2 * x, False)
            self.assertEqual(x, data)
            self.assertEqual(data, x)
            self.assertNotEqual(x, 0)

        for d in ({(1, 2): 1}, {}):
            bf, ms = (SurjectionElement(d, convention=convention)
                      for convention in ('Berger-Fresse', 'McClure-Smith'))
            check(bf, ms, False)
            check(bf, bf.copy(), True)
            check(ms, ms.copy(), True)

    def test_eq_mixed_classes(self):
        # elements of different classes are different, also if both are zero
        # or one class is a subclass of the other
        class Subclass(SurjectionElement):
            pass

        classes = (FreeModuleElement, SymmetricRingElement, SurjectionElement,
                   Subclass)
        for d in ({(1, 2): 1}, {}):
            for a, b in product(classes, repeat=2):
                with self.subTest(a=a.__name__, b=b.__name__, data=d):
                    x, y = a(d, torsion=3), b(d, torsion=3)
                    self.assertIs(x == y, a is b)
                    self.assertIs(x != y, a is not b)
                    self.assertEqual(len({x, y}), 1 if a is b else 2)

    def test_add(self):
        self.assertEqual(self.x + self.y, FreeModuleElement({'a': 5}))

    def test_sub(self):
        self.assertEqual(self.x - self.y, FreeModuleElement({'a': 1, 'b': 2}))

    def test_mixed_classes(self):
        # sums are only defined between elements of the same class, also if
        # one of them is zero or a plain free module element
        class Subclass(SurjectionElement):
            pass

        data = {
            FreeModuleElement: {'a': 1},
            SymmetricRingElement: {(2, 1): 1},
            BarrattEcclesElement: {((1, 2), (2, 1)): 1},
            SurjectionElement: {(1, 2, 1): 1},
            Subclass: {(1, 2, 1): 1},
            SimplicialElement: {((0, 1),): 1},
            CubicalElement: {((2, 0),): 1},
        }
        operations = (operator.add, operator.sub, operator.iadd,
                      operator.isub)
        for (a, d), (b, e) in product(data.items(), repeat=2):
            for d, e in product((d, {}), (e, {})):
                for operation in operations:
                    x, y = a(d, torsion=3), b(e, torsion=3)
                    with self.subTest(x=a.__name__, y=b.__name__,
                                      data=(d, e), operation=operation):
                        if a is b:
                            self.assertIs(type(operation(x, y)), a)
                        else:
                            with self.assertRaisesRegex(TypeError, 'class'):
                                operation(x, y)
                            self.assertEqual(x, d)
                            self.assertEqual(y, e)

        # nor with objects that are not elements
        for y in (0, 1, {'a': 1}, Counter({'a': 1}), None):
            for operation in operations:
                with self.subTest(y=y, operation=operation):
                    with self.assertRaisesRegex(TypeError, 'class'):
                        operation(self.x, y)

    def test_subclass(self):
        # these operations on elements of a subclass return elements of it,
        # which can then be added to the original. The product s * x of a
        # permutation s and an element x of a subclass of
        # SymmetricRingElement does not: it is a SymmetricRingElement
        ring = {'mul': lambda x: x * x, 'pow 0': lambda x: x ** 0,
                'pow 2': lambda x: x ** 2}
        operad = {'boundary': lambda x: x.boundary(),
                  'suspension': lambda x: x.suspension(),
                  'action': lambda x: SymmetricRingElement(
                      {(2, 1): 1}, torsion=3) * x,
                  'orbit': lambda x: x.orbit(),
                  'sign orbit': lambda x: x.orbit('sign')}
        cases = ((SymmetricRingElement, {(2, 1): 1, (1, 2): 1}, ring),
                 (BarrattEcclesElement, {((2, 1), (1, 2)): 1}, operad),
                 (SurjectionElement, {(2, 1, 2): 1}, operad))
        for cls, data, operations in cases:
            subclass = type('Subclass', (cls,), {})
            x, y = cls(data, torsion=3), subclass(data, torsion=3)
            for name, operation in {
                    **operations, 'compose': lambda x: x.compose(x, 1),
                    'compose 0': lambda x: x.compose(x.zero(), 1)}.items():
                with self.subTest(cls=cls.__name__, operation=name):
                    value = operation(y)
                    self.assertIs(type(value), subclass)
                    self.assertEqual(dict(value), dict(operation(x)))
                    self.assertEqual(vars(value), vars(y))
                    self.assertIs(type(value + y), subclass)

    def test_rmul(self):
        self.c = 3
        self.assertEqual(3 * self.x, FreeModuleElement({'a': 9, 'b': 3}))

    def test_truediv(self):
        self.c = 3
        z = FreeModuleElement({'a': 1, 'b': 2}, torsion=5)
        self.assertEqual(z / 3, FreeModuleElement({'a': 2, 'b': 4}, torsion=5))

    def test_neg(self):
        self.assertEqual(- self.x, FreeModuleElement({'a': -3, 'b': -1}))

    def test_pos(self):
        # unary plus is the identity, also on negative coefficients
        for torsion in (0, 5):
            for x in (
                    FreeModuleElement({'a': 3, 'b': -1}, torsion=torsion),
                    FreeModuleElement(torsion=torsion),
                    SurjectionElement({(1, 2, 1): -1, (2, 1, 2): 1},
                                      torsion=torsion,
                                      convention='McClure-Smith')):
                with self.subTest(x=x, torsion=torsion):
                    y = +x
                    self.assertIs(type(y), type(x))
                    self.assertEqual(dict(y), dict(x))
                    self.assertEqual(vars(y), vars(x))
                    self.assertIsNot(y, x)
                    self.assertEqual(y, -(-x))

    def test_set_operators(self):
        # the operators | and & of Counter are not defined in a free module
        surjection = SurjectionElement({(1, 2, 1): -1})
        for x, y in ((self.x, self.y), (self.y, self.x),
                     (self.x, dict(self.y)), (dict(self.x), self.y),
                     (Counter(self.x), self.y), (self.x, Counter(self.y)),
                     (surjection, surjection), (self.x, surjection)):
            names = ['or_', 'and_']
            if isinstance(x, FreeModuleElement):
                names += ['ior', 'iand']
            for name in names:
                with self.subTest(x=x, y=y, operator=name):
                    with self.assertRaisesRegex(TypeError, 'not defined'):
                        getattr(operator, name)(x, y)

    def test_iadd(self):
        self.x += self.y
        self.assertEqual(self.x, FreeModuleElement({'a': 5}))

    def test_isub(self):
        self.x -= self.y
        self.assertEqual(self.x, FreeModuleElement({'a': 1, 'b': 2}))

    def test_torsion(self):
        class ElementWithDefaultTorsion(FreeModuleElement):
            default_torsion = -5

        self.assertEqual(
            FreeModuleElement({'a': 1}, torsion=0),
            FreeModuleElement({'a': 1}),
        )
        self.assertEqual(ElementWithDefaultTorsion().torsion, 5)
        self.assertEqual(FreeModuleElement({'a': 1}, torsion=1),
                         FreeModuleElement(torsion=1))
        self.assertEqual(
            FreeModuleElement({'a': -1}, torsion=-5),
            FreeModuleElement({'a': 4}, torsion=5),
        )
        self.assertEqual(FreeModuleElement(torsion=-5).torsion, 5)

        x = FreeModuleElement({'a': 1})
        self.assertEqual(x.set_torsion(1), FreeModuleElement(torsion=1))
        self.assertEqual(FreeModuleElement({'a': -1}).set_torsion(-5),
                         FreeModuleElement({'a': 4}, torsion=5))

        for torsion in ('free', 1.5, True):
            with self.subTest(torsion=torsion):
                with self.assertRaises(TypeError):
                    FreeModuleElement({'a': 1}, torsion=torsion)
                with self.assertRaises(TypeError):
                    FreeModuleElement({'a': 1}).set_torsion(torsion)

    def test_default_torsion(self):
        # the default torsion only affects elements created without a torsion
        ring = SymmetricRingElement({(2, 1): 6}, torsion=0)
        elements = [
            FreeModuleElement({'a': 6}, torsion=0),
            ring,
            BarrattEcclesElement({((1, 2), (2, 1)): 6}, torsion=0),
            SurjectionElement({(1, 2, 1): 6}, torsion=0),
            SimplicialElement({((0, 1), (1, 2)): 6}, torsion=0),
            CubicalElement({((2, 0), (1, 2)): 6}, torsion=0),
        ]
        operations = {
            'copy': lambda x: x.copy(),
            'pickle': lambda x: pickle.loads(pickle.dumps(x)),
            'one': lambda x: 1 * x,
            'neg': lambda x: -x,
            'add': lambda x: x + x,
            'sub': lambda x: x - 2 * x,
            'boundary': lambda x: x.boundary()
            if hasattr(x, 'boundary') else x,
            'action': lambda x: ring * x
            if hasattr(x, 'arity') else x,
        }
        representatives = {
            'may_steenrod_map (Barratt-Eccles)':
            lambda torsion: BarrattEccles.may_steenrod_map(
                3, 3, torsion=torsion),
            'may_steenrod_map (surjection)':
            lambda torsion: Surjection.may_steenrod_map(
                3, 3, torsion=torsion, convention='McClure-Smith'),
            'chain_operations': lambda torsion: Steenrod.chain_operations(
                3, 0, -3, bockstein=True),
        }

        def values():
            answer = {}
            for x in elements:
                for name, operation in operations.items():
                    y = operation(x)
                    answer[type(x).__name__, name] = dict(y), y.torsion
            for name, representative in representatives.items():
                for torsion in (0, 3, 4):
                    y = representative(torsion)
                    answer[name, torsion] = dict(y), y.torsion
            return answer

        expected = values()
        for default in (2, 3, 1):
            with mock.patch.object(
                    FreeModuleElement, 'default_torsion', default):
                for key, value in values().items():
                    with self.subTest(default=default, key=key):
                        self.assertEqual(value, expected[key])
                # without a torsion the default is used
                for element in (BarrattEccles.may_steenrod_map(2, 1),
                                Surjection.may_steenrod_map(2, 1)):
                    self.assertEqual(element.torsion, default)
                self.assertEqual(Surjection.basis(2, 1),
                                 [(1, 2, 1), (2, 1, 2)])

    def test_torsion_one_subclasses(self):
        for torsion in (-1, 1):
            elements = [
                SymmetricRingElement({(1, 2): 1}, torsion=torsion),
                BarrattEcclesElement({((1, 2),): 1}, torsion=torsion),
                SurjectionElement({(1, 2): 1}, torsion=torsion),
                SimplicialElement({((0, 1),): 1}, torsion=torsion),
                CubicalElement({((2,),): 1}, torsion=torsion),
            ]
            self.assertTrue(all(not element for element in elements))

    def test_attributes_not_shared(self):
        # changing an attribute of a result does not change the original, and
        # vice versa, while results inherit the attributes of the original
        rho = SymmetricRingElement({(2, 1): 1}, torsion=9)
        operations = {
            'create': lambda x: x.create(dict(x)),
            'zero': lambda x: x.zero(),
            'add': lambda x: x + x,
            'sub': lambda x: x - x,
            'rmul': lambda x: 2 * x,
            'neg': lambda x: -x,
        }
        ring = {'mul': lambda x: x * x,
                'pow': lambda x: x ** 2,
                'compose': lambda x: x.compose(x, 1)}
        boundary = {'boundary': lambda x: x.boundary()}
        action = {'action': lambda x: rho * x}
        orbit = {'orbit': lambda x: x.orbit()}
        operad = {'compose': lambda x: x.compose(x, 1),
                  'suspension': lambda x: x.suspension()}
        diagonal = {'diagonal': lambda x: x.iterated_diagonal()}
        join = {'join': lambda x: x.join()}

        cases = [
            (FreeModuleElement, {'a': 3}, {}),
            (SymmetricRingElement, {(2, 1): 3}, ring),
            (BarrattEcclesElement, {((1, 2), (2, 1)): 3},
             {**boundary, **action, **orbit, **operad}),
            (SurjectionElement, {(1, 2, 1): 3},
             {**boundary, **action, **orbit, **operad}),
            (SimplicialElement, {((0, 1), (1, 2)): 3},
             {**boundary, **action,
              'one_reduced': lambda x: x.one_reduced()}),
            (SimplicialElement, {((0, 1, 2),): 3}, diagonal),
            (CubicalElement, {((2, 0), (1, 2)): 3},
             {**boundary, **action, **join}),
            (CubicalElement, {((2, 2),): 3}, diagonal),
        ]
        for cls, data, specific in cases:
            for name, operation in {**operations, **specific}.items():
                for original in (data, {}):
                    x = cls(original, torsion=9)
                    attributes, value = dict(vars(x)), dict(x)
                    y = operation(x)
                    with self.subTest(cls=cls.__name__, operation=name,
                                      data=original):
                        self.assertEqual(vars(y), attributes)
                        y.set_torsion(2)
                        y.convention = 'McClure-Smith'
                        self.assertEqual(vars(x), attributes)
                        self.assertEqual(x, value)
                        y = operation(x)
                        x.set_torsion(2)
                        self.assertEqual(y.torsion, 9)

    def test_copy(self):
        # copies and pickles preserve the class, the value and the attributes
        x = SurjectionElement({(1, 2, 1): 2}, torsion=3,
                              convention='McClure-Smith')
        elements = [
            FreeModuleElement({'a': 3, 'b': -1}),
            FreeModuleElement({'a': 3, 'b': -1}, torsion=5),
            FreeModuleElement(torsion=5),
            SymmetricRingElement({(2, 1): 3}, torsion=5),
            BarrattEcclesElement({((1, 2), (2, 1)): 3}, torsion=5),
            SimplicialElement({((0, 1), (1, 2)): 3}, torsion=5),
            SimplicialElement({((0, 1),): 3}, dimension=4, torsion=5),
            CubicalElement({((2, 0), (1, 2)): 3}, torsion=5),
            x,
        ]
        operations = {
            'method': lambda x: x.copy(),
            'copy': copy.copy,
            'deepcopy': copy.deepcopy,
        }
        for protocol in range(pickle.HIGHEST_PROTOCOL + 1):
            operations[f'pickle {protocol}'] = (
                lambda x, protocol=protocol:
                pickle.loads(pickle.dumps(x, protocol)))
        for x in elements:
            for name, operation in operations.items():
                with self.subTest(x=repr(x), operation=name):
                    y = operation(x)
                    self.assertIs(type(y), type(x))
                    self.assertEqual(list(y.items()), list(x.items()))
                    self.assertEqual([type(k) for k in y],
                                     [type(k) for k in x])
                    self.assertEqual(vars(y), vars(x))

                    # the copy is independent of the original
                    attributes, value = dict(vars(x)), dict(x)
                    y.set_torsion(1)
                    y.convention = 'Berger-Fresse'
                    self.assertEqual(vars(x), attributes)
                    self.assertEqual(dict(x), value)

        # the copy of a surjection has the same boundary
        x = SurjectionElement({(1, 2, 1, 2): 1}, convention='McClure-Smith')
        self.assertEqual(x.copy().boundary(), x.boundary())


if __name__ == '__main__':
    unittest.main()
