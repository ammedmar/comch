from ..free_module import FreeModuleElement
from ..utils import pairwise
from itertools import product, permutations


class SymmetricGroupElement(tuple):
    r"""Element in a finite symmetric group.

    We refer to elements in the group of permutations of :math:`r` elements
    :math:`\mathrm S_r` as symmetric group elements of arity :math:`r`. An
    element :math:`\pi \in \mathrm S_r` can be thought of as a bijection
    from :math:`\{1,\dots,r\}` to itself, and can be represented by the
    tuple of its images :math:`(\pi(1), \dots, \pi(r))`.

    """

    def __init__(self, iterable):
        """Initializes *self*.

        PARAMETERS
        ----------
        iterable : :class:'iterable'
            Used to create a :class:`tuple` representing a permutation of
            (1,...,r) for some r.

        EXAMPLE
        -------
        >>> print(SymmetricGroupElement((1,3,2)))
        (1,3,2)

        """
        tuple.__init__(iterable)

    def __str__(self):
        s = super().__str__()
        return s.replace(', ', ',')

    @property
    def sign(self):
        """Sign of *self*.

        The sign is defined as the mod 2 number of transpositions required
        to express the element.

        RETURNS
        -------
        :class: `int`
            The sign of *self*.

        EXAMPLE
        -------
        >>> SymmetricGroupElement((5,2,4,3,1)).sign
        1

        """
        if set(self) != set(range(1, len(self) + 1)):
            raise TypeError('defined for permutations of (1,...,r) ' +
                            f'only not {self}')
        cycles = self.to_cycles()
        return (-1) ** sum(len(cycle) - 1 for cycle in cycles)

    def to_cycles(self, singletons=False):
        """Collection of cycles representing *self*.

        PARAMETERS
        ----------
        singletons : ``bool``
            Show cycles of length 1.

        RETURNS
        -------
        :class: ``list`` of ``tuple``
            The representation of *self* as a product of cycles.

        EXAMPLE
        -------
        >>> SymmetricGroupElement((5,2,4,3,1)).to_cycles()
        [(1, 5), (3, 4)]

        """
        p = list(self)
        cycles = []
        for i in range(len(p)):
            if p[i] is False:
                continue
            cycle_first = i + 1
            cycle = [cycle_first]
            p[i], next_one = False, p[i]
            while next_one != cycle_first:
                cycle.append(next_one)
                p[next_one - 1], next_one = False, p[next_one - 1]
            # add the cycle to the list of cycles
            if singletons or len(cycle) > 1:
                cycles.append(tuple(cycle))

        return cycles

    @property
    def arity(self):
        """Arity of *self*

        The arity of a symmetric group element is defined as the
        cardinality of its domain.

        RETURNS
        -------
        :class: 'int'
            The arity of *self*.

        EXAMPLE
        -------
        >>> SymmetricGroupElement((5,2,4,3,1)).arity
        5

        """
        return max(self)

    def __mul__(self, other):
        r"""Product: *self* * *other*.

        This product agrees with the composition of bijections:
        *self* :math:`\circ` *other*.

        RETURNS
        -------
        :class: `comch.symmetric.SymmetricGroupElement` object
            The product of *self* and *other*. If *other* is an element in a
            free module, for example a symmetric ring element, *self* is
            regarded as a basis element of the group ring. Products with
            integers are only defined in the group ring, and raise a
            ``TypeError``.

        EXAMPLE
        -------
        >>> x = SymmetricGroupElement((1,3,2))
        >>> y = SymmetricGroupElement((2,3,1))
        >>> print(y * x)
        (2,1,3)

        """
        # default to method in *other*
        if not isinstance(other, SymmetricGroupElement):
            if not isinstance(other, FreeModuleElement):
                raise TypeError(self._undefined_product(other))
            as_ring = SymmetricRingElement({self: 1}, torsion=other.torsion)
            return as_ring * other

        if self.arity != other.arity:
            raise TypeError('Unequal arity attribute')

        return SymmetricGroupElement(tuple(self[i - 1] for i in other))

    def __rmul__(self, other):
        """Raises a ``TypeError``, instead of repeating the sequence of values
        of *self* as :class:`tuple` does."""
        raise TypeError(self._undefined_product(other))

    @staticmethod
    def _undefined_product(other):
        """Message for undefined products."""
        return (f'product of SymmetricGroupElement and {type(other).__name__} '
                'not defined; for multiples use SymmetricRingElement')

    def inverse(self):
        """Multiplicative inverse: *self*:math:`^{-1}`.

        RETURNS
        -------
        :class: `comch.symmetric.SymmetricGroupElement` object
            The multiplicative inverse of *self*.

        EXAMPLES
        --------
        >>> pi = SymmetricGroupElement((2,3,1))
        >>> print(pi.inverse())
        (3,1,2)

        """
        inverse = tuple(self.index(i + 1) + 1 for i in range(self.arity))
        return SymmetricGroupElement(inverse)

    def __pow__(self, times):
        """Iterated product of *self*: *self* * ... * *self*.

        PARAMETERS
        ----------
        times : :class:`int`
            The number of factors. Negative values correspond to powers of the
            inverse of *self*.

        RETURNS
        -------
        :class: `comch.symmetric.SymmetricGroupElement` object
            The product of *self* with itself *times* number of times.

        EXAMPLE
        -------
        >>> x = SymmetricGroupElement((2,3,4,5,1))
        >>> print(x**5)
        (1,2,3,4,5)
        >>> print(x**-1)
        (5,1,2,3,4)

        """
        if times < 0:
            return self.inverse() ** -times
        if times == 0:
            return SymmetricGroupElement(tuple(range(1, max(self) + 1)))
        answer = self
        for i in range(times - 1):
            answer *= self

        return answer

    def compose(self, other, position):
        r"""Operadic compositions: *self* :math:`\circ_{position}` *other*.

        The (operadic) composition of symmetric elements is defined as follows:
        Given :math:`\pi \in \Sigma_r`, :math:`\tau \in \Sigma_{s}` and
        :math:`i \in \{1, \dots, r\}` produces a permutation in
        :math:`\Sigma_{r + s - 1}`. We begin by considering
        :math:`\{1, 2, \dots, r + s - 1\}` as an ordered set :math:`R` with
        :math:`r` elements by grouping the subset
        :math:`S = \{i, \dots, i+s-1\}` into a single element, then applying
        :math:`\pi` to :math:`R` and :math:`\sigma` to the :math:`S`, and,
        finally, forgetting the grouping. More precisely, for integers
        :math:`r, s \geq 1` and :math:`i \in \{1, \ldots, r\}` the partial
        composition is the linear map

        .. math:: \circ_i : \Sigma_r \otimes \Sigma_s \to \Sigma_{r+s-1}

        is defined for :math:`\pi = (\pi(1), \dots, \pi(r))` and
        :math:`\sigma = (\sigma(1), \dots, \sigma(s))` to be the sequence
        obtained by replacing in position :math:`i` of the sequence :math:`\pi`
        the sequence obtained by adding :math:`i-1` to the entries of :math:`s`
        and adding :math:`s-1` to the entries of :math:`\pi` that whose value
        is greater than :math:`i`.

        RETURNS
        -------
        :class: `comch.symmetric.SymmetricGroupElement` object
            The composition of *self* and *other*. Unless *position* is an
            integer between 1 and the arity of *self* a ``TypeError`` is
            raised.

        EXAMPLE
        -------
        >>> x = SymmetricGroupElement((1,3,2))
        >>> y = SymmetricGroupElement((2,1))
        >>> print(x.compose(y, 1))
        (2,1,4,3)

        """
        if position not in range(1, len(self) + 1):
            raise TypeError(f'position = {position!r} must be an integer '
                            f'between 1 and {len(self)}, the arity of the '
                            'element')
        s = len(other) - 1
        to_insert = tuple(i + position - 1 for i in other)
        at = self.index(position)
        shift = tuple(map(lambda i: i + s if i > position else i, self))
        answer = shift[:at] + to_insert + shift[at + 1:]
        return SymmetricGroupElement(answer)


class SymmetricGroup:
    """Produces symmetric group elements of interest."""

    @staticmethod
    def all(n):
        """All permutations of arity (length) `n`.

        PARAMETERS
        ----------
        n : `int`
            The arity (length) considered.

        RETURNS
        -------
        :class: iterator of `comch.symmetric.SymmetricGroupElement` object
            The permutations of arity `n`.

        EXAMPLES
        --------
        >>> print(tuple(SymmetricGroup.all(3)))
        ((1, 2, 3), (1, 3, 2), (2, 1, 3), (2, 3, 1), (3, 1, 2), (3, 2, 1))

        """
        for p in permutations(range(1, n + 1)):
            yield SymmetricGroupElement(p)

    @staticmethod
    def shuffles(i, j):
        """All :math:`(i,j)`-shuffles.

        PARAMETERS
        ----------
        i : `int`
        j : `int`

        RETURNS
        -------
        :class: iterator of `comch.symmetric.SymmetricGroupElement` object
            All :math:`(i,j)`-shuffles.

        EXAMPLES
        --------
        >>> print(tuple(SymmetricGroup.shuffles(1, 2)))
        ((1, 2, 3), (2, 1, 3), (3, 1, 2))

        """
        for p in permutations(range(1, i + j + 1)):
            admissible = True
            admissible &= all([x < y for x, y in pairwise(p[:i])])
            admissible &= all([x < y for x, y in pairwise(p[i:])])
            if admissible:
                yield SymmetricGroupElement(p)


class SymmetricRingElement(FreeModuleElement):
    r"""Element in the group ring of finite symmetric groups.

    Let :math:`R` be a ring and :math:`\Gamma` a group. The free
    :math:`R`-module generated by :math:`\Gamma` is a ring with product
    defined by linearly extending the group product, i.e.,

    .. math::
        \left( \sum_i r_ia_i \right) \left( \sum_j s_jb_j \right)
        = \sum_{i,j} (r_is_j)(a_ib_{j}).

    Elements in the group rings :math:`\mathbb Z[\mathrm S_r]` or
    :math:`\mathbb Z/n\mathbb Z[\mathrm S_r]` are referred to as symmetric
    ring elements.

    PARAMETERS
    ----------
    data : :class:`int` or ``None``, default: ``None``
        Dictionary representing a linear combination of basis elements.
        Items in the dictionary correspond to `basis_element: coefficient`
        pairs. Each basis_element must create a :class:`SymmetricGroupElement`
        and `coefficient` must be an :class:`int`.
    torsion : :class:`int`
        The integer :math:`n` of the ring :math:`\mathbb Z/n \mathbb Z`;
        :math:`n = 0` means :math:`\mathbb Z`, and negative values are
        normalized to their absolute value.

    ATTRIBUTES
    ----------
    torsion : :class:`int`
        The integer :math:`n` of the ring :math:`\mathbb Z/n \mathbb Z`;
        :math:`n = 0` means :math:`\mathbb Z`, and negative values are
        normalized to their absolute value.

    EXAMPLE
    -------
    >>> print(SymmetricGroupElement((1,3,2)))
    (1,3,2)

    """
    def __init__(self, data=None, torsion=None):
        if data:
            data = {SymmetricGroupElement(k): v for k, v in data.items()}

        super(SymmetricRingElement, self).__init__(data=data,
                                                   torsion=torsion)

    def __str__(self):
        s = super().__str__()
        return s.replace(', ', ',')

    @property
    def arity(self):
        """Return the arity of *self* if homogeneous and ``None`` otherwise.

        *self* is said to be homogeneous if all basis elements belong to the
        same arity.

        RETURNS
        -------
        ``None`` or :class:`comch.free_module.FreeModuleElement` object
            The arity of *self* if homogeneous or ``None`` else

        EXAMPLE
        -------
        >>> SymmetricRingElement({(5,2,4,3,1): 1}).arity
        5
        >>> SymmetricRingElement({(2,3,1): 1, (1,2): 1}).arity

        """
        if not self:
            return None

        arities = set(max(k) for k in self.keys())
        if len(arities) > 1:
            return None

        return arities.pop()

    def __mul__(self, other):
        """Linear product in the symmetric group ring: *self* * *other*.

        PARAMETERS
        ----------
        other : :class:`comch.symmetric.SymmetricRingElement` object \
        or :class:`comch.symmetric.SymmetricGroupElement` object or int
            The element to multiply with *self*. Basis elements of different
            arities cannot be multiplied and raise a ``TypeError``.

        RETURNS
        -------
        :class:`comch.symmetric.SymmetricRingElement` object
            The product of *self* and *other*.

        EXAMPLES
        --------
        >>> p = SymmetricRingElement({(4,3,2,1): 1, (1,2,3,4): 2})
        >>> print(3 * p)
        3(4,3,2,1) + 6(1,2,3,4)
        >>> q = SymmetricRingElement({(4,1,2,3): 1})
        >>> print(p * q)
        (1,4,3,2) + 2(4,1,2,3)

        """
        if isinstance(other, int):
            return super().__rmul__(other)

        if isinstance(other, SymmetricGroupElement):
            other = self.create({other: 1})

        if not isinstance(other, SymmetricRingElement):
            return other.__rmul__(self)

        if self.torsion != other.torsion:
            raise TypeError('only defined for equal attribute torsion')

        answer = self.zero()
        for (k1, v1), (k2, v2) in product(self.items(), other.items()):
            if len(k1) != len(k2):
                raise TypeError('Unequal arity attribute')
            answer[SymmetricGroupElement(k1[i - 1] for i in k2)] += v1 * v2

        answer.preferred_rep()
        return answer

    def __pow__(self, times):
        """Iterated product of *self*: *self* * ... * *self*.

        PARAMETERS
        ----------
        times : :class:`int` non-negative
            The number of factors. Negative values raise a ``ValueError``.
            The power 0 is the identity of the arity of *self*, and raises a
            ``TypeError`` if *self* is zero or not homogeneous.

        RETURNS
        -------
        :class:`comch.symmetric.SymmetricRingElement` object
            The iterated product of *self*.

        EXAMPLES
        --------
        >>> p = SymmetricRingElement({(4,3,2,1): 1, (1,2,3,4): 2})
        >>> p ** 2
        SymmetricRingElement({(1, 2, 3, 4): 5, (4, 3, 2, 1): 4})

        """
        if times < 0:
            raise ValueError('only defined for non-negative powers')
        if times == 0:
            if self.arity is None:
                raise TypeError('power 0 only defined for nonzero elements '
                                'of homogeneous arity')
            return self.create({tuple(range(1, self.arity + 1)): 1})
        answer = self.create(self)
        for i in range(times - 1):
            answer = answer * self
        return answer

    def compose(self, other, position):
        r"""Linear operadic compositions: *self* :math:`\circ_{position}` *other*.

        The operadic composition is defined by extending linearly the
        operadic composition of symmetric group elements.

        PARAMETERS
        ----------
        other : :class:`comch.symmetric.SymmetricRingElement` object
            The element to compose with *self*.
        position : :class:`int`
            The position to compose at. Unless it is an integer between 1
            and the arity of each basis element of *self* a ``TypeError`` is
            raised. There is no condition if *self* or *other* is zero.

        RETURNS
        -------
        :class:`comch.symmetric.SymmetricRingElement` object
            The composition of *self* and *other* at *position*. If they have
            different class or torsion a ``TypeError`` is raised.

        EXAMPLES
        --------
        >>> x = SymmetricRingElement({(2,3,1): 1, (1,2,3): -1})
        >>> y = SymmetricRingElement({(2,1): 1, (1,2): 1})
        >>> print(x.compose(y, 2))
        (3,2,4,1) + (2,3,4,1) - (1,3,2,4) - (1,2,3,4)

        """
        self._check_attributes(other)

        answer = self.zero()
        for (k1, v1), (k2, v2) in product(self.items(), other.items()):
            new_k = k1.compose(k2, position)
            new_v = v1 * v2
            to_add = self.create({new_k: new_v})
            answer += to_add
        return answer


class SymmetricRing:
    """Produces symmetric ring elements of interest."""

    @staticmethod
    def identity_element(arity, torsion=None):
        r"""The identity :math:`\mathrm{id}` in :math:`\mathrm S_r`.

        PARAMETERS
        ----------
        arity : :class:`int` positive
            The arity of :math:`\mathrm S_r`, i.e., :math:`r`
        torsion : :class:`int` or ``None``, default ``None``
            The integer :math:`n` of the ring :math:`\mathbb Z/n \mathbb Z`;
            :math:`n = 0` means :math:`\mathbb Z`, and negative values are
            normalized to their absolute value.

        RETURNS
        -------
        :class:`comch.symmetric.SymmetricRingElement` object
            The identity element `(1,...,r)`.

        EXAMPLES
        --------
        >>> print(SymmetricRing.identity_element(3))
        (1,2,3)

        """
        identity = tuple(range(1, arity + 1))
        return SymmetricRingElement({identity: 1}, torsion=torsion)

    @staticmethod
    def rotation_element(arity, torsion=None):
        r"""The element :math:`\rho`.

        Defined as the preferred generator of the cyclic subgroup of order
        :math:`r` in :math:`\mathrm S_r`. Explicitly,

        .. math::
            \rho(i) =
            \begin{cases}
            i+1 & i < r, \\
            1   & i = r.
            \end{cases}

        PARAMETERS
        ----------
        arity : :class:`int` positive
            The arity of :math:`\mathrm S_r`, i.e., :math:`r`
        torsion : :class:`int` or ``None``, default ``None``
            The integer :math:`n` of the ring :math:`\mathbb Z/n \mathbb Z`;
            :math:`n = 0` means :math:`\mathbb Z`, and negative values are
            normalized to their absolute value.

        RETURNS
        -------
        :class:`comch.symmetric.SymmetricRingElement` object
            The rotation element `(2,3,...,r-1)`.

        EXAMPLES
        --------
        >>> print(SymmetricRing.rotation_element(3))
        (2,3,1)

        """
        rho = tuple(range(2, arity + 1)) + (1,)
        return SymmetricRingElement({rho: 1}, torsion=torsion)

    @staticmethod
    def transposition_element(arity, torsion=None):
        r"""The element :math:`\rho - \mathrm{id}`.

        PARAMETERS
        ----------
        arity : :class:`int` positive
            The arity of :math:`\mathrm S_r`, i.e., :math:`r`
        torsion : :class:`int` or ``None``, default ``None``
            The integer :math:`n` of the ring :math:`\mathbb Z/n \mathbb Z`;
            :math:`n = 0` means :math:`\mathbb Z`, and negative values are
            normalized to their absolute value.

        RETURNS
        -------
        :class:`comch.symmetric.SymmetricRingElement` object
            The transposition element :math:`\rho - \mathrm{id}`.

        EXAMPLES
        --------
        >>> print(SymmetricRing.transposition_element(3))
        (2,3,1) - (1,2,3)

        """
        rho = tuple(range(2, arity + 1)) + (1,)
        identity = tuple(range(1, arity + 1))
        return SymmetricRingElement({rho: 1, identity: -1},
                                    torsion=torsion)

    @staticmethod
    def norm_element(arity, torsion=None):
        r"""The element :math:`\mathrm{id} + \rho + \cdots + \rho^{r-1}`.

        PARAMETERS
        ----------
        arity : :class:`int` positive
            The arity of :math:`\mathrm S_r`, i.e., :math:`r`
        torsion : :class:`int` or ``None``, default ``None``
            The integer :math:`n` of the ring :math:`\mathbb Z/n \mathbb Z`;
            :math:`n = 0` means :math:`\mathbb Z`, and negative values are
            normalized to their absolute value.

        RETURNS
        -------
        :class:`comch.symmetric.SymmetricRingElement` object
            The norm element :math:`\mathrm{id} + \rho + \cdots + \rho^{r-1}`.

        EXAMPLES
        --------
        >>> print(SymmetricRing.norm_element(3))
        (1,2,3) + (2,3,1) + (3,1,2)

        """
        rho = SymmetricRing.rotation_element(arity, torsion=torsion)
        answer = SymmetricRingElement(torsion=torsion)
        for i in range(arity):
            answer += rho ** i
        return answer
