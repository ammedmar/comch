# Changelog

All notable changes to ComCH are documented in this file.

## Unreleased

### Added

- `SurjectionElement.cocompose`, the partial cocomposition of the surjections
  cooperad of Brantner, Campos and Nuiten (arXiv:2104.03870, Appendix A), in
  both sign conventions. It is not the linear dual of
  `SurjectionElement.compose`.
- `SurjectionTensorElement`, the class of its values: elements in tensor
  products of copies of the surjection operad, with their boundary and the
  cocomposition of any tensor factor.
- The online documentation shows the notebooks in full, with their results.

### Fixed

- Notebooks: broken links and missing references, and the range of the index in
  the formulas of the Alexander-Whitney diagonal and of the table reduction.
- `compose` now raises a `TypeError` that names the valid range if `position` is
  not an integer between 1 and the arity of the element, for permutations and
  for elements of the symmetric group rings, the Barratt-Eccles operad and the
  surjection operad. Most of these calls raised an unrelated `ValueError`, so
  programs that catch it are affected. The composition with zero is still zero
  for any `position`.
- `SurjectionElement.compose` now accepts a second element of mixed arity. It
  raised an unrelated `TypeError` if an entry of the first element was greater
  than `position`.

## 0.4.0

Existing programs can be affected, in some cases without an error, by the two
items under "Changed": the equality of elements, and the default convention of
`Surjection.steenrod_operation_representative`. Calls with `coord` less than 1
now raise an error, see "Fixed".

### Added

- Action of the Barratt-Eccles operad on cubical chains, which raised
  `NotImplementedError`. It is the tensor product of the actions on the chains
  of the interval, it is compatible with operadic composition, and it
  corresponds to the action on simplicial chains under the Cartan-Serre map.
  From arity 3 on it differs from the action of the table reduction.
- `Steenrod.cartan_coboundaries` and `Steenrod.adem_coboundaries` accept
  `shape='cube'`.

### Changed

- Elements of different classes, with different `torsion`, or surjections with
  different `convention`, are no longer equal, also if both are zero. This
  includes surjections over Z/2 with different `convention`, although the
  conventions agree there. Comparison with a dictionary still involves only the
  coefficients, so `dict(x) == dict(y)` gives the previous result, and `not x`
  tests if `x` is zero over any ring.
  An element of a subclass is also different from one of the original class.
  The operators `<` and `>`, inherited from `Counter`, have no meaning for
  elements: both can now be true for different elements with equal coefficients.
- All methods of `Surjection` now use
  `SurjectionElement.default_convention`, that is `'Berger-Fresse'`, if no
  `convention` is given. `Surjection.steenrod_operation_representative` used
  `'McClure-Smith'`. At odd primes some of its coefficients change by a sign;
  `convention='McClure-Smith'` gives the previous ones. At the prime 2 only the
  attribute `convention` of the result changes, so adding it to a surjection
  with the McClure-Smith convention now raises a `TypeError`. The values of the
  methods of `Steenrod`, which had the same default, do not depend on the
  convention and are unchanged.

### Fixed

- The actions of Barratt-Eccles elements and surjections on a tensor factor,
  and the iterated diagonals of simplicial and cubical elements, now raise a
  `TypeError` if `coord` is less than 1. Some of these calls returned an
  element, either meaningless or, for negative values, that of another tensor
  factor. `coord` is now also checked if the table reduction of a
  Barratt-Eccles element acting on simplicial elements is zero, and then
  simplicial elements of mixed arity also raise a `TypeError`.

## 0.3.1

### Added

- Composition and suspension of surjections in the McClure-Smith convention. The
  composition has the signs of [McS, Definition 2.25].
- Cartan homotopies of surjections of arity greater than 2 in the McClure-Smith
  convention. Their coefficients differ by signs from those in the
  Berger-Fresse convention. It is now also the default convention in
  `Steenrod.cartan_coboundaries`, whose values do not depend on the convention.

### Fixed

- `BarrattEccles.cartan_homotopy` with arity greater than 2, and with it
  `Surjection.cartan_homotopy` and `Steenrod.cartan_coboundaries`, now returns
  the element satisfying the Cartan relation for the left action of the
  symmetric group. The shuffle of the factors acted on the wrong side, so the
  resulting cochains did not satisfy the relation. Arity 2 is not affected.

## 0.3.0

### Added

- `BarrattEcclesElement.suspension`, compatible with the suspension of
  surjections via table reduction.
- Support for Python 3.14 and 3.15 is now tested, and the source distribution
  contains the tests.

### Fixed

- `SurjectionElement.suspension` now returns zero on basis elements
  `(u(1),...,u(r+d))` of arity `r` for which `(u(r),...,u(r+d))` does not
  contain all of `1,...,r`. Some of these had nonzero values in 0.2.0.
- The action of surjections on cubical chains now has the correct signs in both
  conventions. In 0.1.5 and 0.2.0 it was not a chain map in general, except
  modulo 2, and representatives of odd-prime Steenrod operations on cubes could
  have the wrong sign.
- Sign conventions of surjections other than `'Berger-Fresse'` and
  `'McClure-Smith'` now raise a `ValueError`. They were accepted, and boundaries
  were zero except modulo 2.
- `BarrattEcclesElement.complexity` now returns the complexity of [BF, Section
  1.6]. It returned the degree, which is only an upper bound from arity 3 on.
- Sums and differences of surjections with different conventions, and their
  compositions if the convention or torsion are different, now raise a
  `TypeError`. The attributes of the second element were ignored. This includes
  sums over Z/2, where the conventions agree and the values were correct, and
  sums with zero. In particular, `Surjection.may_steenrod_map` and
  `Surjection.steenrod_operation_representative` have different default
  conventions, so `convention` must be given to combine their values. The
  composition of symmetric ring elements now also requires equal torsion if the
  first is zero.
- Sums and differences of elements of different classes, for example a
  Barratt-Eccles element and a simplicial one, now raise a `TypeError`, also if
  one of them is zero or a plain `FreeModuleElement`. They returned an element of
  the class of the first, or failed with an unrelated error. The composition of
  a surjection with an element of another class also raises a `TypeError`.
- The compositions of symmetric ring elements and of Barratt-Eccles elements with
  elements of other classes now also raise a `TypeError`. Some returned
  meaningless values, and others failed with an unrelated error. A few were
  correct, for example with a plain `FreeModuleElement`, or between a subclass
  defined by the user and its parent; one of the elements must now be converted
  first, for example with `create`.
- `BarrattEcclesElement.orbit` and the power 0 of a `SymmetricRingElement` now
  return an element of the class of the original also for subclasses defined by
  the user. The values are unchanged.
- Powers of `SymmetricRingElement` are now iterated products in the group ring.
  Cross terms were missing and coefficients were not raised to the power.
  Negative powers now raise a `ValueError`.
- `Cubical.standard_element(n)` is now zero for negative `n`, as for simplices,
  and `Cubical.basis(n)` is empty. The first was the 0-cube, so
  `Steenrod.chain_operations` with `shape='cube'` could be nonzero in negative
  dimensions, and the second raised a `ValueError`.
- Products of `SymmetricRingElement` can now act on Barratt-Eccles elements.
  Their basis elements were plain tuples, which raised an error.
- Results of operations no longer share `torsion`, `convention` and other
  attributes with the original element, so changing them in one does not
  affect the other. This concerned all classes of elements.
- `Simplex.coface` and `Simplex.codegeneracy` now return a `Simplex` and not a
  `tuple`, so they are printed as other simplices, without spaces.
- Copies of elements, made with the method `copy` or the modules `copy` and
  `pickle`, now preserve `torsion`, `convention` and other attributes. They were
  reset to their default values.
- The LaTeX representation of cubical chains no longer alters coefficients with
  digits 0 or 1, nor zero, and that of simplicial chains no longer prints
  `[0,]` for a vertex.
- Negative powers of `SymmetricGroupElement` are now powers of the inverse. They
  returned the element itself.
- Products of a `SymmetricGroupElement` and an integer now raise a `TypeError`, in
  either order. On the left the integer repeated the sequence of values, and on
  the right it raised an `AttributeError`.
- Products of `SymmetricRingElement` of different arities now raise a
  `TypeError`. Some returned sequences that are not permutations.
- The action of a `SymmetricRingElement` on surjections, simplicial and cubical
  chains now raises a `TypeError` if both elements are of mixed arity. Some
  returned wrong values.
- The action of a `SymmetricRingElement` is now zero if either factor is zero,
  for all classes of elements. It raised a `TypeError` if the other factor was
  nonzero and of homogeneous arity.
- Products of a `SymmetricRingElement` and a `SymmetricGroupElement`, in either
  order, are now defined. They raised a `TypeError`.
- The composition of Barratt-Eccles elements is now zero if either is zero, and
  the iterated diagonals of zero are zero for simplicial and cubical chains.
  These raised a `TypeError`.
- Changing `default_torsion` no longer affects computations with elements over
  another ring, nor `may_steenrod_map` and Steenrod representatives with a
  given torsion. Coefficients were first reduced modulo the default torsion.
  With default torsion 1, `Surjection.basis` returned an empty list.
- `may_steenrod_map` is now zero in negative degrees, for Barratt-Eccles and
  surjection elements. It raised a `RecursionError`.
- The documentation of `complexity`, for Barratt-Eccles and surjection elements,
  now describes its value on non-homogeneous elements, which is the maximum over
  basis elements and not `None`. The values are unchanged.
- The documentation of `Cube.face`, `BarrattEcclesElement.diagonal` and the
  attribute `dimension` of `SimplicialElement` now describes what they compute,
  and that of `Steenrod.chain_operations` states the sign with which a tensor
  power of a cochain is evaluated. The values are unchanged.
- Unary plus now returns a copy of the element. Terms with negative coefficients
  were dropped, and the result was not an element of the same class.
- The operators `|` and `&` now raise a `TypeError` for all classes of elements.
  They gave the entrywise maximum and minimum, which have no meaning in a free
  module, and dropped terms with negative coefficients.

## 0.2.0

### Added

- Chain-level representatives of Steenrod operations through the `Steenrod`
  namespace.
- Even-prime Cartan homotopies and simplicial Cartan coboundaries.
- Odd-prime Cartan relators, including the coproduct correction of
  Cantero-Morán and Medina-Mardones, and simplicial representatives in the
  Berger–Fresse sign convention.
- Even-prime Adem homotopies and complete Adem coboundaries, including the two
  non-symmetric correction terms.
- Direct action of Barratt–Eccles elements on simplicial chains.
- Guided Cartan and Adem notebooks with low-degree mathematical checks.
- Automated wheel and source-distribution publication through PyPI trusted
  publishing.

### Changed

- Renamed `may_steenrod_structure` to `may_steenrod_map` on `BarrattEccles`
  and `Surjection`.
- Renamed `steenrod_operation` to
  `steenrod_operation_representative` on those classes.
- Normalized torsion values and expanded support for the Berger–Fresse sign
  convention.

The former method names remain available in 0.2.0 and issue
`DeprecationWarning`; they are compatibility aliases and may be removed in a
future release.

### Known limitations

- The Cartan and Adem convenience functions currently evaluate on simplicial
  chains. The corresponding direct Barratt–Eccles action on cubical chains is
  not implemented.
- Odd-prime Cartan table reduction currently requires the Berger–Fresse sign
  convention.
