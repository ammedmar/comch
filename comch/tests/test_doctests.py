import doctest
import unittest
from importlib import import_module
from pkgutil import walk_packages

import comch


def load_tests(loader, tests, pattern):
    """Adds the examples in the docstrings of all modules to the tests."""
    for module in walk_packages(comch.__path__, 'comch.'):
        if 'tests' not in module.name.split('.'):
            tests.addTests(doctest.DocTestSuite(import_module(module.name)))
    return tests


if __name__ == '__main__':
    unittest.main()
