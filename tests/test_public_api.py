"""G5: every advertised API symbol exists and key entry points are callable."""
import importlib
import os
import pathlib
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import lattice_search  # noqa: E402


class TestExports(unittest.TestCase):
    def test_all_exported_names_exist(self):
        root = pathlib.Path(lattice_search.__file__).parent
        for path in sorted(root.glob('*.py')):
            if path.name.startswith('__'):
                continue
            module = importlib.import_module(f'lattice_search.{path.stem}')
            missing = [name for name in getattr(module, '__all__', [])
                       if not hasattr(module, name)]
            self.assertEqual(missing, [], msg=f'{path.name}: {missing}')

    def test_family_generators_are_callable(self):
        from lattice_search import shift
        for name, fn in shift.FAMILIES.items():
            self.assertTrue(callable(fn), msg=name)

    def test_release_record_api(self):
        from lattice_search import release_records as rr
        for name in rr.__all__:
            self.assertTrue(hasattr(rr, name), msg=name)


if __name__ == '__main__':
    unittest.main()
