"""Test how repository dependencies compare after Tool Shed defaults."""

from io import StringIO
from unittest import TestCase

from planemo.shed.diff import _shed_diff


class ShedDependencyDiffTestCase(TestCase):
    def test_repository_dependency_default(self):
        absent = '<repositories><repository name="demo"/></repositories>'
        explicit_false = absent.replace('name="demo"', 'name="demo" prior_installation_required="False"')
        explicit_true = absent.replace('name="demo"', 'name="demo" prior_installation_required="True"')

        for left, right, expected in (
            (absent, explicit_false, 0),
            (explicit_false, absent, 0),
            (absent, explicit_true, 1),
        ):
            with self.subTest(left=left, right=right):
                self.assertEqual(expected, _shed_diff(StringIO(left), StringIO(right), f=StringIO()))
